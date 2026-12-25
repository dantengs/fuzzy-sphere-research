#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include "kernel.hpp"

#include <charconv>
#include <cstring>
#include <limits>
#include <memory>
#include <string>

namespace {

struct Decref {
    void operator()(PyObject* obj) const { Py_DECREF(obj); }
};
using Object = std::unique_ptr<PyObject, Decref>;

// PythonError indicates that a CPython call has already set the exception.
struct PythonError {};

Object owned(PyObject* obj) {
    if (!obj)
        throw PythonError{};
    return Object(obj);
}

[[noreturn]] void fail(PyObject* type, const char* reason) {
    PyErr_SetString(type, reason);
    throw PythonError{};
}

// Never unwind a C++ exception across the CPython module boundary.
void translate_exception() noexcept {
    try {
        throw;
    } catch (PythonError&) {
        if (!PyErr_Occurred())
            PyErr_SetString(PyExc_RuntimeError, "Ising C API call failed");
    } catch (ising::NumericalError& error) {
        PyErr_SetString(PyExc_ArithmeticError, error.message);
    } catch (std::bad_alloc&) {
        PyErr_NoMemory();
    } catch (...) {
        PyErr_SetString(PyExc_RuntimeError, "Ising native operation failed");
    }
}

// Read PEP 3118 buffers without NumPy ABI coupling. Copy these small arrays
// once per trial, also supporting unaligned and read-only storage.
struct Buffer {
    Py_buffer view{};

    explicit Buffer(PyObject* source) {
        if (PyObject_GetBuffer(source, &view, PyBUF_STRIDES | PyBUF_FORMAT) < 0)
            throw PythonError{};
    }
    Buffer(const Buffer&) = delete;
    ~Buffer() { PyBuffer_Release(&view); }

    template<std::size_t Size>
    void copy_to(std::array<double, Size>& dst, Py_ssize_t n, int rank) const {
        const char* format = view.format;
        const std::uint16_t one = 1;
        const char* endian = *reinterpret_cast<const unsigned char*>(&one)
                             ? "<d" : ">d";
        if (!format ||
            (std::strcmp(format, "d") && std::strcmp(format, "=d") &&
             std::strcmp(format, "@d") && std::strcmp(format, endian)) ||
            !view.buf || view.itemsize != sizeof(double) ||
            view.len != static_cast<Py_ssize_t>(Size * sizeof(double)) ||
            view.ndim != rank || !view.shape || view.shape[0] != n ||
            (rank == 2 && view.shape[1] != n) ||
            !PyBuffer_IsContiguous(&view, 'C'))
            fail(PyExc_ValueError, "Expected native C-contiguous float64 model arrays");
        std::memcpy(dst.data(), view.buf, Size * sizeof(double));
    }
};

template<std::size_t N>
ising::Kernel<N> model(const Buffer& R, PyObject* t, PyObject* c) {
    ising::Kernel<N> kernel;
    R.copy_to(kernel.R, N, 2);
    Buffer(t).copy_to(kernel.t, N, 1);
    Buffer(c).copy_to(kernel.c, N, 1);
    return kernel;
}

template<class Operation>
PyObject* with_model(PyObject* R, PyObject* t, PyObject* c, Operation run) {
    Buffer matrix(R);
    if (matrix.view.ndim == 2 && matrix.view.shape) {
        if (matrix.view.shape[0] == 3)
            return run(model<3>(matrix, t, c));
        if (matrix.view.shape[0] == 4)
            return run(model<4>(matrix, t, c));
    }
    fail(PyExc_ValueError, "Expected a three- or four-component model");
}

std::uint64_t nonnegative(PyObject* obj, PyObject* error) {
    if (!PyLong_CheckExact(obj))
        fail(error, "Expected a nonnegative integer");
    auto value = PyLong_AsUnsignedLongLong(obj);
    if (PyErr_Occurred())
        fail(error, "Integer outside the supported range");
    return value;
}

Py_ssize_t count(PyObject* obj) {
    auto value = nonnegative(obj, PyExc_ValueError);
    if (value > static_cast<std::uint64_t>(PY_SSIZE_T_MAX))
        fail(PyExc_ValueError, "Invalid measurement count");
    return static_cast<Py_ssize_t>(value);
}

PyObject* moments(PyObject*, PyObject* args) {
    PyObject *R, *t, *c, *order, *label;
    if (!PyArg_UnpackTuple(args, "moments", 5, 5, &R, &t, &c, &order, &label))
        return nullptr;
    try {
        const auto n = nonnegative(order, PyExc_ValueError);
        const auto j = nonnegative(label, PyExc_ValueError);
        return with_model(R, t, c, [&](const auto& kernel) {
            if (j >= kernel.groups)
                fail(PyExc_ValueError, "Invalid boundary label");
            const auto pair = kernel.moments(n, j);
            return Py_BuildValue("(dd)", pair.den, pair.num);
        });
    } catch (...) {
        translate_exception();
        return nullptr;
    }
}

template<typename Integer>
void append_integer(std::string& line, Integer value) {
    char digits[32];
    const auto result = std::to_chars(digits, digits + sizeof(digits), value);
    if (result.ec != std::errc{})
        fail(PyExc_OverflowError, "Integer serialization failed");
    line.append(digits, result.ptr);
}

void append_float(std::string& line, double value) {
    // Match float.__repr__, used by json.dumps with allow_nan=False.
    std::unique_ptr<char, decltype(&PyMem_Free)> text(
        PyOS_double_to_string(value, 'r', 0, Py_DTSF_ADD_DOT_0, nullptr),
        PyMem_Free);
    if (!text)
        throw PythonError{};
    line += text.get();
}

void write_line(PyObject* write, PyObject* text) {
    auto written = owned(PyObject_CallOneArg(write, text));
    if (!PyLong_CheckExact(written.get()) ||
        PyLong_AsSsize_t(written.get()) != PyUnicode_GET_LENGTH(text))
        fail(PyExc_OSError, "Incomplete Ising raw record");
}

struct Draw {
    Object orders;
    Object label;
    std::uint64_t left = 0, right = 0;
    bool summed = false;

    // The successful path never imports a serializer or creates a Python
    // object for each JSON field. Retain the original objects for failures.
    std::uint64_t parse(std::string& line, Py_ssize_t layers) {
        if (!PyList_CheckExact(orders.get()) || PyList_GET_SIZE(orders.get()) != layers)
            fail(PyExc_ArithmeticError, "Invalid number of layer orders");
        std::uint64_t total = 0;
        line += ",[";
        for (Py_ssize_t k = 0; k < layers; ++k) {
            const auto x = nonnegative(PyList_GET_ITEM(orders.get(), k),
                                       PyExc_ArithmeticError);
            if (x > std::numeric_limits<std::uint64_t>::max() - total)
                fail(PyExc_OverflowError, "Layer sum overflow");
            total += x;
            if (k + 1 == layers / 2)
                left = total;
            if (k)
                line += ',';
            if (x < 10)
                line += static_cast<char>('0' + x);
            else
                append_integer(line, x);
        }
        right = total - left;
        summed = true;
        line += "],";
        append_integer(line, left);
        line += ',';
        append_integer(line, right);
        line += ',';
        return total;
    }

    void write_failure(PyObject* write, Py_ssize_t index,
                       Py_ssize_t scalar_half) const {
        Object L, M;
        if (summed) {
            L = owned(PyLong_FromUnsignedLongLong(left));
            M = owned(PyLong_FromUnsignedLongLong(right));
        } else if (scalar_half && orders && label && PyList_CheckExact(orders.get())) {
            // The scalar source sums before validation. Reconstruct even
            // malformed numeric lists using Python's unbounded integers.
            // The vector source validates first and leaves both halves null.
            L = owned(PyLong_FromLong(0));
            M = owned(PyLong_FromLong(0));
            for (Py_ssize_t k = 0; k < PyList_GET_SIZE(orders.get()); ++k) {
                PyObject* x = PyList_GET_ITEM(orders.get(), k);
                if (!PyLong_Check(x) && !PyFloat_CheckExact(x)) {
                    L.reset();
                    M.reset();
                    break;
                }
                auto& total = k < scalar_half ? L : M;
                total = owned(PyNumber_Add(total.get(), x));
            }
        }
        auto row = owned(Py_BuildValue("[nOOOOOO]", index,
            orders ? orders.get() : Py_None, L ? L.get() : Py_None,
            M ? M.get() : Py_None, label ? label.get() : Py_None,
            Py_None, Py_None));
        auto series = owned(PyImport_ImportModule("series"));
        auto text = owned(PyObject_CallMethod(series.get(), "encode", "O", row.get()));
        if (!PyUnicode_Check(text.get()))
            fail(PyExc_TypeError, "Invalid failure record");
        auto line = owned(PyUnicode_FromFormat("%U\n", text.get()));
        write_line(write, line.get());
    }
};

// Preserve the sampling exception, including its traceback. If recording
// itself fails, keep the sampling failure as the I/O exception's context.
void record_failure(const Draw& draw, PyObject* write, Py_ssize_t index,
                    Py_ssize_t scalar_half) {
    PyObject *type, *value, *tb;
    PyErr_Fetch(&type, &value, &tb);
    try {
        draw.write_failure(write, index, scalar_half);
    } catch (...) {
        translate_exception();
        PyObject *new_type, *new_value, *new_tb;
        PyErr_Fetch(&new_type, &new_value, &new_tb);
        PyErr_NormalizeException(&type, &value, &tb);
        PyErr_NormalizeException(&new_type, &new_value, &new_tb);
        if (tb && value)
            PyException_SetTraceback(value, tb);
        if (new_value && value && value != new_value)
            PyException_SetContext(new_value, value);  // steals value
        else
            Py_XDECREF(value);
        Py_XDECREF(type);
        Py_XDECREF(tb);
        PyErr_Restore(new_type, new_value, new_tb);
        return;
    }
    PyErr_Restore(type, value, tb);
}

template<std::size_t N>
PyObject* sample(PyObject* out, PyObject* rng, double lam, Py_ssize_t layers,
                 Py_ssize_t discard, Py_ssize_t keep, const ising::Kernel<N>& kernel) {
    auto write = owned(PyObject_GetAttrString(out, "write"));
    auto poisson = owned(PyObject_GetAttrString(rng, "poisson"));
    auto integers = owned(PyObject_GetAttrString(rng, "integers"));
    auto params = owned(Py_BuildValue("(d)", lam));
    auto size = owned(Py_BuildValue("{s:n}", "size", layers));
    auto groups = owned(PyLong_FromSize_t(kernel.groups));
    auto den = owned(PyList_New(keep));
    auto num = owned(PyList_New(keep));
    std::string line;

    for (Py_ssize_t index = -discard; index < keep; ++index) {
        Draw draw;
        ising::Pair pair;
        try {
            // Call NumPy itself, including its buffered integer sampler.
            // No parallel stream, reimplementation or hidden prefetch.
            auto array = owned(PyObject_Call(poisson.get(), params.get(), size.get()));
            draw.orders = owned(PyObject_CallMethod(array.get(), "tolist", nullptr));
            draw.label = owned(PyObject_CallOneArg(integers.get(), groups.get()));
            if (PyBool_Check(draw.label.get()))
                fail(PyExc_ValueError, "Invalid boundary label");
            draw.label = owned(PyNumber_Index(draw.label.get()));

            line = '[';
            append_integer(line, index);
            const auto order = draw.parse(line, layers);
            const auto label = nonnegative(draw.label.get(), PyExc_ValueError);
            if (label >= kernel.groups)
                fail(PyExc_ValueError, "Invalid boundary label");
            append_integer(line, label);
            pair = kernel.moments(order, label);
        } catch (...) {
            translate_exception();
            record_failure(draw, write.get(), index, N == 4 ? layers / 2 : 0);
            return nullptr;
        }

        line += ',';
        append_float(line, pair.den);
        line += ',';
        append_float(line, pair.num);
        line += "]\n";
        auto text = owned(PyUnicode_FromStringAndSize(line.data(), line.size()));
        write_line(write.get(), text.get());
        if (index >= 0) {
            PyList_SET_ITEM(den.get(), index, owned(PyFloat_FromDouble(pair.den)).release());
            PyList_SET_ITEM(num.get(), index, owned(PyFloat_FromDouble(pair.num)).release());
        }
    }
    return PyTuple_Pack(2, den.get(), num.get());
}

PyObject* measure(PyObject*, PyObject* args) {
    PyObject *out, *rng, *rate, *length, *skip, *retained, *R, *t, *c;
    if (!PyArg_UnpackTuple(args, "measure", 9, 9, &out, &rng, &rate, &length,
                           &skip, &retained, &R, &t, &c))
        return nullptr;
    try {
        const auto layers = count(length);
        const auto discard = count(skip);
        const auto keep = count(retained);
        const double lam = PyFloat_AsDouble(rate);
        if (PyErr_Occurred())
            throw PythonError{};
        if (layers <= 0 || layers % 2 || keep <= 0 || PyBool_Check(rate) ||
            !std::isnormal(lam) || lam <= 0)
            fail(PyExc_ValueError, "Invalid measurement configuration");
        return with_model(R, t, c, [&](const auto& kernel) {
            return sample(out, rng, lam, layers, discard, keep, kernel);
        });
    } catch (...) {
        translate_exception();
        return nullptr;
    }
}

PyMethodDef methods[] = {
    {"measure", measure, METH_VARARGS,
     "measure(out, rng, lam, layers, discard, keep, R, t, c) -> retained D and K lists"},
    {"moments", moments, METH_VARARGS,
     "moments(R, t, c, order, label) -> one grouped (D, K) pair"},
    {nullptr, nullptr, 0, nullptr}
};

PyModuleDef module = {
    PyModuleDef_HEAD_INIT, "_ising_mc", "Compiled Ising measurement loop.",
    -1, methods, nullptr, nullptr, nullptr, nullptr
};

}  // namespace

PyMODINIT_FUNC PyInit__ising_mc() {
    Object result(PyModule_Create(&module));
    if (!result || PyModule_AddIntConstant(result.get(), "ABI", 1) < 0)
        return nullptr;
    return result.release();
}
