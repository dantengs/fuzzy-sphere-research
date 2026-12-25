#pragma once
// Same CPython 3.9 reader as the sibling env_batch/project.cpp experiment.
#include <algorithm>
#include <cstddef>
#include <cstring>
#include <memory>
#include <unordered_map>
#include <vector>
#include <mkl_cblas.h>
#include <mkl_service.h>
#include <omp.h>

// The compute image has CPython 3.9 but no development headers. Public
// CPython 3.9 buffer API declarations used by the ctypes.PyDLL boundary.
// No object internals are read. The caller holds strong references and
// the GIL until all workers finish. Only the calling thread uses Python.
#if __has_include(<Python.h>)
#include <Python.h>
#else
using Py_ssize_t = std::ptrdiff_t;
struct PyObject;
struct Py_buffer {
    void *buf;
    PyObject *obj;
    Py_ssize_t len, itemsize;
    int readonly, ndim;
    char *format;
    Py_ssize_t *shape, *strides, *suboffsets;
    void *internal;
};
extern "C" {
PyObject *PyList_GetItem(PyObject *, Py_ssize_t);
PyObject *PyTuple_GetItem(PyObject *, Py_ssize_t);
int PyObject_GetBuffer(PyObject *, Py_buffer *, int);
void PyBuffer_Release(Py_buffer *);
}
constexpr int PyBUF_STRIDES = 0x18, PyBUF_FORMAT = 4;
#endif
static_assert(sizeof(Py_buffer)==80 && sizeof(MKL_INT)==4);

struct View {
    Py_buffer b{};
    ~View() { if (b.obj) PyBuffer_Release(&b); }
    bool read(PyObject *args, int pos, int rank) {
        auto obj = PyTuple_GetItem(args,pos);
        if (!obj || PyObject_GetBuffer(obj,&b,PyBUF_STRIDES|PyBUF_FORMAT)) return false;
        if (b.ndim!=rank || b.itemsize!=8 || !b.format || std::strcmp(b.format,"d") ||
            !b.strides || b.suboffsets) return false;
        for (int i=0;i<rank;++i)
            if (b.shape[i]<1 || b.shape[i]>(1<<20) || b.strides[i]<=0 ||
                b.strides[i]%8 || b.strides[i]/8>INT32_MAX) return false;
        return true;
    }
    double *ptr() const { return static_cast<double *>(b.buf); }
    int dim(int i) const { return b.shape[i]; }
    int step(int i) const { return b.strides[i]/8; }
    bool dense() const {
        int pitch=1;
        for (int i=b.ndim-1;i>=0;--i) {
            if (step(i)!=pitch || dim(i)>INT32_MAX/pitch) return false;
            pitch *= dim(i);
        }
        return true;
    }
};
