// Diagnostic only. Follow fastenv._project's two contraction orders and
// native_gemm.cpp's destination ownership and single-thread LP64 MKL.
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

struct Op {
    double *dst, *c, *m, *l, *r;
    int n,u,v,h,x,y,ldl,ldr,pitch,next=-1;
    CBLAS_TRANSPOSE tl,tr;
    int scratch;

    bool load(PyObject *args, PyObject *none) {
        View D,C,M,L,R;
        bool full = PyTuple_GetItem(args,3)!=none;
        if (!D.read(args,0,3) || !C.read(args,1,2) || !M.read(args,2,3) ||
            (full && !L.read(args,3,2)) || !R.read(args,4,2)) return false;
        dst=D.ptr(); c=C.ptr(); m=M.ptr(); l=L.ptr(); r=R.ptr();
        n=M.dim(0); u=M.dim(1); v=M.dim(2); h=C.dim(0);
        x=full ? L.dim(1) : u; y=R.dim(1); pitch=D.step(0);
        if (!C.dense() || !M.dense() || D.b.readonly || C.dim(1)!=n ||
            R.dim(0)!=v || (full && L.dim(0)!=u) || D.dim(0)!=h ||
            D.dim(1)!=x || D.dim(2)!=y || D.step(2)!=1 || D.step(1)!=y ||
            pitch<1LL*x*y) return false;
        // Frames may be slices of either row-major or column-major arrays.
        if (full && L.step(1)!=1 && L.step(0)!=1) return false;
        if (R.step(1)!=1 && R.step(0)!=1) return false;
        tl=full && L.step(1)==1 ? CblasTrans : CblasNoTrans;
        tr=R.step(1)==1 ? CblasNoTrans : CblasTrans;
        ldl=!full ? 0 : (tl==CblasTrans ? L.step(0) : L.step(1));
        ldr=tr==CblasTrans ? R.step(1) : R.step(0);
        if ((full && ldl<(tl==CblasTrans ? x : u)) || ldr<(tr==CblasTrans ? v : y)) return false;
        long long vol=std::max({1LL*u*v,1LL*x*y,std::min(1LL*x*v,1LL*u*y)});
        if (vol*std::max(n,h)>(1<<18)) return false; // oversized tasks stay on original path
        scratch=std::min(n*x*y,h*u*v)+(l ? std::min(x*v,u*y) : 0)+x*y;
        return true;
    }

    void run(double *buf) const {
        constexpr auto N=CblasNoTrans;
        bool first=n*x*y < h*u*v; // project the legs before changing channels
        int count=first ? n : h;
        double *mid=buf+count*(first ? x*y : u*v);
        double *one=mid+(l ? std::min(x*v,u*y) : 0);
        if (!first)
            cblas_dgemm(CblasRowMajor,N,N,h,u*v,n,1.,c,n,m,u*v,0.,buf,u*v);
        for (int i=0;i<count;++i) {
            auto a=(first ? m : buf)+i*u*v;
            auto z=first ? buf+i*x*y : one;
            if (!l) {
                cblas_dgemm(CblasRowMajor,N,tr,u,y,v,1.,a,v,r,ldr,0.,z,y);
            } else if (x*v<=u*y) {
                cblas_dgemm(CblasRowMajor,tl,N,x,v,u,1.,l,ldl,a,v,0.,mid,v);
                cblas_dgemm(CblasRowMajor,N,tr,x,y,v,1.,mid,v,r,ldr,0.,z,y);
            } else {
                cblas_dgemm(CblasRowMajor,N,tr,u,y,v,1.,a,v,r,ldr,0.,mid,y);
                cblas_dgemm(CblasRowMajor,tl,N,x,y,u,1.,l,ldl,mid,y,0.,z,y);
            }
            if (!first)
                for (int j=0;j<x*y;++j) dst[i*pitch+j]+=z[j];
        }
        if (first)
            cblas_dgemm(CblasRowMajor,N,N,h,x*y,n,1.,c,n,buf,x*y,1.,dst,pitch);
    }
};

extern "C" int project(PyObject *items, PyObject *none, int count, int threads) try {
    std::vector<Op> ops(count);
    std::vector<int> heads;
    std::unordered_map<double*,int> tails;
    int stride=0;
    for (int i=0;i<count;++i) {
        auto args=PyList_GetItem(items,i);
        if (!args || !ops[i].load(args,none)) return -1-i;
        stride=std::max(stride,ops[i].scratch);
        // inputs mode has disjoint row slices of a destination. Identical
        // slices have the same starting address and must stay in order.
        auto [entry,added]=tails.emplace(ops[i].dst,i);
        if (added) heads.push_back(i);
        else { ops[entry->second].next=i; entry->second=i; }
    }
    stride=(stride+7)&~7;
    std::unique_ptr<double[]> space(new double[size_t(stride)*threads]);
    int failed=0,used=0;
    #pragma omp parallel num_threads(threads) reduction(|:failed)
    {
        int prev=mkl_set_num_threads_local(1);
        failed |= mkl_get_max_threads()!=1;
        int id=omp_get_thread_num();
        if (!id) used=omp_get_num_threads();
        #pragma omp for schedule(dynamic,4)
        for (int j=0;j<int(heads.size());++j)
            for (int i=heads[j];i>=0;i=ops[i].next)
                ops[i].run(space.get()+size_t(stride)*id);
        mkl_set_num_threads_local(prev);
    }
    return failed ? 0 : used;
} catch (...) { return 0; }
