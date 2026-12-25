// Accumulate one AB validation panel. Products are reusable within a row
// interval but weights and output slices must be applied in the input order.
#include "views.hpp"
#include <map>
#include <limits>
#if !__has_include(<Python.h>)
extern "C" long PyLong_AsLong(PyObject*);
extern "C" double PyFloat_AsDouble(PyObject*);
extern "C" PyObject *PyErr_Occurred();
#endif

struct Matrix {
    double *p;
    int rows,cols,pitch,inc;
    CBLAS_TRANSPOSE t;
    bool init(const View &v) {
        p=v.ptr(); rows=v.dim(0); cols=v.dim(1); inc=v.step(0);
        if (v.step(1)==1 && (rows==1 || inc>=cols)) {
            t=CblasNoTrans; pitch=std::max(inc,cols);
        } else if (inc==1 && (cols==1 || v.step(1)>=rows)) {
            t=CblasTrans; pitch=std::max(v.step(1),rows);
        } else return false;
        return true;
    }
};

struct Product { Matrix r,a; int cols,offset; };
struct Add { int product,col; double weight; };
struct Key {
    PyObject *r, *a;
    bool operator==(Key x) const { return r==x.r && a==x.a; }
};
struct Hash {
    size_t operator()(Key k) const {
        return (size_t(k.r)>>4)*1000003u ^ (size_t(k.a)>>4);
    }
};
struct Row {
    int length=0, total=0;
    std::unordered_map<Key,int,Hash> lookup;
    std::vector<Product> products;
    std::vector<Add> adds;
};
struct Task { Row *block; int begin,offset,count; };

extern "C" int assemble(PyObject *output, PyObject *items, int n, int rev, int threads,
                        long long *stats) try {
    View out;
    if (!out.read(output,0,2) || !out.dense() || out.b.readonly ||
        threads<1 || threads>64 || n<1) return -1;
    const int h=out.dim(0), w=out.dim(1);
    std::map<int,Row> rows;
    long long flops=0, unique=0;
    // Strong array references in the Python list live through the whole call.
    for (int i=0;i<n;++i) {
        PyObject *p=PyList_GetItem(items,i);
        if (!p) return -2;
        Key key{PyTuple_GetItem(p,0),PyTuple_GetItem(p,1)};
        auto wt=PyTuple_GetItem(p,2), at=PyTuple_GetItem(p,3), to=PyTuple_GetItem(p,4);
        if (!wt || !at || !to || !key.r || !key.a) return -2;
        const long y=PyLong_AsLong(at), x=PyLong_AsLong(to);
        const double weight=PyFloat_AsDouble(wt);
        if (PyErr_Occurred() || x<0 || x>=w || y<0 || y>=h) return -3;
        Row &r=rows[int(y)];
        auto [pos, fresh]=r.lookup.emplace(key,int(r.products.size()));
        if (fresh) {
            View vr,va;
            Product u;
            if (!vr.read(p,0,2) || !va.read(p,1,2) || !u.r.init(vr) || !u.a.init(va)) return -4;
            if (rev) {
                std::swap(u.a.rows,u.a.cols);
                u.a.t=u.a.t==CblasTrans ? CblasNoTrans : CblasTrans;
            }
            if (u.r.cols!=u.a.rows || (r.length && r.length!=u.r.rows) ||
                y+u.r.rows>h) return -5;
            u.cols=u.a.cols;
            u.offset=r.total;
            r.length=u.r.rows;
            if (u.cols>(1<<18)-r.total) return -6; // Python fallback before any write
            r.total+=u.cols;
            r.products.push_back(u);
            flops+=2LL*u.r.rows*u.r.cols*u.cols;
            ++unique;
        }
        if (x+r.products[pos->second].cols>w) return -7;
        r.adds.push_back({pos->second,int(x),weight});
    }
    std::vector<Task> tasks;
    int end=0, stride=0;
    for (auto &[begin, row]:rows) {
        if (end>begin) return -8;
        end=begin+row.length;
        int step=std::min({128, (1<<18)/row.total, std::max(8,h/threads)});
        for (int j=0;j<row.length;j+=step) {
            int count=std::min(step,row.length-j);
            tasks.push_back({&row,begin,j,count});
            stride=std::max(stride,row.total*count);
        }
    }
    const int lanes=flops<500000 ? 1 : std::min(threads,int(tasks.size()));
    stride=(stride+7)&~7;
    std::unique_ptr<double[]> workspace(new double[size_t(lanes)*stride]);
    double *dst=out.ptr();
    int failed=0,used=0;
    #pragma omp parallel num_threads(lanes) if(lanes>1) reduction(|:failed)
    {
        int prev=mkl_set_num_threads_local(1);
        failed |= mkl_get_max_threads()!=1;
        int id=omp_get_thread_num();
        if (!id) used=omp_get_num_threads();
        double *buf=workspace.get()+size_t(stride)*id;
        #pragma omp for schedule(dynamic,1)
        for (int j=0;j<int(tasks.size());++j) {
            const auto [block,begin,offset,count]=tasks[j];
            for (const auto &p:block->products) {
                cblas_dgemm(CblasRowMajor,p.r.t,p.a.t,count,p.cols,p.r.cols,1.,
                    p.r.p+size_t(offset)*p.r.inc,p.r.pitch,p.a.p,p.a.pitch,
                    0.,buf+count*p.offset,p.cols);
            }
            for (auto &a:block->adds) {
                auto &p=block->products[a.product];
                for (int i=0;i<count;++i) {
                    double *y=dst+size_t(begin+offset+i)*w+a.col;
                    double *z=buf+count*p.offset+i*p.cols;
                    for (int k=0;k<p.cols;++k) y[k]+=a.weight*z[k];
                }
            }
        }
        mkl_set_num_threads_local(prev);
    }
    stats[0]=unique; stats[1]=flops; stats[2]=8LL*stride*lanes;
    return failed ? 0 : used;
} catch (...) { return -9; }
