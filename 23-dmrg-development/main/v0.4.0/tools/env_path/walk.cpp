// CPython 3.9, entered through ctypes.PyDLL. The caller retains the GIL.
// Dispatch only. The verified queue, large-tile fallback and all numerical
// operations (including coefficient cache misses) are the original ones.
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <unordered_map>
#include <vector>

// Same compute image as tools/env_batch/project.cpp. Use only public API calls.
#if __has_include(<Python.h>)
#include <Python.h>
#else
struct PyObject;
using Py_ssize_t = std::ptrdiff_t;
extern "C" {
void Py_DecRef(PyObject *);
PyObject *PyErr_Occurred(void);
PyObject *PyTuple_GetItem(PyObject *, Py_ssize_t);
PyObject *PyTuple_Pack(Py_ssize_t, ...);
Py_ssize_t PyList_Size(PyObject *);
PyObject *PyList_GetItem(PyObject *, Py_ssize_t);
int PyList_Append(PyObject *, PyObject *);
int PyDict_Next(PyObject *, Py_ssize_t *, PyObject **, PyObject **);
PyObject *PyDict_GetItemWithError(PyObject *, PyObject *);
PyObject *PyObject_GetAttrString(PyObject *, const char *);
PyObject *PyObject_GetItem(PyObject *, PyObject *);
PyObject *PyObject_CallFunctionObjArgs(PyObject *, ...);
PyObject *PyObject_CallObject(PyObject *, PyObject *);
int PyObject_RichCompareBool(PyObject *, PyObject *, int);
long PyLong_AsLong(PyObject *);
}
constexpr int Py_LT=0;
#endif

namespace {
using Obj=PyObject *;
inline Obj ok(Obj x) {
    if (!x) throw std::runtime_error("missing object");
    return x;
}
struct Owner {
    Obj p;
    explicit Owner(Obj x):p(ok(x)) {}
    Owner(const Owner &)=delete;
    ~Owner() { Py_DecRef(p); }
};
inline Obj at(Obj x, int i) { return ok(PyTuple_GetItem(x,i)); }
inline long number(Obj x, int i) {
    long a=PyLong_AsLong(at(x,i));
    if (a==-1 && PyErr_Occurred()) throw std::runtime_error("integer");
    return a;
}
inline Obj lookup(Obj map,Obj key) {
    Obj x=PyDict_GetItemWithError(map,key);
    if (!x && PyErr_Occurred()) throw std::runtime_error("bad key");
    return x;
}
struct Way { Obj q,view,channel,index; };
struct Ways {
    std::vector<int> order;
    std::array<std::vector<Way>,5> entries;
    explicit Ways(Obj ways) {
        Py_ssize_t pos=0;
        Obj n,list;
        while (PyDict_Next(ways,&pos,&n,&list)) {
            long key=PyLong_AsLong(n);
            if (key<0 || key>=5) throw std::runtime_error("occupation");
            order.push_back(int(key));
            auto &rows=entries[key];
            auto count=PyList_Size(list);
            rows.reserve(count);
            for (Py_ssize_t j=0;j<count;++j) {
                Obj x=ok(PyList_GetItem(list,j));
                rows.push_back({at(x,0),at(x,1),at(x,2),at(x,3)});
            }
        }
    }
};

struct Pair {
    Obj q,p;
    bool operator==(Pair other) const { return q==other.q && p==other.p; }
};
struct Hash {
    std::size_t operator()(Pair x) const {
        return (reinterpret_cast<std::uintptr_t>(x.q)>>4)*2654435761u+
               (reinterpret_cast<std::uintptr_t>(x.p)>>4);
    }
};
struct Shape {
    std::int64_t h,x,y;
    explicit Shape(Obj a) {
        Owner shape(PyObject_GetAttrString(a,"shape"));
        h=number(shape.p,0); x=number(shape.p,1); y=number(shape.p,2);
        if (std::min({h,x,y})<1 || std::max({h,x,y})>(1<<20))
            throw std::runtime_error("bad panel");
    }
};
struct Destination {
    Owner data;
    Shape shape;
    explicit Destination(Obj a):data(a),shape(a) {}
};
struct Route { Obj edge,cache; int dn; bool triangular; };
using Routes=std::vector<Route>;
using Key=std::pair<long,long>;
struct KeyHash {
    std::size_t operator()(const Key &x) const {
        return std::size_t(x.first)*2654435761u+std::size_t(x.second);
    }
};

struct Queue {
    Obj items,flush,large,none,miss,create,sign[2];
    bool rect;
    // A label q is the key from exactly one paths.items() iteration. Both
    // views use that *same* object. Pointer keys are local to this call.
    std::unordered_map<Pair,Destination,Hash> out;
    explicit Queue(Obj args):
        items(at(args,4)),flush(at(args,5)),large(at(args,6)),none(at(args,7)),
        miss(at(args,8)),create(at(args,9)),sign{at(args,10),at(args,11)},rect(number(args,12)) {}

    void emit(const Way &y,const Way &x,Obj c,Obj panel,const Shape &s) {
        Pair k{y.q,x.q};
        auto it=out.find(k);
        if (it==out.end()) {
            Obj a=ok(PyObject_CallFunctionObjArgs(create,k.q,k.p,c,nullptr));
            it=out.try_emplace(k,a).first;
        }
        const auto &d=it->second;
        Obj left=rect ? none : y.view;
        auto send=[&](Obj target) {
            // Views.project oversized guard. In ket-only mode target has
            // s.x rows (the uncompressed input leg), not the whole d.shape.x.
            if (std::max(s.h,d.shape.h)*std::max(s.x*s.y,(rect?s.x:d.shape.x)*d.shape.y)>(1<<18)) {
                Owner done(PyObject_CallFunctionObjArgs(large,target,c,panel,left,x.view,nullptr));
                return;
            }
            Owner tile(PyTuple_Pack(5,target,c,panel,left,x.view));
            if (PyList_Append(items,tile.p)) throw std::runtime_error("queue append");
            if (PyList_Size(items)>=8192) {
                Owner done(PyObject_CallObject(flush,nullptr));
            }
        };
        if (rect) {
            Owner target(PyObject_GetItem(d.data.p,y.view));
            send(target.p);
        } else {
            send(d.data.p);
        }
    }

    void tile(const Way &y,const Way &x,const Route &edge,int negative,Obj panel,const Shape &s) {
        if (edge.triangular) {
            int lower=PyObject_RichCompareBool(y.q,x.q,Py_LT);
            if (lower<0) throw std::runtime_error("label comparison");
            if (lower) return;
        }
        Owner key(PyTuple_Pack(3,y.index,x.index,sign[negative]));
        Obj hit=lookup(edge.cache,key.p);
        if (hit) {
            if (hit!=none) emit(y,x,hit,panel,s);
            return;
        }
        Owner value(PyObject_CallFunctionObjArgs(miss,edge.edge,key.p,y.channel,x.channel,nullptr));
        if (value.p!=none) emit(y,x,value.p,panel,s);
    }
};
} // namespace

extern "C" int walk(Obj args) try {
    Obj blocks=at(args,0),ways=at(args,1),inputs=at(args,2),routes=at(args,3);
    Queue queue(args);
    bool rev=number(args,13);
    std::unordered_map<Key,Routes,KeyHash> links;
    std::unordered_map<Obj,Ways> lists;
    Py_ssize_t pos=0;
    Obj e,terms;
    while (PyDict_Next(routes,&pos,&e,&terms)) {
        auto &rows=links[{number(e,0),number(e,1)}];
        auto count=PyList_Size(terms);
        for (Py_ssize_t i=0;i<count;++i) {
            Obj term=ok(PyList_GetItem(terms,i));
            rows.push_back({at(term,1),at(term,2),int(number(term,0)),bool(number(term,3))});
        }
    }
    pos=0;
    Obj pair,panel;
    while (PyDict_Next(blocks,&pos,&pair,&panel)) {
        Obj a=at(pair,0),b=at(pair,1);
        Obj aw=lookup(ways,a),bw=lookup(inputs,b);
        if (!aw || !bw) continue;
        long bn=number(b,0),dn=number(a,0)-bn;
        auto edges=links.find({dn,number(a,3)-number(b,3)});
        if (edges==links.end()) continue;
        const auto &left=lists.try_emplace(aw,aw).first->second;
        const auto &right=lists.try_emplace(bw,bw).first->second;
        Shape shape(panel);
        for (const auto &edge:edges->second) {
            for (int m:right.order) {
                int n=m+edge.dn;
                if (n<0 || n>=5) continue;
                int negative=(rev ? m*dn : bn*edge.dn)&1L;
                for (const auto &y:left.entries[n])
                    for (const auto &x:right.entries[m])
                        queue.tile(y,x,edge,negative,panel,shape);
            }
        }
    }
    return 0;
} catch (...) { return -1; }
