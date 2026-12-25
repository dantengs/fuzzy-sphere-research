#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstring>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace dqcp {
using Z = std::complex<double>;
using Shape = std::vector<size_t>;
inline void check(bool ok, const std::string& message) {
    if (!ok) throw std::runtime_error(message);
}

struct Config {
    int n, slices, width, warmup, block_length, measure_every;
    double dt, g, step, collective_step, bridge_weight, bridge_theta0, target;
    double max_condition, max_residual, dd_threshold;
    bool zeros;
    std::vector<std::pair<int,int>> pairs;
    std::vector<int> relatives;
    int checkpoint_every, trace;
    int total() const {return warmup + 3*block_length*measure_every;}
};

// The interchange format always uses little endian, C-order, no padding.
// Scalar entries are stored as length-one vectors, never broadcast implicitly.
template<typename T> inline const char* code();
template<> inline const char* code<int32_t>() {return "i4";}
template<> inline const char* code<uint64_t>() {return "u8";}
template<> inline const char* code<uint8_t>() {return "u1";}
template<> inline const char* code<double>() {return "f8";}
template<> inline const char* code<Z>() {return "c16";}
inline size_t elements(const Shape& shape) {
    size_t size=1;
    for (auto d:shape) {
        check(d>0 && size<=SIZE_MAX/d,"invalid tensor extent");
        size*=d;
    }
    return size;
}
struct Array {
    std::string type;
    Shape shape;
    std::vector<char> data;
};
struct Inputs {
    std::map<std::string,Array> arrays;
    template<class T> std::vector<T> get(std::string name, std::initializer_list<size_t> dims) const {
        auto& a=arrays.at(name);
        check(a.type==code<T>() && a.shape==Shape(dims) &&
              a.data.size()%sizeof(T)==0 && a.data.size()/sizeof(T)==elements(a.shape),
              "invalid dtype or dimensions for "+name);
        std::vector<T> v(a.data.size()/sizeof(T));
        std::memcpy(v.data(),a.data.data(),a.data.size());
        return v;
    }
    template<class T> void put(const std::string& name,const std::vector<T>& v,Shape shape) {
        check(v.size()==elements(shape),"invalid output shape "+name);
        auto& a=arrays[name];
        a.type=code<T>(); a.shape=std::move(shape);
        a.data.resize(sizeof(T)*v.size());
        std::memcpy(a.data.data(),v.data(),a.data.size());
    }
    template<class T> void append(const std::string& name,const std::vector<T>& row,Shape dims) {
        check(row.size()==elements(dims),"invalid row "+name);
        auto& a=arrays[name];
        if (a.shape.empty()) {
            a.shape=dims; a.shape.insert(a.shape.begin(),0); a.type=code<T>();
        }
        check(a.type==code<T>() && Shape(a.shape.begin()+1,a.shape.end())==dims,"changed layout "+name);
        auto p=reinterpret_cast<const char*>(row.data());
        a.data.insert(a.data.end(),p,p+sizeof(T)*row.size());
        ++a.shape[0];
    }
    template<class T> void sample(const std::string& name,T v) {
        append(name,std::vector<T>{v},{});
    }
};
} // namespace dqcp
