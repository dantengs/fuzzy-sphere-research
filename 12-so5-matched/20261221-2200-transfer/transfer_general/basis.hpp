#pragma once
#include <array>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace tg {
using Counts = std::array<int,4>;
constexpr int max_n=8;
inline void check(bool ok, const char* why) {
    if (!ok) throw std::runtime_error(why);
}
inline int bits(unsigned m) { return __builtin_popcount(m); }
inline int sign(int k) { return (k&1) ? -1 : 1; }

// Flavor-major orbitals (f=0,1,2,3), within flavor ascending j.
// A determinant index within one factor is its rank by increasing bit mask.
struct Catalog {
    int n;
    std::array<std::vector<int>,max_n+1> masks;
    std::array<int,1<<max_n> rank{},moment{};
    explicit Catalog(int n_) : n(n_) {
        check(n>=2 && n<=max_n,"unsupported orbital count");
        for (int m=0;m<(1<<n);++m) {
            auto& group=masks[bits(m)];
            rank[m]=int(group.size());
            group.push_back(m);
            for (int j=0;j<n;++j) if (m & (1<<j)) moment[m]+=j;
        }
    }
};

struct Shape {
    Counts count, width, stride;
    int size;
    Shape(const Catalog& c, Counts counts):count(counts),size(1) {
        for (int f=3;f>=0;--f) {
            check(count[f]>=0 && count[f]<=c.n,"particle count out of bounds");
            width[f]=int(c.masks[count[f]].size());
            stride[f]=size;
            size*=width[f];
        }
    }
    int index(Counts pos) const {
        int x=0;
        for (int f=0;f<4;++f) x+=pos[f]*stride[f];
        return x;
    }
};

struct Layout {
    int spin, dim=0;
    std::vector<Shape> blocks;
    std::vector<int> offset;
    Layout(const Catalog& c,int s):spin(s) {
        check(spin==0||spin==1,"unsupported spin sector");
        for (int k=s;k<=c.n;++k) {
            // N_up=n+s, N_down=n-s, N_valley0=n.
            blocks.emplace_back(c,Counts{k,c.n+s-k,c.n-k,k-s});
            offset.push_back(dim);
            dim+=blocks.back().size;
        }
    }
};

// Parity of a creation or annihilation, including all lower flavors.
inline int wedge(const Counts& counts,int f,int mask,int j) {
    int parity=bits(mask & ((1<<j)-1));
    for (int i=0;i<f;++i) parity+=counts[i];
    return sign(parity);
}
} // namespace tg
