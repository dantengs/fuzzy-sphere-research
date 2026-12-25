#pragma once
#include "common.hpp"

namespace dqcp::scalar_pairs {

// C-order, raw unweighted moments of one field, before connected subtraction.
// Channels are V0,V2,... followed by D0,D1,...,D(n-1). For P time pairs and
// C=n+ceil(n/2), one and late are [P,C]; two is [P,C late,C early].
struct Moments {
    std::vector<Z> one,late,two;
};

class Basis {
public:
    explicit Basis(int n);
    int channels() const {return n_+(n_+1)/2;}
    // Use Greens::packed directly: [P,4,2n,2n] = D(b),D(a),G(b,a),H(a,b).
    // The optional timings in seconds exclude table and workspace setup.
    Moments measure(const std::vector<Z>& packed,std::vector<double>* timings=nullptr) const;
private:
    int n_;
    // For each s=a+b, a square real transform, k by a-max(0,s-n+1).
    std::vector<std::vector<long double>> tables_;
};
} // namespace dqcp::scalar_pairs
