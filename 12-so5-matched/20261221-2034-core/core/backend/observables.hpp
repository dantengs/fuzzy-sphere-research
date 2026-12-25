#pragma once
#include "greens.hpp"
#include <cstddef>
#include <utility>
#include <vector>

namespace dqcp {

// Unweighted, unconnected raw estimators for one chain at one sweep.
// Row-major. P = requested pair count, U = number of unique cuts in ascending
// order, R = singlet basis size. C = 8 spin channels, K = 22 individual M's.
// At N=2 the two ell=2 channels are absent, so C=6 and K=12.
struct Measurement {
    std::vector<Z> singlet_one;  // [U,R]
    std::vector<Z> singlet_two;  // [P,R,R], late by early
    std::vector<Z> components;   // [P,K], m=-ell,...,ell within a channel
    std::vector<Z> spin;         // [P,C], equal M averages
    std::vector<Z> spin_one;     // [U,C], only phi_para can be nonzero
    std::vector<Z> structure;    // [min(N,3)], S_L
    Z energy{}, m2{};            // m2 = S_0
    std::size_t refined = 0;     // number of pairs with extended tensor precision
};

class Observables {
public:
    Observables(const Config&, const Inputs&);
    Measurement measure(const Greens&) const;

private:
    int n_;
    double coupling_;
    std::size_t times_;
    std::vector<int> relatives_, widths_, op_row_;
    std::vector<double> w_, w0_, op_value_;
    std::vector<std::pair<std::size_t, std::size_t>> endpoints_;
};

} // namespace dqcp
