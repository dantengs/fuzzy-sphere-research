#pragma once
#include "common.hpp"

namespace dqcp {

// One spin block, d = 2*n. All public arrays are row-major in orbital/valley
// order. For a pair (a,b), rows of G refer to b and rows of H refer to a.
struct Greens {
    std::vector<Z> packed;    // [pair, 4, d, d] = D(b), D(a), G(b,a), H(a,b)
    std::vector<Z> middle;    // D(floor(slices/2)), including when not a requested cut
    double condition = 1;     // Max binary64 normalized cut or endpoint overlap condition
    double spread = 0;        // Across-cut spread of log|det| after any refinement
    bool promoted = false;    // Recomputed from supplied layers with 113-bit significand
    double qr_residual = 0;
    double projector_residual = 0;
};

// Canonical half-filled trial T[:,j]=e_(2j). layers[s] maps cut s to cut s+1.
// Local residual gates do not certify the accumulated transport error.
Greens greens(const Config&, const std::vector<Z>& layers);

} // namespace dqcp
