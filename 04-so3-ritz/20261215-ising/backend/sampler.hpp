#pragma once
#include "common.hpp"
#include "rng.hpp"
#include <array>
#include <cstdint>
#include <vector>

namespace dqcp {

// One logical PCG64 stream. All row-major arrays retain chronological order.
class Sampler {
public:
    Sampler(const Config&, const Inputs&);
    std::vector<double> fields;        // [slices,width]
    std::vector<Z> layers;             // [slices,2*n,2*n]
    double step, collective_step, log_target, reweight;
    int sweeps = 0, near_replays = 0, reference_replays = 0;
    bool collective_accepted = false;
    bool weight_midpoint = false;  // actual QR order for the last committed weight

    // Test-only injections indexed by completed sweeps. Disabled in production.
    int force_local = -1, force_collective = -1;

#ifdef DQCP_TEST_BOUNDARY
    // Observe both attempts after consuming the real collective draw. Only
    // the boundary test may replace that draw, never a weight or a decision.
    struct BoundaryProbe {
        virtual ~BoundaryProbe() = default;
        virtual double log_uniform(const Sampler&, bool reference, double draw,
                                   double ratio, double tolerance, const Pcg64::Words&) = 0;
        int one_sided = 0;
    };
    BoundaryProbe* boundary_probe = nullptr;
    struct LocalProbe {
        virtual ~LocalProbe() = default;
        virtual double last_log_uniform(const Sampler&,bool,double,const Pcg64::Words&)=0;
        std::vector<std::uint8_t> near_mask;
    };
    LocalProbe* local_probe = nullptr;
#endif

    Pcg64::Words rng_state() const { return rng_.words(); }
    // The caller restores the public state before invoking restore().
    void restore(const Pcg64::Words&);
    // Fixed-field regression with no draw or mutation of chain state.
    std::pair<double,double> evaluate_field(const std::vector<double>&) const;
    std::vector<std::uint8_t> sweep();

private:
    Config config_;
    Pcg64 rng_;
    std::vector<Z> orbitals_, rotations_;
    std::vector<double> rho_;
    // Scratch is fully overwritten before use, including after failed attempts.
    std::vector<double> next_, moved_, logu_, shift_;
    std::vector<Z> effective_, candidate_;
    void propagate_into(const std::vector<double>& x,std::vector<Z>& b) const;
    std::vector<Z> propagate(const std::vector<double>&) const;
    std::vector<std::uint8_t> attempt(bool reference);
};
} // namespace dqcp
