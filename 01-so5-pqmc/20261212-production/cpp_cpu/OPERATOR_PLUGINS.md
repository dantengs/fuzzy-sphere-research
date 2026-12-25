# Compiled operator plugins

The ordinary extension path is to pass a Python list of built-in operator
specifications through `operators=`. Rank, angular momentum, valley matrix, and the two arbitrary dense
insertion matrices are data; they do not require a new kernel.

For a contraction outside those families, add a C++ translation unit that includes
`operators.hpp`. Derive an evaluator from `dq::OperatorPlugin`, register a factory
under an opcode of at least 1000, and link that translation unit into the native
library. The engine and measurement loop do not need modification. Registration
must finish before creating plans; concurrent registration is not supported.

```cpp
#include "operators.hpp"
namespace {
struct TraceExample final : dq::OperatorPlugin {
    double amplitude;
    explicit TraceExample(const dq_channel_desc &s) : amplitude(s.scale) {
        dq::need(s.component == 0, "example only returns a real component");
    }
    int width() const override { return 1; }
    void prepare_workspace(dq::PairContext &ctx) override {
        ctx.prepare_metric();
    }
    void evaluate(dq::PairContext &ctx, double *two, double *late,
                  double *early) override {
        two[0] = amplitude * amplitude *
                 (dq::trace(ctx.base_product(0)) +
                  dq::trace(ctx.base_product(1))).real();
        late[0] = early[0] = 0.;
    }
};
std::unique_ptr<dq::OperatorPlugin> make_trace(const dq_channel_desc &s,
                                            const dq::Tables &) {
    return std::make_unique<TraceExample>(s);
}
const bool registered = [] {
    dq::register_operator(1000, make_trace);
    return true;
}();
}
```

Select the linked evaluator in Python with `PluginOperator(name="trace_example",
opcode=1000)`. For a vector or matrix plugin, supply its `output_shape` and `endpoint_shape`
metadata, and return the same flattened width from the native evaluator's
`width()`. The plan checks each descriptor's declared width and the total native
width before measurement. Unknown
opcodes fail explicitly; there is no Python contraction callback in the sweep.

`prepare_workspace` runs before the allocation audit. Allocate plugin-owned
buffers there or in its constructor. During `evaluate`, write only `width()`
elements in each of the three output spans. Implement amplitude and component
semantics in the plugin; built-in scaling is not applied a second time.

`PairContext` supplies the eight input matrices in their documented order and
shares the following intermediates across evaluators for the current time pair:

* `metric_green(spin)` and `base_product(spin)` cache `J G J` and `J G J H`.
* `endpoint(late)` uses the cached effective pair operators at that endpoint.
* `bubble(greater)` caches both pair bubbles.
* `svd(spin)` returns the full-vector SVD of the appropriate hole propagator and
  its scaled elementary symmetric coefficients.
* `insertion(spin, matrix_id, left)` caches `V^H A_L^H J V` or `U^H J A_R U`.

Call `prepare_metric()` or `prepare_legacy()` from `prepare_workspace` if using
those caches, so their storage is allocated before a sweep. Override `max_rank()`
with the greatest degree required when using SVD or exclusion coefficients. The
plan then prepares both spin workspaces and queries LAPACK workspace before the
audit. Plugins must not request a degree greater than their declared maximum.

The SVD path assumes `gu=J hd^H J` and `gd=J hu^H J`; the direct native entry point
checks those identities. It retains all `2N` singular values without thresholding.
Pure coefficients and one-/two-index exclusions use positive recurrences in a
mantissa plus integer-exponent representation. Arbitrary mixed insertions still
involve signed or complex sums, and can exhibit physical cancellation. They do
not use tangent-polynomial subtraction or division by a singular value.

The standard preset explicitly selects the original `tensor_T` and `dT`
arithmetic. Arbitrary rank-two specifications use the stable SVD path by default.
Legacy slots are an internal exact-equivalence optimization, not a way to alter
an arbitrary operator's matrix or normalization.

## Three-point ABI

`dq_triple_plan` points to a contiguous matrix table, channel descriptors and
terms. Each `dq_triple_channel_desc` declares an opcode, ranks, spin signs,
term range, scale, component and output width. Each `dq_triple_term` carries
three matrix indices in late, middle, early order and a complex weight. The
late matrix in the table already includes the adjoint.

`dq_run_plan_ope` (replay) and `dq_run_live_plan_ope` (streaming) measure both
plans on the same sweeps. Triple output has shape
`[measured sweep, chain, triple, 3, plan width]`. Its three rows hold the
ordered product, middle one-point function and outer two-point function.
A one-body channel reserves one primary column and two auxiliary columns per
term for complex marginals used in the disconnected subtraction.
A singlet channel always stores its real outer Gram norm. Selecting
`component="imag"` takes the imaginary part of the triple and the middle
marginal, so their disconnected subtraction still uses the full real norm.

`dq_reduce_weighted_xf` reduces a raw `[samples,chains,stride]` buffer to
canonical per-chain weight sums, weighted numerators and means. A zero weight
skips the entire observation. A zero total gives a NaN mean.
`dq_run_live_plan_ope_accum` consumes the same three plugin rows as they are
measured and exports `[chains,count,3,width]` sums and means for each plan.
Select this live entry point with `run_chains_cpp(..., store_raw_ope=False)`.

`dq_measure_triple_plan` evaluates one triple directly. Pack 18 row-major
`complex128` matrices of shape $(2N,2N)$, starting with
`u1,d1,um,dm,u2,d2`, then `hu,hd,gu,gd` for each of
$(t_1,t_m),(t_m,t_2),(t_1,t_2)$ in that order. The direct entry point checks
$g_u=J h_d^\dagger J$ and $g_d=J h_u^\dagger J$. At coincident times use
$H=\rho$ and $G=I-\rho$. [ABI declarations](engine.h)

## Adding a three-point contraction

Put the evaluator and its registration in `cpp_cpu/plugins/*.cpp`. Rebuild
the library and select its unique opcode (at least 1000) in Python. This scalar
example puts the up-spin number at the middle and the identity at each endpoint.
Select it with `TriplePluginOperator("middle_number", 1001)`.

```cpp
#include "triple_operators.hpp"

namespace {
struct MiddleNumber final : dq::TripleOperatorPlugin {
    int width() const override { return 1; }
    void evaluate(dq::TripleContext &ctx, double *three, double *mid,
                  double *outer) override {
        mid[0] = dq::trace(ctx.density(1, 0)).real();
        outer[0] = 1.;
        three[0] = mid[0];
    }
};
std::unique_ptr<dq::TripleOperatorPlugin> make_number(
        const dq_triple_channel_desc &s, const dq::Tables &) {
    dq::need(s.scale == 1. && s.component == 0 && s.conjugate_sign == 1,
             "middle_number requires unit scale, real output and positive sign");
    return std::make_unique<MiddleNumber>();
}
const bool registered = [] {
    dq::register_triple_operator(1001, make_number);
    return true;
}();
}
```

`width()` must match the flattened Python `output_shape`. Override
`max_rank()` if the plugin uses SVD or exclusion coefficients and allocate
scratch in `prepare_workspace(TripleContext &)` before the sweep. Each
`evaluate` writes finite values to all three spans without allocating.
The plugin implements its own scale and component projection. The summary
exposes raw plugin components, leaving connected subtraction and ratio
definitions to the author's analysis. [Audited vector example](tests/triple_plugin.cpp)
