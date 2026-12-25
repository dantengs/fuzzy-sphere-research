// Test fixture linked only into the allocation-audited library.
#include "triple_operators.hpp"

namespace {
class DensityAndNorm final : public dq::TripleOperatorPlugin {
    dq::Mat product;

public:
    int width() const override { return 2; }
    int max_rank() const override { return 1; }

    void prepare_workspace(dq::TripleContext &ctx) override {
        product = dq::Mat(ctx.d, ctx.d);
    }
    void evaluate(dq::TripleContext &ctx, double *three, double *mid, double *outer) override {
        const dq::Mat &rho = ctx.density(1, 0);
        dq::gemm(product, rho, rho);
        mid[0] = dq::trace(rho).real();
        mid[1] = dq::trace(product).real();
        for (int spin = 0; spin < 2; ++spin) {
            outer[spin] = ctx.outer(spin).polynomial.all[1].value();
            three[spin] = mid[spin] * outer[spin];
        }
    }
};
std::unique_ptr<dq::TripleOperatorPlugin> factory(const dq_triple_channel_desc &desc,
                                                  const dq::Tables &) {
    dq::need(desc.component == 0 && desc.scale == 1., "invalid density test plugin convention");
    return std::make_unique<DensityAndNorm>();
}
const bool registered = [] {
    dq::register_triple_operator(147960011, factory);
    return true;
}();

// Observe the workspace selected by the other channels, without requesting
// any singlet rank of our own. Four scalar columns correspond to V0,V2,V4,stress.
struct SingletWorkspaceProbe final : dq::TripleOperatorPlugin {
    int width() const override { return 4; }
    void evaluate(dq::TripleContext &ctx, double *three, double *mid, double *outer) override {
        for (int kind = 0; kind < 4; ++kind) {
            three[kind] = double(ctx.singlet_coefficients[0][kind].pair.size());
            mid[kind] = double(ctx.singlet_coefficients[1][kind].pair.size());
            outer[kind] = 0.;
        }
    }
};
const bool probe_registered = [] {
    dq::register_triple_operator(147960012, [](const dq_triple_channel_desc &, const dq::Tables &)
            -> std::unique_ptr<dq::TripleOperatorPlugin> {
        return std::make_unique<SingletWorkspaceProbe>();
    });
    return true;
}();
} // namespace
