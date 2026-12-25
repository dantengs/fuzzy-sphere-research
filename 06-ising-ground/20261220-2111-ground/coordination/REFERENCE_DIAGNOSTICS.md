# Ground r1 reference diagnostics

Apply per ED row before comparison (ground.jl:23–58, PLAN_GROUND.md:124–128). Use the frozen N=5 and V0=9.5. No MC inputs.

Require every expected point and beta with matching couplings, both failure cells present and empty, finite targets and finite required diagnostics. Require positive integer multiplicity within the fixed-number dimension, 0 ≤ cluster_width ≤ 2 eta, cluster_gap > 4 eta, and 0 < q_low ≤ q ≤ q_high ≤ 1. Keep ED success checks and the plan's residual limit. Require hermiticity, eigen_residual, orthogonality and projection_residual each in [0,1e-8], eta ≥ 0 and r = projection_residual < 1.

Set a = sqrt(q). Reconstruct da directly as in ground.jl:33, without differencing clipped q endpoints.

    da = min(1, orthogonality + 2*eta/(cluster_gap - 2*eta))
    B  = N*abs(h) + floor(N*N/4)*max(9.5, abs(V1))

Require a > da and q_low > 0. The gap check above excludes the ED fallback da = 1. On the fixed-Ne space ||X/N|| ≤ 1. The interaction preserves spin populations and sums at most floor(N²/4) opposite-spin pairs in any population block. Each ordered pair has norm max(9.5, |V1|) by orthogonality of the two projectors. The triangle inequality gives ||H|| ≤ B.

Use exactly these four absolute diagnostics.

    u_E0     = eta
    u_x0     = 2*da/a
    u_E_beta = 2*B*r
    u_x_beta = 2*r

Require each finite and ≤ 1e-8, inclusively. Missing, failed, unsupported or unresolved references fail the screen. Retain rows and reasons. No fallback or adjustment to comparison tolerances.

For nonzero unnormalized vectors v,t let P_t project onto the ray of t. Then sin(angle) = ||(I-P_t)v||/||v|| ≤ ||v-t||/||v||. The normalized rank-one projectors differ in trace norm by 2 sin(angle), so the expectation difference is at most 2 ||O|| times that relative vector discrepancy. For v=w and t=w_direct, r uses precisely this denominator. This bounds disagreement of the two propagated expectations given the vector discrepancy, without assuming their norms equal. For x0 the same argument assumes da estimates the norm error of the **vector** P0 D, beyond merely estimating its length, and uses computed norm a.

These are numerical consistency estimates. eta estimates eigensystem error, and da assumes a separated, correctly identified ground cluster and a reliable subspace perturbation estimate. The propagation methods share the assembled Hamiltonian and may share errors. None of these diagnostics certifies exact-arithmetic accuracy or exact degeneracy.
