# N2a/N2b verification: the rewritten Chebyshev filter against the dense
# eigenspace (N<=7) and against the pre-N2 settings (oversample 1.6, single
# chunk) inside the same code.
include(raw"X:\research\fuzzy sphere计算优化\kimi-ds\scripts\load.jl")
using O5Vector, LinearAlgebra, Printf
BLAS.set_num_threads(1)

function run(N; q1=0, parity=0, casimir=0.0, label="")
    ctx = O5Vector.ExactLContext(N)
    space = O5Vector.build_exact_l_space(N; L=0, M=0, q1, q2=0, parity, context=ctx)
    C2 = O5Vector.exact_operator(space, space, ctx.terms.C2, 0; key=:C2)
    isreal(C2) && (C2 = real.(C2))
    println("== N=$N $label  dim=$(length(space))")
    dense = nothing
    if length(space) <= 20_000
        t = @elapsed dense = O5Vector.flavour_hw_isometry(space; casimir, C2)
        @printf("   dense          dim=%d  residual=%.2e  (%.1fs)\n", dense.dim, dense.residual, t)
    end
    for (name, kw) in (("legacy settings", (; oversample=1.6, oversample_max=1.6, chunk=10^9)),
                       ("N2a/N2b          ", (; oversample=1.15, oversample_max=1.6, chunk=256)),
                       ("N2a/N2b chunk=32 ", (; oversample=1.15, oversample_max=1.6, chunk=32)))
        t = @elapsed it = O5Vector.flavour_hw_isometry_iter(space; casimir, C2, tol=1e-13, kw...)
        extra = isnothing(dense) ? "" :
            @sprintf("  min|overlap vs dense|=%.12f", minimum(svdvals(dense.W' * it.W)))
        @printf("   %s dim=%d probe=%d k=%d degree=%d resid=%.2e (%.1fs)%s\n",
                name, it.dim, it.probe, it.block_width, it.degree, it.residual, t, extra)
    end
end

run(6)
run(7)
run(8)
