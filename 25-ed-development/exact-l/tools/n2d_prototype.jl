# N2d prototype: (a) can the highest-weight subspace be obtained directly from
# a sparse factorisation of the raising map, and (b) how much does a weaker
# filter tolerance buy? Both compared against the dense C2 eigenspace.
include(raw"X:\research\fuzzy sphere计算优化\kimi-ds\scripts\load.jl")
using O5Vector, LinearAlgebra, SparseArrays, Printf, SuiteSparse
BLAS.set_num_threads(1)

"""
Null space of a matrix from its SPQR factorisation with column pivoting:
`A * P = Q * R`, `R = [R11 R12; 0 0]` with `R11` r x r upper triangular, so
the kernel basis is `P * [-R11 \\ R12; I]`.
"""
function nullspace_from_spqr(F, n::Int)
    r = rank(F)
    R = F.R
    Y = R[1:r, 1:r] \ R[1:r, r+1:n]
    X = vcat(-Y, sparse(I, n - r, n - r))
    X[F.pcol, :] = X
    X
end

function prototype(N)
    ctx = O5Vector.ExactLContext(N)
    space = O5Vector.build_exact_l_space(N; L=0, M=0, q1=0, q2=0, parity=0, context=ctx)
    C2 = O5Vector.exact_operator(space, space, ctx.terms.C2, 0; key=:C2)
    isreal(C2) && (C2 = real.(C2))
    dense = O5Vector.flavour_hw_isometry(space; casimir=0.0, C2)
    println("== N=$N dim=$(length(space))  dense dim=$(dense.dim)  (dense W residual $(round(dense.residual, sigdigits=2)))")

    # (a) direct nullspace of the stacked raising map
    t_build = @elapsed E = O5Vector.flavour_raising_map(space)
    t_qr = @elapsed F = qr(E)
    r = rank(F)
    @printf("   raising map: size=%s nnz=%.3e built=%.2fs | SPQR %.2fs rank=%d nullity=%d nnz(R)=%.3e\n",
            string(size(E)), float(nnz(E)), t_build, t_qr, r, length(space) - r, float(nnz(F.R)))
    try
        t_null = @elapsed basis = nullspace_from_spqr(F, length(space))
        Q = Matrix(qr(Matrix(basis)).Q)
        @printf("   nullspace basis: %d vectors in %.2fs, nullity=%.1e, min overlap with dense = %.10f\n",
                size(basis, 2), t_null, norm(E * basis), minimum(svdvals(dense.W' * Q)))
    catch err
        @printf("   nullspace extraction failed: %s\n", sprint(showerror, err)[1:min(end,90)])
    end

    # (b) filter tolerance knob
    for tol in (1e-13, 1e-11, 1e-9, 1e-8)
        t = @elapsed it = O5Vector.flavour_hw_isometry_iter(space; casimir=0.0, C2=C2, tol=tol)
        @printf("   tol=%.0e: dim=%d k=%d degree=%d resid=%.2e %.2fs  min|overlap vs dense|=%.10f\n",
                tol, it.dim, it.block_width, it.degree, it.residual, t,
                minimum(svdvals(dense.W' * it.W)))
    end
end

prototype(6)
prototype(7)
prototype(8)
