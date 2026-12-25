# Exact highest-weight dimension and basis from an SPQR null space of the
# stacked raising map: a cheap, deterministic alternative to a dense C2
# diagonalisation for cross-checking the Chebyshev extractor.
#
#   julia --project=. experiments/spqr_nullity.jl N [L q1 parity] [basis]
#
# Prints the raising-map size/nnz, the SPQR rank and the exact nullity
# (= HW dimension), the fill-in nnz(R) and the timings. With `basis` it also
# extracts the null-space basis and reports ||E W|| and the orthonormality
# defect.
using O5Vector, LinearAlgebra, SparseArrays, Printf

"""Null space of `A*P = Q*R` with column pivoting: `P * [-R11\\R12; I]`."""
function nullspace_from_spqr(F, n::Int)
    r = rank(F)
    R = F.R
    Y = R[1:r, 1:r] \ R[1:r, r+1:n]
    X = vcat(-Y, sparse(I, n - r, n - r))
    X[F.pcol, :] = X
    X
end

function main(N::Int; L=0, q1=0, parity=0, want_basis=false)
    ctx = O5Vector.ExactLContext(N)
    space = O5Vector.build_exact_l_space(N; L=L, M=0, q1=q1, q2=0, parity=parity, context=ctx)
    n = length(space)
    @printf("N=%d L=%d q1=%d parity=%d sector_dim=%d\n", N, L, q1, parity, n)
    flush(stdout)
    t0 = time(); E = O5Vector.flavour_raising_map(space); t_map = time() - t0
    @printf("raising_map size=%s nnz=%.3e  build=%.1fs\n", string(size(E)), float(nnz(E)), t_map)
    flush(stdout)
    t1 = time(); F = qr(E); t_qr = time() - t1
    r = rank(F)
    @printf("SPQR rank=%d nullity=%d fill_nnz_R=%.3e  qr=%.1fs\n",
            r, n - r, float(nnz(F.R)), t_qr)
    flush(stdout)
    if want_basis
        t2 = time(); X = nullspace_from_spqr(F, n); t_null = time() - t2
        Q = Matrix(qr(Matrix(X)).Q)
        defect = norm(Q' * Q - I)
        @printf("basis columns=%d  extract=%.1fs  ||E W||=%.3e  ||W'W-I||=%.3e\n",
                size(X, 2), t_null, norm(E * X), defect)
    end
    println("DONE")
end

main(parse(Int, ARGS[1]);
     L=length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 0,
     q1=length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 0,
     parity=length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 0,
     want_basis=length(ARGS) >= 5 && ARGS[5] == "basis")
