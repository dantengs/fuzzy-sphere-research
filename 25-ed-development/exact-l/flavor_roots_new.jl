# SO(5) flavour root operators, derived numerically to be convention-proof.
#
# The 10 Hermitian generators G_ab = -i U^dag (E_ab - E_ba) U (same U as
# model_terms) span so(5). The Cartan Q1 = diag(1,-1,0,0,0,0) and
# Q2 = diag(0,0,1,-1,0,0) equal -i U^dag(E12-E21)U and -i U^dag(E34-E43)U,
# hence lie in the algebra. Simultaneous diagonalisation of ad_Q1, ad_Q2 on
# span(G) yields the 8 root matrices; the four with roots
# (1,0), (0,1), (1,1), (1,-1) are the positive (raising) ones. A root matrix
# R satisfies [Qi, R] = alpha_i R, so the one-body Fock operator c^dag R c
# maps the (q1,q2) weight sector exactly into (q1+alpha1, q2+alpha2).

function _flavour_generator_basis()
    U = Matrix{ComplexF64}(I, 6, 6)
    for i in (1, 3)
        U[i:i+1, i:i+1] = [1 1; im -im] / sqrt(2)
    end
    [-im * U' * (matrix_unit(a, b) - matrix_unit(b, a)) * U for a in 1:5 for b in a+1:5]
end

function _flavour_root_matrices()
    G = _flavour_generator_basis()
    Q = (diagm(0 => ComplexF64[1,-1,0,0,0,0]), diagm(0 => ComplexF64[0,0,1,-1,0,0]))
    B = reduce(hcat, vec.(G))                       # 36 x 10 generator coordinates
    A = [B \ reduce(hcat, vec.([Qi * Gk - Gk * Qi for Gk in G])) for Qi in Q]
    # Joint diagonalisation: random real combination separates all eigenvalue pairs.
    mix = A[1] + 0.6180339887498949 * A[2]
    F = eigen(mix)
    roots = Dict{NTuple{2,Int},Matrix{ComplexF64}}()
    for k in 1:length(F.values)
        c = F.vectors[:, k]
        M = reshape(B * c, 6, 6)
        a1 = (Q[1] * M - M * Q[1])
        a2 = (Q[2] * M - M * Q[2])
        nM = norm(M)
        nM < 1e-12 && continue
        r1 = tr(M' * a1) / tr(M' * M)
        r2 = tr(M' * a2) / tr(M' * M)
        w = (round(Int, real(r1)), round(Int, real(r2)))
        (abs(r1 - w[1]) < 1e-8 && abs(r2 - w[2]) < 1e-8) ||
            error("non-quantised root ($r1, $r2)")
        w == (0, 0) && continue                  # Cartan elements
        haskey(roots, w) && error("duplicate root $w")
        roots[w] = M / nM
    end
    length(roots) == 8 || error("expected 8 root matrices, got $(length(roots))")
    roots
end

const _FLAVOUR_ROOTS = _flavour_root_matrices()
const _FLAVOUR_POSITIVE_ROOTS = ((1, 0), (0, 1), (1, 1), (1, -1))

"""Root matrix R for one-body Fock terms c^dag R c with root `alpha`."""
flavour_root_matrix(alpha::NTuple{2,Int}) = _FLAVOUR_ROOTS[alpha]

"""One-body flavour-raising terms: orbital l=0 component of c^dag R_alpha c."""
function flavour_raising_terms(N::Integer, alpha::NTuple{2,Int})
    obs = GetDensityObs(N, 6, _FLAVOUR_ROOTS[alpha]; norm_r2=Float64(N), mom_incr=true)
    SimplifyTerms(GetComponent(obs, 0, 0))
end
