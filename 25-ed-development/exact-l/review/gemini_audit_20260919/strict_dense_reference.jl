module StrictDenseReference
using LinearAlgebra
export strict_dense_reference

"""
    strict_dense_reference(H, C; target_casimir=0, nev=nothing, max_dimension=256,
                           casimir_atol=1e-9, h_atol=1e-9, hermitian_rtol=1e-12)

Small-system dense validation oracle, not a production algorithm for N=11.
Selects the full Casimir eigenspace within casimir_atol, checks that H preserves
that whole space, and diagonalizes H there. Never substitutes non-target states.
Uses full-vector absolute residuals for both physical operators; tolerances have
operator units. Complex Hermitian matrices are supported.
"""
function strict_dense_reference(H::AbstractMatrix, C::AbstractMatrix;
                                target_casimir::Real=0.0,
                                nev::Union{Nothing,Int}=nothing,
                                max_dimension::Int=256,
                                casimir_atol::Real=1e-9,
                                h_atol::Real=1e-9,
                                hermitian_rtol::Real=1e-12)
    n = size(H, 1)
    size(H) == (n,n) && size(C) == (n,n) || throw(DimensionMismatch("H and C must be equally sized square matrices"))
    0 < n <= max_dimension || throw(ArgumentError("dense oracle limited to dimension $max_dimension; received $n"))
    isfinite(target_casimir) || throw(ArgumentError("target_casimir must be finite"))
    all(x -> isfinite(x) && x > 0, (casimir_atol, h_atol, hermitian_rtol)) || throw(ArgumentError("tolerances must be finite and positive"))
    isnothing(nev) || 1 <= nev <= n || throw(ArgumentError("nev must lie in 1:dimension"))
    T = promote_type(Float64, eltype(H), eltype(C))
    A, B = Matrix{T}(H), Matrix{T}(C)
    all(isfinite,A) && all(isfinite,B) || throw(ArgumentError("operators contain nonfinite entries"))
    for (name,M) in (("H",A),("C",B))
        norm(M-M') <= hermitian_rtol * max(norm(M),1) || error("$name is not Hermitian within hermitian_rtol")
    end
    FC = eigen(Hermitian(B))
    selected = findall(x -> abs(x-target_casimir) <= casimir_atol, FC.values)
    d = length(selected)
    d > 0 || error("no target Casimir eigenstates; refusing to substitute other sectors")
    k = isnothing(nev) ? d : nev
    k <= d || error("requested $k target states but target sector has dimension $d")
    W = FC.vectors[:,selected]
    AW = A*W
    small = W'*AW
    leakage = opnorm(AW-W*small)
    leakage <= h_atol || error("H does not preserve the full target Casimir eigenspace: leakage=$leakage > h_atol=$h_atol")
    FH = eigen(Hermitian(small))
    E = FH.values[1:k]
    V = W*FH.vectors[:,1:k]
    AV, BV = A*V, B*V
    h_residuals = [norm(AV[:,j]-E[j]*V[:,j]) for j in 1:k]
    casimir_residuals = [norm(BV[:,j]-target_casimir*V[:,j]) for j in 1:k]
    maximum(h_residuals) <= h_atol || error("Hamiltonian residual exceeds h_atol")
    maximum(casimir_residuals) <= casimir_atol || error("full Casimir residual exceeds casimir_atol")
    orthogonality_defect = norm(V'*V-I)
    orthogonality_defect <= 100eps(Float64)*max(n,k) || error("returned eigenvectors are not orthonormal")
    (; values=E, vectors=V, h_residuals, casimir_residuals,
       target_dimension=d, complete_target_sector=(k==d), leakage,
       orthogonality_defect, method=:small_dense_reference)
end
end
