module IsingOracle

using FuzzifiED
using SparseArrays

export build_ising_sector, upstream_memory_estimate

"""
Build exactly the Hamiltonian used by FuzzifiED 1.3.0's
`examples/ising_spectrum_cuda.jl`. The optional `nm` is the *only* permitted
reduction knob for Phase 0B; solver/API semantics are kept upstream.
"""
function build_ising_sector(nm::Int; P::Int=1, Z::Int=1, R::Int=1)
    nm >= 2 || error("nm must be >= 2")
    σ1 = [1 0; 0 0]; σ2 = [0 0; 0 1]; σx = [0 1; 1 0]
    FuzzifiED.ElementType = Float64
    qnd = [GetNeQNDiag(2 * nm), GetLz2QNDiag(nm, 2)]
    qnf = [GetParityQNOffd(nm, 2, [2, 1], [-1, 1]),
           GetFlavPermQNOffd(nm, 2, [2, 1]), GetRotyQNOffd(nm, 2)]
    terms = SimplifyTerms(GetDenIntTerms(nm, 2, 2 .* [4.75, 1.], σ1, σ2) -
                          3.16 * GetPolTerms(nm, 2, σx))
    basis = Basis(Confs(2 * nm, [nm, 0], qnd), [P, Z, R], qnf)
    return OpMat(Operator(basis, terms))
end

"""Conservative preflight for upstream's full symmetric CSC GPU implementation."""
function upstream_memory_estimate(mat; nev::Int, ncv::Int)
    csc = SparseMatrixCSC(mat) # intentionally exercises the same expansion used by CUDA extension
    dim, directed_nnz = size(csc, 1), nnz(csc)
    csc_bytes = directed_nnz * (sizeof(eltype(csc.nzval)) + sizeof(eltype(csc.rowval))) +
                length(csc.colptr) * sizeof(eltype(csc.colptr))
    # Upstream KrylovKit retains a basis plus work vectors.  Reserve conservatively.
    vector_bytes = dim * sizeof(eltype(csc.nzval)) * (ncv + nev + 16)
    workspace_bytes = csc_bytes ÷ 2 + 64 * 1024^2
    total = ceil(Int, 1.15 * (csc_bytes + vector_bytes + workspace_bytes))
    return Dict("dimension" => dim, "stored_nnz" => mat.nel, "directed_nnz" => directed_nnz,
        "full_csc_bytes" => csc_bytes, "krylov_vector_bytes" => vector_bytes,
        "workspace_bytes" => workspace_bytes, "conservative_total_bytes" => total)
end

end # module
