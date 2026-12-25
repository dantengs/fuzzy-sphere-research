include(joinpath(@__DIR__, "..", "..", "..", "scripts", "O5Phase1Common.jl"))
using .O5Phase1Common
using LinearAlgebra
using Printf
using SparseArrays

output = joinpath(@__DIR__, "dense_spectrum.csv")
open(output, "w") do io
    println(io, "sector,state,energy,dimension,hamiltonian_nnz")
    for spec in COARSE_SECTORS
        model = build_o5_sector(4, spec; observables=false)
        A = SparseMatrixCSC(model.hmat)
        issymmetric(A) || error("$(spec.tag): assembled matrix is not exactly symmetric")
        values = eigvals(Symmetric(Matrix(A)))
        for state in 1:min(16, length(values))
            @printf(io, "%s,%d,%.17g,%d,%d\n", spec.tag, state, values[state], size(A, 1), nnz(A))
        end
    end
end
println(output)
