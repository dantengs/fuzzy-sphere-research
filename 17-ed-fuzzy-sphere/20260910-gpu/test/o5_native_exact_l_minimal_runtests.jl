using Test
using FuzzifiED
using LinearAlgebra
using SparseArrays

include(joinpath(@__DIR__, "..", "scripts", "O5NativeExactLMinimal.jl"))
using .O5NativeExactLMinimal

@testset "native exact-L O(5) minimal field component" begin
    for N in (4, 6)
        report = native_exact_l_field_report(; N=N, sector="00p", ell=0)
        @test report["native_exact_l_basis"] === true
        @test report["dimension_match"] === true
        @test report["native_exact_l_dimension"] == report["independent_oracle_dimension"]
        @test sum(row["multiplicity"] for row in report["field_spectrum"]) ==
              report["native_exact_l_dimension"]
        @test report["native_fp64_vector_bytes"] < report["full_fp64_vector_bytes"]
        @test report["full_hamiltonian_implemented"] === false
    end

    # Independent physical oracle: construct the old M=0/Ry=+ block at N=4,
    # diagonalize L2, and compare the projected n6 spectrum level by level.
    let N = 4, coefficient = -0.0985
        common = O5NativeExactLMinimal.O5Phase1Common
        spec = only(filter(value -> value.tag == "00p", common.COARSE_SECTORS))
        model = common.build_o5_sector(N, spec; observables=false)
        l2 = Matrix{Float64}(SparseMatrixCSC(OpMat(
            Operator(model.basis, model.l2terms); disp_std=false)))
        matrix = zeros(Float64, 6, 6)
        matrix[6, 6] = 1.0
        field = Matrix{Float64}(SparseMatrixCSC(OpMat(Operator(model.basis,
            SimplifyTerms(coefficient * GetPolTerms(N, 6, matrix))); disp_std=false)))
        decomposition = eigen(Symmetric((l2 + l2') / 2))
        indices = findall(value -> abs(value) < 1e-9, decomposition.values)
        projector = decomposition.vectors[:, indices]
        projected_levels = eigvals(Symmetric(projector' * field * projector))
        report = native_exact_l_field_report(; N=N, sector="00p", ell=0,
            field_coefficient=coefficient)
        native_levels = sort!(reduce(vcat,
            fill(Float64(row["energy"]), Int(row["multiplicity"]))
            for row in report["field_spectrum"]))
        @test length(projected_levels) == length(native_levels)
        @test maximum(abs.(projected_levels .- native_levels)) < 1e-12
    end
end
