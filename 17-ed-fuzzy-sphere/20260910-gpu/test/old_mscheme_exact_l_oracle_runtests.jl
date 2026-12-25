using LinearAlgebra
using Test

include(joinpath(@__DIR__, "..", "scripts", "OldMSchemeExactLOracle.jl"))
using .OldMSchemeExactLOracle

@testset "old m-scheme term-resolved exact-L oracle" begin
    # The coordinate construction must not inherit a degenerate-eigenvector
    # rotation from an L² diagonalization.
    U = Matrix{Float64}(I, 4, 2)
    rotation = [0.0 -1.0; 1.0 0.0]
    P1, P2 = U * U', (U * rotation) * (U * rotation)'
    Q1 = OldMSchemeExactLOracle._canonical_subspace_basis(P1, 2)
    Q2 = OldMSchemeExactLOracle._canonical_subspace_basis(P2, 2)
    @test Q1 == Q2

    oracle = old_mscheme_exact_l_oracle()
    report = oracle.report
    @test report["N"] == 4
    @test report["sector"] == "00p"
    @test report["full_mscheme_dimension"] == 78
    @test report["target_exact_l_dimension"] == 20
    @test report["term_reconstruction_defect"] <= 1e-12
    @test report["l2_projector_idempotence_defect"] <= 1e-12
    for name in ("density", "gradient", "field", "full")
        term = report["terms"][name]
        @test term["dimension"] == 20
        @test length(term["spectrum"]) == 20
        @test occursin(r"^[0-9a-f]{64}$", term["spectrum_sha256"])
        @test term["hermiticity_defect"] <= 1e-12
        @test term["exact_l_invariance_defect"] <= 1e-12
        @test term["projector_commutator_defect"] <= 1e-12
    end
    guards = verify_oracle_mutation_guards!(oracle)
    @test all(values(guards))

    output = mktempdir()
    try
        paths = write_old_mscheme_oracle(oracle, output)
        @test isfile(paths["summary"])
        @test all(isfile(paths[name]) for name in ("density", "gradient", "field", "full"))
    finally
        rm(output; recursive=true, force=true)
    end
end
