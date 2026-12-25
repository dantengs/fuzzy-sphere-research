using Test
using FuzzySphereDQCPReproduction

include(FuzzySphereDQCPReproduction.SPECTRUM_SCRIPT)

@testset "quantum-number decoding" begin
    @test spin_from_l2(0.0) == 0
    @test spin_from_l2(2.0) == 1
    @test spin_from_l2(6.0 + 1e-8) == 2
    @test rep_from_c2(0.0) == "1"
    @test rep_from_c2(2.0) == "5"
    @test rep_from_c2(3.0) == "10"
    @test rep_from_c2(5.0) == "14"
    @test rep_from_c2(14.0) == "55"
end

@testset "precomputed N_orb=7 Table-II regression" begin
    comparison = joinpath(@__DIR__, "..", "results", "table2_comparison.csv")
    @test isfile(comparison)
    lines = readlines(comparison)
    @test length(lines) == 13  # header plus 12 selected levels
    errors = [parse(Float64, split(line, ',')[end]) for line in lines[2:end]]
    @test maximum(errors) < 5e-4
end
