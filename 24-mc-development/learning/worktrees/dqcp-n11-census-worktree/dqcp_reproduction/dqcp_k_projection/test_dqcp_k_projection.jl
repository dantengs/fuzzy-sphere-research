using Test

include(joinpath(@__DIR__, "dqcp_k_projection.jl"))

@testset "SO(5) DQCP model boundary" begin
    spec = dqcp_model_spec(5, 1.0, -0.86429)
    @test assert_dqcp_model(spec)
    @test spec.model_id == "so5_dqcp_sp4_half_filled"
    @test spec.nf == 4
    @test spec.ne == 10
    @test spec.filling == 2.0
    @test spec.hamiltonian == "GetDenIntTerms + GetPairIntTerms"
    @test size(spec.omega) == (4, 4)
    @test count(value -> !iszero(value), spec.omega) == 2

    wrong = merge(spec, (nf=6, ne=5, filling=1.0))
    @test_throws ErrorException assert_dqcp_model(wrong)
end

@testset "CLI rejects unregistered DQCP tuning" begin
    @test_throws ErrorException parse_cli(["--nm=4"])
    explicit = parse_cli(["--nm=4", "--v0=-0.86429", "--states=8", "--target-states=8"])
    @test explicit.nm == 4
    @test explicit.v0 == -0.86429
    @test !explicit.include_gradient
    @test explicit.max_fit_condition == 1e5
end

@testset "quantum number decoding" begin
    @test spin_from_l2(0.0) == 0
    @test spin_from_l2(2.0) == 1
    @test spin_from_l2(6.0 + 1e-9) == 2
end
