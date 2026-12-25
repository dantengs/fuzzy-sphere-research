using Test

include(joinpath(@__DIR__, "dqcp_k_queue_projection.jl"))

@testset "Wigner-Eckart K2 reconstruction" begin
    @test we_norm_weight(0, 1) == 3
    @test we_norm_weight(1, 0) == 1
    @test we_norm_weight(1, 2) == 5 / 2
    @test we_norm_weight(2, 1) == 3 / 2
    @test we_norm_weight(2, 3) == 7 / 3
    @test_throws ErrorException we_norm_weight(2, 2)
end

@testset "queue CLI gate" begin
    @test_throws ErrorException queue_cli(["--nm=6"])
end
