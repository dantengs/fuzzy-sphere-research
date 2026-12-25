using Test
using LinearAlgebra

include(joinpath(@__DIR__, "so5_remaining_ope_cg.jl"))
using .SO5RemainingOPECG

@testset "SO(5) remaining-OPE Clebsch normalization" begin
    n = 5
    basis = stt_cartesian_basis(n)
    @test length(basis) == 14
    gram = [real(tr(left' * right)) for left in basis, right in basis]
    @test gram ≈ Matrix{Float64}(I, 14, 14) atol=1e-14

    projector = stt_projector(n)
    completeness = zeros(Float64, n, n, n, n)
    for matrix in basis, i in 1:n, j in 1:n, k in 1:n, l in 1:n
        completeness[i, j, k, l] += matrix[i, j] * matrix[k, l]
    end
    @test completeness ≈ projector atol=1e-14
    @test sum(projector[i, j, i, j] for i in 1:n, j in 1:n) ≈ 14 atol=1e-14

    q = [real(tr(basis[a] * basis[b] * basis[c])) for a in 1:14, b in 1:14, c in 1:14]
    contraction = [sum(q[a, b, c] * q[a, b, d] for a in 1:14, b in 1:14)
        for c in 1:14, d in 1:14]
    @test contraction ≈ (27 / 20) * Matrix{Float64}(I, 14, 14) atol=2e-14
    scale = ttt_isometric_scale(n)
    @test scale ≈ sqrt(20 / 27) atol=1e-15
    @test scale^2 * contraction ≈ Matrix{Float64}(I, 14, 14) atol=2e-14

    component = paper_weight_components()
    @test real(tr(component.tensor_f' * component.tensor_f)) ≈ 1 atol=1e-15
    @test real(tr(component.tensor_g' * component.tensor_g)) ≈ 1 atol=1e-15
    @test tr(component.tensor_f) ≈ 0 atol=1e-15
    @test tr(component.tensor_g) ≈ 0 atol=1e-15
    @test paper_vvt_component() ≈ inv(sqrt(2)) atol=1e-15
    @test paper_ttt_trace_component() ≈ 3 / (2sqrt(20)) atol=1e-15
end

@testset "Current orthogonalization is not singlet-primary isolation" begin
    delta_j = 2.0
    delta_s = 3.0
    delta_t = 1.5
    lambda_sjj = 0.4
    lambda_sss = 0.8
    lambda_stt = 0.7
    h_contamination = 1.3

    beta = (lambda_sjj + h_contamination * delta_j) / delta_j
    measured_s = lambda_sss + h_contamination * delta_s - beta * delta_s
    measured_t = lambda_stt + h_contamination * delta_t - beta * delta_t

    @test measured_s ≈ lambda_sss - (delta_s / delta_j) * lambda_sjj
    @test measured_t ≈ lambda_stt - (delta_t / delta_j) * lambda_sjj
    @test measured_s != lambda_sss
    @test measured_t != lambda_stt
    @test lambda_sjj != 0
end
