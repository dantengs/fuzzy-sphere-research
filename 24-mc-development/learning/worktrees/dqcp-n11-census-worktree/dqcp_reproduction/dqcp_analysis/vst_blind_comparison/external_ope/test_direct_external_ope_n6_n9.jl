#!/usr/bin/env julia

using Test
using LinearAlgebra

ENV["DIRECT_EXTERNAL_OPE_SOURCE_ONLY"] = "true"
include(joinpath(@__DIR__, "direct_external_ope_n6_n9.jl"))
using .DirectExternalOPEN6N9

@testset "direct external OPE pure protocol core" begin
    @test k2_we_weight(0, 1) == 3
    @test k2_we_weight(1, 0) == 1
    @test k2_we_weight(1, 2) == 5 / 2
    @test_throws ArgumentError k2_we_weight(2, 2)

    # K2 mode labels are not state identities.  After accepting the subspace,
    # the stress is the lowest projected-H ordinal even if the K2 eigenvectors
    # arrive in the opposite order.
    q = ComplexF64[0 1; 1 0]
    coefficients, projected_energies = h_diagonalize_accepted_subspace(q, [5.0, 1.0])
    @test projected_energies == [1.0, 5.0]
    @test abs2(coefficients[2, 1]) == 1.0

    response = CandidateResponse(
        ["density_squared", "symplectic_pair_squared"],
        ComplexF64[1, 2], ComplexF64[3, 5], [2.0, 4.0], ComplexF64(7),
    )
    result = isolate_primary_singlet(response)
    @test dot(real.(response.stress), result.beta) ≈ 0 atol=1e-12
    @test dot(real.(response.singlet), result.beta) ≈ 1 atol=1e-12
    @test result.rescaling_replay_error <= 1e-12

    # Canonical VVS fixes the S phase.  Isolation must flip the operator when
    # the real microscopic S response is negative; it may not rephase S.
    negative_s = CandidateResponse(
        response.names, response.stress, -response.singlet,
        response.action_norms, response.hamiltonian_stress,
    )
    negative_result = isolate_primary_singlet(negative_s)
    @test dot(real.(negative_s.singlet), negative_result.beta) ≈ 1 atol=1e-12
    @test negative_result.beta ≈ -result.beta atol=1e-12

    rescaled = CandidateResponse(
        response.names,
        response.stress .* ComplexF64[2, -3],
        response.singlet .* ComplexF64[2, -3],
        response.action_norms .* abs.([2, -3]),
        response.hamiltonian_stress,
    )
    result_rescaled = isolate_primary_singlet(rescaled)
    @test result_rescaled.beta .* [2, -3] ≈ result.beta atol=1e-12

    @test_throws Exception isolate_primary_singlet(CandidateResponse(
        response.names, ComplexF64[1, im], response.singlet,
        response.action_norms, response.hamiltonian_stress,
    ))
    @test_throws Exception isolate_primary_singlet(CandidateResponse(
        reverse(response.names), response.stress, response.singlet,
        response.action_norms, response.hamiltonian_stress,
    ))

    ttt = ttt_conventions(ComplexF64(6), 2.0, 3.0)
    @test ttt.trace == 1.0
    @test ttt.isometric ≈ sqrt(27 / 20)
    @test ttt.isometric_squared ≈ 27 / 20

    forbidden = DirectExternalOPEN6N9.structural_forbidden(
        "lambda_VVV", "P(V)^3=-1", "exact parity",
    )
    @test forbidden.accepted
    @test forbidden.value_real == 0.0
    @test occursin("parity", forbidden.detail)
end

@test DirectExternalOPEN6N9.self_test()

