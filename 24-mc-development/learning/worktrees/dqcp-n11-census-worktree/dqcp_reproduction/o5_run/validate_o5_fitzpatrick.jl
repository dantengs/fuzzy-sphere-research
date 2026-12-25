#!/usr/bin/env julia

using Test

include(joinpath(@__DIR__, "o5_fitzpatrick_generator.jl"))

@testset "O(5) Fitzpatrick low-energy generator" begin
    row = compute_size(
        6; nstates=48, target_nstates=48, anchor_nstates=64,
        k2_threshold=0.8,
    )

    @test row.generator_fit_accepted
    @test row.constraint_count == 3
    @test row.constraint_rank == 3
    @test row.constraint_residual < 1e-10
    @test row.generator_conjugacy_error_improved < 1e-10

    # phi and T2 are holdout irreps: neither was used in the singlet anchors.
    @test row.fidelity_phi_improved > row.fidelity_phi_raw
    @test row.fidelity_t2_improved > row.fidelity_t2_raw
    @test row.amp_error_phi_improved < row.amp_error_phi_raw
    @test row.amp_error_t2_improved < row.amp_error_t2_raw

    # Lowest primaries have no lower l=1 target, so this is intentionally an
    # invariance regression test rather than an OPE-improvement claim.
    @test row.lambda_s_k ≈ row.lambda_s_raw atol=1e-10
    @test row.lambda_t2_k ≈ row.lambda_t2_raw atol=1e-10

    # The first nontrivial test is the four-state singlet window
    # {1, S, S', partial^2 S}: three small-K modes and one descendant.
    @test row.threshold_dim_singlet == 3
    @test isfinite(row.lambda_sprime_k_candidate)
    @test abs(row.lambda_sprime_k_candidate - row.lambda_sprime_raw_candidate) > 1e-4
    @test 0.5 < row.descendant_k2_cft_ratio < 1.5
    @test row.descendant_to_dsinglet_fidelity > 0.9
    @test row.closure_margin_singlet > 0
end
