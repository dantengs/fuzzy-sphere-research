using LinearAlgebra, Test

module N8L2RunnerBindingTestRunner
include(joinpath(@__DIR__, "..", "experiments", "n8_legacy_regression.jl"))
end

const BIND = N8L2RunnerBindingTestRunner

struct L2RunnerTestIdentityIsometry <: AbstractMatrix{Float64}
    compact_dimension::Int
end
Base.size(U::L2RunnerTestIdentityIsometry) =
    (U.compact_dimension, U.compact_dimension)
Base.getindex(::L2RunnerTestIdentityIsometry, i::Int, j::Int) = Float64(i == j)

function compact_test_isometry(sector)
    for character in (-1, 1)
        U = BIND.SO5DQCP.compact_isometry(sector; C=character,
            X1=nothing, X2=nothing, X=nothing)
        U.compact_dimension > 0 && return U
    end
    error("test sector has no nonempty C-character subspace")
end

function valid_small_state(sector, isometry)
    V = zeros(Float64, isometry.compact_dimension, 1)
    V[1, 1] = 1.0
    states = (; E=[0.0], V, C2=[0.0], residuals=[0.0])
    h = zeros(Float64, sector.dim, sector.dim)
    c2 = zeros(ComplexF64, sector.dim, sector.dim)
    (states=states, h, c2)
end

@testset "production L2 operator-bound binding covers actual small exact-L sectors" begin
    for two_L in (0, 2)
        sector = BIND.SO5DQCP.build_sector(2; two_L, q1=0, q2=0)
        isometry = compact_test_isometry(sector)
        fixture = valid_small_state(sector, isometry)
        verification = BIND.action_verify_full(fixture.states, sector, isometry,
            fixture.h, fixture.c2, isometry.compact_dimension, Dict(0 => "trivial"))

        @test verification.numerical_status == "passed"
        @test verification.representation_status == "passed"
        @test verification.l2_operator_bound_status == "estimate_within_tolerance"
        @test isfinite(verification.l2_operator_bound_estimate)
        @test verification.l2_measured_scalar_status == "not_measured"
        @test verification.actual_state_space_binding_verified
        @test verification.l2_retained_state_count == 1
        @test verification.l2_retained_state_dimensions_verified
        @test verification.l2_retained_states_finite
        @test verification.l2_retained_state_norms_verified
        @test verification.l2_retained_state_gram_verified
        @test verification.l2_cache_used == false
        @test verification.l2_binding_identity["N"] == 2
        @test verification.l2_binding_identity["q1"] == 0
        @test verification.l2_binding_identity["q2"] == 0
        @test verification.l2_binding_identity["two_L"] == two_L
        @test verification.l2_binding_identity["channel_count"] == length(sector.channels)
        @test verification.l2_binding_identity["factorized_report_production_mapping_verified"] == false
        @test verification.l2_binding_identity["identity_hashes_are_provenance_only_not_mathematical_proof"]
        @test haskey(verification.l2_runner_source_sha256,
            "so5_symmetry_treecg_and_compact_isometry")
        @test haskey(verification.l2_factor_source_sha256, "leaf_product_global")
        @test BIND._legacy_branch_gates_pass(true, verification)
    end
end

@testset "L2 runner binding fails closed outside a real BlockLazySector" begin
    U = L2RunnerTestIdentityIsometry(2)
    states = (; E=[0.0], V=reshape([1.0, 0.0], 2, 1), C2=[0.0], residuals=[0.0])
    verification = BIND.action_verify_full(states, zeros(2), U,
        zeros(Float64, 2, 2), zeros(ComplexF64, 2, 2), 2,
        Dict(0 => "trivial"))

    # The historic synthetic action counterexample remains valid for H/C2,
    # but this object cannot receive a production exact-L L2 estimate.
    @test verification.numerical_status == "passed"
    @test verification.representation_status == "passed"
    @test verification.l2_operator_bound_status == "failed_closed_non_BlockLazySector"
    @test !verification.actual_state_space_binding_verified
    @test !BIND._legacy_branch_gates_pass(true, verification)
end

@testset "invalid retained states carry fail-closed L2 fields" begin
    sector = BIND.SO5DQCP.build_sector(2; two_L=0, q1=0, q2=0)
    isometry = compact_test_isometry(sector)
    fixture = valid_small_state(sector, isometry)

    nonunit = copy(fixture.states.V)
    nonunit[1, 1] = 2.0
    nonunit_states = merge(fixture.states, (; V=nonunit))
    norm_failure = BIND.action_verify_full(nonunit_states, sector, isometry,
        fixture.h, fixture.c2, isometry.compact_dimension, Dict(0 => "trivial"))
    @test norm_failure.l2_operator_bound_status ==
        "failed_closed_retained_state_norm_or_gram"
    @test !norm_failure.l2_retained_state_norms_verified
    @test !BIND._legacy_branch_gates_pass(true, norm_failure)

    nonfinite = copy(fixture.states.V)
    nonfinite[1, 1] = NaN
    nonfinite_states = merge(fixture.states, (; V=nonfinite))
    finite_failure = BIND.action_verify_full(nonfinite_states, sector, isometry,
        fixture.h, fixture.c2, isometry.compact_dimension, Dict(0 => "trivial"))
    @test finite_failure.l2_operator_bound_status ==
        "failed_closed_action_input_invalid"
    @test !finite_failure.l2_retained_states_finite
    @test !finite_failure.actual_state_space_binding_verified
    @test !BIND._legacy_branch_gates_pass(true, finite_failure)

    wrong_rows = zeros(Float64, isometry.compact_dimension + 1, 1)
    wrong_rows_states = merge(fixture.states, (; V=wrong_rows))
    dimension_failure = BIND.action_verify_full(wrong_rows_states, sector, isometry,
        fixture.h, fixture.c2, isometry.compact_dimension, Dict(0 => "trivial"))
    @test dimension_failure.l2_operator_bound_status ==
        "failed_closed_action_input_invalid"
    @test !dimension_failure.actual_state_space_binding_verified
    @test hasproperty(dimension_failure, :l2_factor_source_sha256)
    @test !BIND._legacy_branch_gates_pass(true, dimension_failure)
end

@testset "branch-level L2 gate requires the estimate and its runtime binding" begin
    good_physics = (; numerical_status="passed", representation_status="passed",
        l2_operator_bound_status="estimate_within_tolerance",
        actual_state_space_binding_verified=true,
        l2_retained_state_dimensions_verified=true, l2_retained_states_finite=true,
        l2_retained_state_norms_verified=true, l2_retained_state_gram_verified=true)
    @test BIND._legacy_branch_gates_pass(true, good_physics)
    @test !BIND._legacy_branch_gates_pass(false, good_physics)

    no_operator_bound = merge(good_physics,
        (; l2_operator_bound_status="failed_closed_non_BlockLazySector"))
    @test !BIND._legacy_branch_gates_pass(true, no_operator_bound)
    no_state_binding = merge(good_physics,
        (; actual_state_space_binding_verified=false))
    @test !BIND._legacy_branch_gates_pass(true, no_state_binding)
end
