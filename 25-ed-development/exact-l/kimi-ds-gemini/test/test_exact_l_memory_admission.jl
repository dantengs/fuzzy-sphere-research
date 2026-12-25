using Test
using SO5DQCP
using FuzzySphereCore

@testset "Exact-L context memory model covers the shape-level lifetime" begin
    model = exact_l_context_memory_model(8, 0, 0, 0; max_states=160, threads=8)
    @test model.complete
    @test model.dimension > 0
    @test model.tower isa SO5DQCP.Tower
    @test model.tower.N == 8
    @test model.casimir_companion_count > 0
    @test model.casimir_plan_term_count > 0
    @test model.peak_bytes > 0
    verified_states = min(model.max_states, model.dimension, model.compact_dimension_upper)
    @test model.verification_components.state_matrices ==
        8 * verified_states *
        (model.dimension + 2 * model.compact_dimension_upper)
    @test model.verification_components.action_vectors == 5 * model.dimension * sizeof(Float64)
    @test model.verification_components.reduction_workspace >=
        4 * verified_states^2 * sizeof(Float64)
    expected_labelling_state = 15 * model.dimension * verified_states * sizeof(Float64)
    expected_labelling_reduction =
        8 * verified_states^2 * sizeof(ComplexF64) + 4096 * verified_states
    @test model.solve_workspace_components.state_labelling_workspace ==
        expected_labelling_state + expected_labelling_reduction
    @test model.solve_workspace_components.shared_high_water ==
        max(model.solve_workspace_components.solver_workspace,
            model.solve_workspace_components.state_labelling_workspace)
    @test model.peak_phase in (:builder, :context, :isometry, :solver, :verification)
    @test maximum((model.phase_components.builder, model.phase_components.context,
                   model.phase_components.isometry, model.phase_components.solver,
                   model.phase_components.verification)) == model.peak_bytes
    @test sum(last.(model.components); init=0) == model.peak_bytes
    @test isempty(model.missing_components)
    @test any(occursin("pair_create", first(component)) for component in model.components)

    gib = 1024^3
    env = Dict("SLURM_JOB_ID" => "exact-l-contract",
               "SLURM_MEM_PER_NODE" => "8192")
    decision = admit_slurm_memory("exact_l_contract", model.components;
        env, model_complete=model.complete, baseline_rss_bytes=7gib,
        safety_margin_bytes=2gib)
    @test !decision.admitted
    @test decision.model_complete
    @test decision.requested_bytes == 8192 * 1024^2
    @test decision.granted_bytes == 8192 * 1024^2
    @test decision.baseline_rss_bytes == 7gib
    @test decision.array_bytes == model.peak_bytes
    @test decision.safety_margin_bytes == 2gib
    @test decision.estimate_bytes >= 9gib + model.peak_bytes
    @test occursin("explicit simultaneous-array estimate", decision.claim_scope)

    empty_model = exact_l_context_memory_model(6, 0, 100, 0; max_states=160, threads=8)
    @test empty_model.complete
    @test empty_model.dimension == 0
    @test empty_model.compact_dimension_upper == 0
    @test empty_model.empty
    @test only(empty_model.components) == ("empty_exact_l_sector" => 0)
    @test empty_model.verification_components ==
        (state_matrices=0, action_vectors=0, reduction_workspace=0)
    @test empty_model.solve_workspace_components ==
        (solver_workspace=0, state_labelling_workspace=0, shared_high_water=0)

    @test_throws ArgumentError exact_l_context_memory_model(1, 0, 0, 0)
    @test_throws ArgumentError exact_l_context_memory_model(8, 1, 0, 0)
end
