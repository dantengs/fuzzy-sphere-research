# W07: direct factor-to-plan construction, public DensityTensor compatibility,
# and separation of read-only factors from executor arenas. The independent
# small-sector Fock oracle remains in dqcp_observables.jl.
using FuzzySphereCore, SO5DQCP, LinearAlgebra, Test

const DO = SO5DQCP

function _w07_assert_plan_has_no_executor_buffers(plan)
    @test plan isa DO.DensityTensorPlan
    @test !(:inputs in fieldnames(typeof(plan)))
    @test !(:outputs in fieldnames(typeof(plan)))
    @test !(:scratch in fieldnames(typeof(plan)))
    @test all(!(:scratch in fieldnames(typeof(factor)))
        for owner in plan.owners for factor in owner)
end

@testset "W07 direct DensityTensorPlan construction" begin
    source = DO.build_sector(2; two_L=0, q1=0, q2=0)

    # The legacy public API continues to return an executable DensityTensor;
    # the production-only path creates factor owners without the executor arena.
    weights = (1.0, 0.0, 0.0, 0.0)
    legacy = DO.density_reduced(source, source; two_rank=0,
        flavour_weights=weights)
    direct = DO._density_reduced_plan(source, source, 0, weights, 1.0, false)
    @test legacy isa DO.DensityTensor
    _w07_assert_plan_has_no_executor_buffers(direct)
    @test any(owner -> !isempty(owner), direct.owners)

    x = collect(1.0:source.dim)
    direct_executor = FuzzySphereCore.action_workspace(direct)
    @test direct_executor isa DO.DensityTensor
    @test :inputs in fieldnames(typeof(direct_executor))
    @test :outputs in fieldnames(typeof(direct_executor))
    @test all(:scratch in fieldnames(typeof(contraction))
        for owner in direct_executor.owners for contraction in owner)
    @test isapprox(direct_executor * x, legacy * x; atol=2e-12, rtol=2e-12)
    # The public conversion remains supported for callers that already own an
    # executable tensor, and it gives the same read-only descriptor semantics.
    converted = DO.DensityTensorPlan(legacy)
    _w07_assert_plan_has_no_executor_buffers(converted)
    @test isapprox(FuzzySphereCore.action_workspace(converted) * x, legacy * x;
        atol=2e-12, rtol=2e-12)

    group = first(source.groups)
    block = (out_group=1, in_group=1, coefficient=0.375,
        R13=Matrix{Float64}(I, group.dim13, group.dim13),
        R24=Matrix{Float64}(I, group.dim24, group.dim24))
    legacy_blocks = DO.tensor_from_blocks(source, source, [block]; two_rank=0)
    direct_blocks = DO._tensor_plan_from_blocks(source, source, [block]; two_rank=0)
    _w07_assert_plan_has_no_executor_buffers(direct_blocks)
    @test isapprox(FuzzySphereCore.action_workspace(direct_blocks) * x,
        legacy_blocks * x; atol=2e-12, rtol=2e-12)

    # ObservableSum still accepts old executable tensors, while production
    # bilinear and local-candidate builders now submit plans directly.
    legacy_sum = DO.ObservableSum((source.dim, source.dim),
        [(1.0 + 0.0im, legacy)])
    @test last(first(legacy_sum.terms)) isa DO.DensityTensorPlan

    charged_target = DO.observable_sector(source; two_L=0, q1=1, q2=1)
    charged = DO.vector_tensor(source, charged_target, :plus; two_rank=0,
        two_M_source=0, two_M_target=0)
    @test !isempty(charged.terms)
    @test all(B isa DO.DensityTensorPlan for (_, B) in charged.terms)
    foreach(_w07_assert_plan_has_no_executor_buffers,
        (B for (_, B) in charged.terms))
    oracle_module = getproperty(Main, :DQCPObservableTests)
    oracle = getproperty(oracle_module, :dqcp_oracle_bilinear)(source,
        charged_target, DO.GAMMA_PLUS, 0, 0, 0)
    basis = Matrix{Float64}(I, source.dim, source.dim)
    production = hcat((charged * view(basis, :, column)
        for column in axes(basis, 2))...)
    @test norm(production - oracle) < 2e-10

    rank2_target = DO.observable_sector(source; two_L=2, q1=0, q2=0)
    candidates = DO.generator_candidates(source, rank2_target;
        two_M_source=0, two_M_target=0)
    for observable in (candidates.density_squared, candidates.pair_squared)
        @test all(B isa DO.DensityTensorPlan for (_, B) in observable.terms)
        foreach(_w07_assert_plan_has_no_executor_buffers,
            (B for (_, B) in observable.terms))
    end

    casimir = DO.so5_casimir(source)
    for (forward, backward) in casimir.terms, observable in (forward, backward)
        @test all(B isa DO.DensityTensorPlan for (_, B) in observable.terms)
        foreach(_w07_assert_plan_has_no_executor_buffers,
            (B for (_, B) in observable.terms))
    end
end
