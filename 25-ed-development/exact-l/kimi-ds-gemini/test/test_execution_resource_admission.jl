using Test
using LinearAlgebra
using Base.Threads
using FuzzySphereCore

function execution_admission_test_plan(njobs; memory_budget_bytes=16 * 1024^2,
                                       complete=true, prefetch_enabled=false,
                                       task_memory_sources=fill("proven_upper_bound", njobs))
    blas = BLAS.get_num_threads()
    julia_threads = max(1, Threads.nthreads())
    ExecutionResourcePlan(
        complete=complete,
        worker_cap=2,
        cpu_budget=julia_threads * blas,
        julia_threads=julia_threads,
        blas_threads=blas,
        memory_budget_bytes=memory_budget_bytes,
        baseline_memory_bytes=1024^2,
        safety_margin_bytes=1024^2,
        task_working_bytes=fill(4096, njobs),
        task_retained_bytes=fill(64, njobs),
        task_memory_sources=task_memory_sources,
        prefetch_enabled=prefetch_enabled)
end

@testset "Execution resource admission contract" begin
    plan = execution_admission_test_plan(4)
    admitted = admit_execution_task(plan, Int[], 1)
    @test admitted.admitted
    @test admitted.projected_memory_bytes == 2 * 1024^2 + 4096 + 64

    @test !admit_execution_task(plan, Int[], 1; purpose=:prefetch).admitted
    @test !admit_execution_task(execution_admission_test_plan(4; complete=false), Int[], 1).admitted
    @test !admit_execution_task(execution_admission_test_plan(4; memory_budget_bytes=2 * 1024^2), Int[], 1).admitted
    @test !admit_execution_task(execution_admission_test_plan(4;
        task_memory_sources=fill("estimated", 4)), Int[], 1).admitted
    @test !admit_execution_task(plan, Int[], 5).admitted

    if Threads.nthreads() >= 2
        @test admit_execution_task(plan, [1], 2).admitted
    else
        @test !admit_execution_task(plan, [1], 2).admitted
    end

    ordered = bounded_map(x -> x^2, 1:4; workers=2, resource_plan=plan)
    @test ordered == [1, 4, 9, 16]
    @test_throws ArgumentError bounded_map(identity, enumerate(1:4);
        workers=2, resource_plan=plan)

    # Without explicit high-water claims, the default call is serial. An
    # explicit concurrency request instead fails fast instead of being ignored.
    @test_throws ArgumentError bounded_map(x -> x^2, 1:4; workers=2)
    active = Ref(0)
    max_active = Ref(0)
    guard = ReentrantLock()
    serial = bounded_map(1:4) do value
        lock(guard) do
            active[] += 1
            max_active[] = max(max_active[], active[])
        end
        yield()
        lock(guard) do
            active[] -= 1
        end
        value
    end
    @test serial == [1, 2, 3, 4]
    @test max_active[] == 1

    failed = bounded_map(1:3; onerror=:return) do value
        value == 2 && error("expected test failure")
        value
    end
    @test failed[1] == 1
    @test failed[2] isa Exception
    @test failed[3] == 3

    governance = FuzzySphereCore.MemoryGovernance
    shared_key = Ref{Nothing}(nothing)
    governance.with_workspace(_ -> nothing, shared_key, () -> Ref(1))
    shared_arena = governance._active_workspace_arena()
    scoped_arena = Ref{Any}(nothing)
    @test_throws InterruptException bounded_map(1:1) do _
        scoped_arena[] = governance._active_workspace_arena()
        governance.with_workspace(_ -> nothing, Ref{Nothing}(nothing), () -> Ref(2))
        throw(InterruptException())
    end
    @test isempty(scoped_arena[].entries)
    @test haskey(shared_arena.entries, shared_key)
    delete!(shared_arena.entries, shared_key)
    filter!(key -> key !== shared_key, shared_arena.order)
end

@testset "Slurm production memory admission contract" begin
    mib = 1024^2
    gib = 1024^3
    slurm_env = Dict("SLURM_JOB_ID" => "481516",
                     "SLURM_MEM_PER_NODE" => "8192")
    components = ["sector_and_action_arrays" => 2gib,
                  "solver_max_states_and_block_width" => 2gib]
    admitted = admit_slurm_memory("contract", components; env=slurm_env,
        model_complete=true, baseline_rss_bytes=2gib, safety_margin_bytes=gib)
    @test admitted.admitted
    @test admitted.status == :admitted
    @test admitted.array_bytes == 4gib
    @test admitted.estimate_bytes == 7gib
    @test admitted.requested_bytes == 8192mib
    @test admitted.granted_bytes == 8192mib
    @test occursin("not exact RSS", admitted.claim_scope)

    # The common scheduler value cannot distinguish a submitted request from
    # a separately observed grant. A stricter caller request is still honored.
    stricter = admit_slurm_memory("contract", components; env=slurm_env,
        model_complete=true, baseline_rss_bytes=2gib, request_bytes=7gib,
        safety_margin_bytes=gib)
    @test stricter.admitted
    @test stricter.requested_bytes == 7gib
    @test stricter.granted_bytes == 8192mib
    @test stricter.budget_bytes == 7gib

    @test !admit_slurm_memory("contract", components;
        env=Dict("SLURM_MEM_PER_NODE" => "8192"), model_complete=true,
        baseline_rss_bytes=gib, safety_margin_bytes=gib).admitted
    @test !admit_slurm_memory("contract", components;
        env=Dict("SLURM_JOB_ID" => "7"), model_complete=true,
        baseline_rss_bytes=gib, safety_margin_bytes=gib).admitted
    @test !admit_slurm_memory("contract", components; env=slurm_env,
        model_complete=false, baseline_rss_bytes=gib, safety_margin_bytes=gib).admitted
    @test !admit_slurm_memory("contract", Pair{String,Int}[]; env=slurm_env,
        model_complete=true, baseline_rss_bytes=gib, safety_margin_bytes=gib).admitted
    @test !admit_slurm_memory("contract", ["arrays" => 6gib]; env=slurm_env,
        model_complete=true, baseline_rss_bytes=2gib, safety_margin_bytes=gib).admitted
    @test !admit_slurm_memory("contract", components;
        env=Dict("SLURM_JOB_ID" => "7", "SLURM_MEM_PER_NODE" => "8G"),
        model_complete=true, baseline_rss_bytes=gib, safety_margin_bytes=gib).admitted
    @test !admit_slurm_memory("contract", ["oversized" => big(typemax(Int)) + 1];
        env=slurm_env, model_complete=true, baseline_rss_bytes=gib,
        safety_margin_bytes=gib).admitted
end
