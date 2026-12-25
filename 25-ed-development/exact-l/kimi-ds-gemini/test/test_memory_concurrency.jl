using Test
using LinearAlgebra
using Base.Threads

using FuzzySphereCore
using SO5DQCP

@testset "Memory Architecture and Concurrency Governance" begin

    # ==============================================================================
    # 1. RSS、OS peak 与 Julia heap 的口径保持独立
    # ==============================================================================
    @testset "Structured memory measurements keep RSS and Julia heap distinct" begin
        measurements=memory_measurements()
        @test propertynames(measurements)==(:current_rss,:peak_rss,:julia_heap)
        @test measurements.current_rss.kind==:current_rss
        @test measurements.peak_rss.kind==:peak_rss
        @test measurements.julia_heap.kind==:julia_live_heap
        for measurement in values(measurements)
            @test propertynames(measurement)==(:value,:unit,:source,:kind,:available)
            @test measurement.unit=="bytes"
            @test !isempty(measurement.source)
            @test measurement.available == (measurement.value !== missing)
            if measurement.available
                @test measurement.value isa Int64
                @test measurement.value >= 0
            else
                @test measurement.value === missing
            end
        end

        heap=memory_measurement(:julia_heap)
        @test heap.kind==:julia_live_heap
        @test heap.source==measurements.julia_heap.source
        unknown=memory_measurement(:not_a_memory_metric)
        @test !unknown.available
        @test unknown.value===missing

        if Sys.islinux()
            @test occursin("VmRSS",measurements.current_rss.source)
            @test occursin("VmHWM",measurements.peak_rss.source)
        elseif Sys.iswindows()
            @test occursin("WorkingSetSize",measurements.current_rss.source)
            @test occursin("PeakWorkingSetSize",measurements.peak_rss.source)
        else
            @test !measurements.current_rss.available
            @test !measurements.peak_rss.available
        end

        # Legacy API remains Float64 GiB, but never substitutes Julia heap.
        rss = get_proc_rss_gib()
        @test rss isa Float64
        if measurements.current_rss.available
            @test isfinite(rss)
            @test rss ≈ Float64(measurements.current_rss.value)/(1024.0^3) rtol=0.02
            @test 0.0 <= rss < 1024.0
        else
            @test isnan(rss)
        end

        # 预热一次
        _ = get_proc_rss_gib()

        # 测试 100 次调用的耗时，验证单次耗时远远小于 50ms 要求 (通常原生 C API < 0.1ms)
        n_calls = 100
        timings = Float64[]
        for _ in 1:n_calls
            t0 = time_ns()
            get_proc_rss_gib()
            t1 = time_ns()
            push!(timings, (t1 - t0) / 1e6) # ms
        end

        max_time_ms = maximum(timings)
        avg_time_ms = sum(timings) / n_calls

        println("  -> [get_proc_rss_gib] 100 次查询: 平均 $(round(avg_time_ms, digits=4)) ms, 最大 $(round(max_time_ms, digits=4)) ms")
        @test max_time_ms < 50.0
        @test avg_time_ms < 5.0
    end

    # ==============================================================================
    # 2. sync_purge_memory! 彻底清除 sleep 反模式与双重 GC
    # ==============================================================================
    @testset "sync_purge_memory!: Zero sleep and single GC purge" begin
        # 调用时传入旧代码残留的 wait_seconds=5.0 参数，验证其不再真正 sleep 5 秒
        t_start = time()
        rss_purged = sync_purge_memory!("Test Purge Fast"; wait_seconds=5.0, verbose=false)
        t_elapsed = time() - t_start

        println("  -> [sync_purge_memory!] 传入 wait_seconds=5.0 实测耗时: $(round(t_elapsed, digits=4)) s")
        # 即使包含一次 Full GC，也应在 0.5s 内返回，彻底杜绝 5.0s sleep 阻塞
        @test t_elapsed < 0.5
        @test rss_purged isa Float64
        current=memory_measurement(:current_rss)
        @test (current.available ? isfinite(rss_purged) : isnan(rss_purged))

        # 验证默认参数调用同样瞬时返回
        t_default = @elapsed sync_purge_memory!("Test Default"; verbose=false)
        @test t_default < 0.5
    end

    # ==============================================================================
    # 2b. 跨 chunk transition block canonical ownership
    # ==============================================================================
    @testset "Canonical transition blocks deduplicate complete physical keys" begin
        key_a=((2,0,0,0,2,1),(0,0,0,2),(0,0,0,2),:pair_scalar,0,:a)
        key_b=((2,0,0,0,2,3),(0,0,0,2),(0,0,0,2),:pair_scalar,0,:a)
        chunk_keys=Vector{SO5DQCP.TransitionBlockKey}[[key_a],[key_a,key_b]]
        keys,remaps=SO5DQCP._merge_chunk_transition_keys(chunk_keys)
        @test keys==[key_a,key_b]
        @test remaps==[[1],[1,2]]
        chunk_specs=Vector{SO5DQCP.BlockTaskSpec}[
            [SO5DQCP.BlockTaskSpec(1,1,1.0,1,-3)],
            [SO5DQCP.BlockTaskSpec(2,1,1.0,1,-3)]]
        merged_specs=SO5DQCP._merge_chunk_task_specs(chunk_specs,remaps)
        @test [spec.R13 for spec in merged_specs]==[1,1]
        @test [spec.R24 for spec in merged_specs]==[-3,-3]
        build_keys=vcat(chunk_keys...)
        build_count=Ref(0)
        build_lock=ReentrantLock()
        table=SO5DQCP._canonical_transition_block_table(build_keys) do key
            lock(build_lock) do
                build_count[]+=1
            end
            fill(Float64(key[1][6]),2,2)
        end
        @test build_count[]==2
        @test length(table)==2
        @test table[key_a] !== table[key_b]
        @test table[key_a] == fill(1.0,2,2)
        @test table[key_b] == fill(3.0,2,2)
    end

    # ==============================================================================
    # 3. ObservableSum 算符 Plan 与 Workspace 分离及并发 mul! 安全
    # ==============================================================================
    @testset "ObservableSum: Plan/Workspace separation and thread-safe mul!" begin
        s = SO5DQCP.build_sector(2)
        O = SO5DQCP.flavour_charge(s, s, SO5DQCP.SO5_GAMMAS[2])

        # 验证只读定义（Plan）状态：未绑定私有执行工作区
        @test O.ws === nothing
        @test O.terms isa Tuple
        @test O.terms[1][2] isa SO5DQCP.DensityTensorPlan
        @test !hasproperty(O.terms[1][2], :inputs)

        # 验证 action_workspace 返回任务私有工作区 (Workspace Arena)
        ws_O1 = SO5DQCP.action_workspace(O)
        ws_O2 = SO5DQCP.action_workspace(O)
        @test ws_O1.ws !== nothing
        @test ws_O2.ws !== nothing
        @test ws_O1.terms[1][2] isa SO5DQCP.DensityTensor
        @test ws_O1.ws.task === current_task()
        # 两次调用 action_workspace 得到的工作区内部缓冲区相互独立
        @test ws_O1.ws !== ws_O2.ws
        @test ws_O1.ws.bx !== ws_O2.ws.bx
        @test ws_O1.ws.by !== ws_O2.ws.by
        @test ws_O1.terms[1][2].inputs !== ws_O2.terms[1][2].inputs

        # 准备测试向量 (实数与复数输入)
        K = 32
        rng_inputs_real = [randn(Float64, s.dim) for _ in 1:K]
        rng_inputs_cplx = [randn(ComplexF64, s.dim) for _ in 1:K]

        # 计算标准单线程顺序执行基准结果
        y_expected_real = [zeros(ComplexF64, s.dim) for _ in 1:K]
        y_expected_cplx = [zeros(ComplexF64, s.dim) for _ in 1:K]
        for i in 1:K
            mul!(y_expected_real[i], ws_O1, rng_inputs_real[i])
            mul!(y_expected_cplx[i], ws_O1, rng_inputs_cplx[i])
        end

        # --- 测试场景 A: 多任务并发调用【同一算符实例 O】的 mul! (测试内部任务隔离防踩踏) ---
        y_actual_real = [zeros(ComplexF64, s.dim) for _ in 1:K]
        y_actual_cplx = [zeros(ComplexF64, s.dim) for _ in 1:K]

        @sync begin
            for i in 1:K
                Threads.@spawn begin
                    mul!(y_actual_real[i], O, rng_inputs_real[i])
                end
                Threads.@spawn begin
                    mul!(y_actual_cplx[i], O, rng_inputs_cplx[i])
                end
            end
        end

        for i in 1:K
            @test norm(y_actual_real[i] - y_expected_real[i]) < 1e-12
            @test norm(y_actual_cplx[i] - y_expected_cplx[i]) < 1e-12
        end

        # --- 测试场景 B: 高频并发压力测试 (50 轮并发，彻底排除偶发性数据竞争) ---
        max_err = 0.0
        for round in 1:50
            results = [zeros(ComplexF64, s.dim) for _ in 1:16]
            @sync for i in 1:16
                Threads.@spawn begin
                    mul!(results[i], O, rng_inputs_real[i])
                end
            end
            for i in 1:16
                err = norm(results[i] - y_expected_real[i])
                max_err = max(max_err, err)
            end
        end
        println("  -> [ObservableSum] 50 轮并发压测最大残差: $(max_err)")
        @test max_err < 1e-12

        # --- 测试场景 C: 显式 action_workspace 并发执行安全 ---
        ws_results = [zeros(ComplexF64, s.dim) for _ in 1:K]
        @sync for i in 1:K
            Threads.@spawn begin
                task_ws = SO5DQCP.action_workspace(O)
                mul!(ws_results[i], task_ws, rng_inputs_real[i])
            end
        end
        for i in 1:K
            @test norm(ws_results[i] - y_expected_real[i]) < 1e-12
        end

        # Scoped arenas release every plan/workspace reference on normal return.
        arena_ref = Ref{Any}(nothing)
        FuzzySphereCore.MemoryGovernance.with_workspace_arena() do arena
            arena_ref[] = arena
            mul!(zeros(ComplexF64, s.dim), O, rng_inputs_real[1])
            @test length(arena.entries) == 1
            outer_executor = arena.entries[O]

            # A nested call using the same plan receives an independent executor.
            FuzzySphereCore.MemoryGovernance.with_workspace_arena() do nested
                mul!(zeros(ComplexF64, s.dim), O, rng_inputs_real[2])
                @test length(nested.entries) == 1
                @test nested.entries[O] !== outer_executor
            end
            @test length(arena.entries) == 1
        end
        @test isempty(arena_ref[].entries)

        # The legacy implicit path remains reusable, but has a fixed per-task cap.
        retained_plans = [SO5DQCP.flavour_charge(s, s, SO5DQCP.SO5_GAMMAS[2]) for _ in 1:12]
        for plan in retained_plans
            mul!(zeros(ComplexF64, s.dim), plan, rng_inputs_real[1])
        end
        @test FuzzySphereCore.MemoryGovernance.workspace_cache_capacity() == 8
        @test FuzzySphereCore.MemoryGovernance.workspace_cache_size() <= 8

        # Exceptions also unwind the scoped arena and release its strong references.
        failed_arena = Ref{Any}(nothing)
        fail_scope = function ()
            FuzzySphereCore.MemoryGovernance.with_workspace_arena() do arena
                failed_arena[] = arena
                mul!(zeros(ComplexF64, s.dim), O, rng_inputs_real[1])
                error("intentional workspace-scope unwind")
            end
        end
        @test_throws ErrorException fail_scope()
        @test isempty(failed_arena[].entries)

        # Explicit production scopes are bounded too. If every slot is
        # borrowed, overflow gets a temporary nested arena instead of evicting
        # a scratch matrix that an active or reentrant call still references.
        MG = FuzzySphereCore.MemoryGovernance
        @test MG.WorkspaceArena().capacity == 8
        MG.with_workspace_arena() do default_scope
            @test default_scope.capacity == 8
        end
        MG.with_workspace_arena(capacity=2) do arena
            MG.with_workspace(:arena_a, () -> Ref(:a)) do a
                MG.with_workspace(:arena_b, () -> Ref(:b)) do b
                    @test MG.workspace_cache_size() == 2
                    @test MG.workspace_cache_capacity() == 2
                    MG.with_workspace(:arena_c, () -> Ref(:c)) do c
                        # The nested overflow scope owns C while A and B stay
                        # borrowed by the outer call.
                        @test MG.workspace_cache_size() == 1
                        @test MG.workspace_cache_capacity() == 2
                        @test c[] == :c
                    end
                    @test arena.entries[:arena_a] === a
                    @test arena.entries[:arena_b] === b
                    @test length(arena.entries) == 2
                end
            end
        end
    end

    # ==============================================================================
    # 4. SO5Casimir 算符 Plan 与 Workspace 分离及并发安全
    # ==============================================================================
    @testset "SO5Casimir: Plan/Workspace separation and thread-safe mul!" begin
        s = SO5DQCP.build_sector(2)
        C = SO5DQCP.so5_casimir(s; parallel=false)

        @test C.ws === nothing
        ws_C = SO5DQCP.action_workspace(C)
        @test ws_C.ws !== nothing
        @test ws_C.ws.task === current_task()

        K = 16
        inputs = [randn(s.dim) for _ in 1:K]
        expected = [ws_C * x for x in inputs]

        actual = [zeros(Float64, s.dim) for _ in 1:K]
        @sync for i in 1:K
            Threads.@spawn begin
                mul!(actual[i], C, inputs[i])
            end
        end

        for i in 1:K
            @test norm(actual[i] - expected[i]) < 1e-12
        end
    end

    # ============================================================================
    # 5. Streamed full C2 action uses short-lived, exception-safe arenas
    # ============================================================================
    @testset "Streamed Casimir action: scoped workspace lifecycle" begin
        s = SO5DQCP.build_sector(2)
        x = randn(s.dim)
        y1 = zeros(s.dim)
        y2 = zeros(s.dim)
        fallback_size = FuzzySphereCore.MemoryGovernance.workspace_cache_size()

        SO5DQCP.apply_so5_casimir_streamed!(y1, s, x; parallel=false)
        SO5DQCP.apply_so5_casimir_streamed!(y2, s, x; parallel=false)

        @test norm(y1 - y2) < 1e-12
        # Every root action's executor arena is released before the next call.
        @test FuzzySphereCore.MemoryGovernance.workspace_cache_size() == fallback_size

        xc = ComplexF64.(x) .+ im .* randn(s.dim)
        yc = zeros(ComplexF64, s.dim)
        SO5DQCP.apply_so5_casimir_streamed!(yc, s, xc; parallel=false)
        C = SO5DQCP.so5_casimir(s; parallel=false)
        @test norm(yc - C * xc) < 1e-11
    end
end
