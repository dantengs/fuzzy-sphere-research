using Test
using LinearAlgebra
using Base.Threads

using FuzzySphereCore
using SO5DQCP

@testset "Memory Architecture and Concurrency Governance" begin

    # ==============================================================================
    # 1. get_proc_rss_gib() 快速返回与免外部进程调用测试
    # ==============================================================================
    @testset "get_proc_rss_gib(): Fast query without external subprocess" begin
        # 验证基础返回值类型与物理合理性
        rss = get_proc_rss_gib()
        @test rss isa Float64
        @test rss > 0.0
        @test rss < 1024.0  # 单进程物理内存应在合理范围内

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
        @test rss_purged > 0.0

        # 验证默认参数调用同样瞬时返回
        t_default = @elapsed sync_purge_memory!("Test Default"; verbose=false)
        @test t_default < 0.5
    end

    # ==============================================================================
    # 3. ObservableSum 算符 Plan 与 Workspace 分离及并发 mul! 安全
    # ==============================================================================
    @testset "ObservableSum: Plan/Workspace separation and thread-safe mul!" begin
        s = SO5DQCP.build_sector(2)
        O = SO5DQCP.flavour_charge(s, s, SO5DQCP.SO5_GAMMAS[2])

        # 验证只读定义（Plan）状态：未绑定私有执行工作区
        @test O.ws === nothing

        # 验证 action_workspace 返回任务私有工作区 (Workspace Arena)
        ws_O1 = SO5DQCP.action_workspace(O)
        ws_O2 = SO5DQCP.action_workspace(O)
        @test ws_O1.ws !== nothing
        @test ws_O2.ws !== nothing
        @test ws_O1.ws.task === current_task()
        # 两次调用 action_workspace 得到的工作区内部缓冲区相互独立
        @test ws_O1.ws !== ws_O2.ws
        @test ws_O1.ws.bx !== ws_O2.ws.bx
        @test ws_O1.ws.by !== ws_O2.ws.by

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
end
