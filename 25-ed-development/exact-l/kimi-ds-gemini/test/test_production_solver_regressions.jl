# test/test_production_solver_regressions.jl
# ==============================================================================
# 生产大体系求解器核心缺陷 (F01-F05, F10) 防回归测试
# 直接调用生产求解器 solve_nullspace_projected 进行全体系物理与对抗算例验证
# 严禁使用玩具 dense reference
# ==============================================================================

using Test
using LinearAlgebra
using Random

include(joinpath(@__DIR__, "..", "scripts", "load.jl"))
using FuzzySphereCore
using SO5DQCP

_full_so5_casimir_action(s; parallel=false) = (out, x) -> begin
    SO5DQCP.apply_so5_casimir_streamed!(out, s, x; parallel=parallel)
    nothing
end

@testset "Production Solver Regressions (F01-F05, F10)" begin

    @testset "Solver tolerances reject nonfinite values" begin
        H_tolerance = Matrix{Float64}(I, 2, 2)
        C_tolerance = zeros(2, 2)

        for invalid_tolerance in (Inf, NaN)
            @test_throws ArgumentError lowest_states(H_tolerance; nev=1, tol=invalid_tolerance)
            @test_throws ArgumentError lowest_states(H_tolerance; nev=1, atol=invalid_tolerance)
            @test_throws ArgumentError solve_nullspace_projected(
                H_tolerance, C_tolerance; nev=1, tol=invalid_tolerance)
            @test_throws ArgumentError solve_nullspace_projected(
                H_tolerance, C_tolerance; nev=1, tol_null=invalid_tolerance)
            @test_throws ArgumentError solve_nullspace_projected(
                H_tolerance, C_tolerance; nev=1, tol_casimir=invalid_tolerance)
            @test_throws ArgumentError solve_nullspace_projected(
                H_tolerance, C_tolerance; nev=1, cluster_tol=invalid_tolerance)
            @test_throws ArgumentError project_nullspace_subspace(
                H_tolerance, C_tolerance; nev=1, tol_null=invalid_tolerance)
            @test_throws ArgumentError spectral_window(
                H_tolerance; cutoff=1.0, cluster_tol=invalid_tolerance)
        end

        # Omitting atol still disables the absolute-residual cap, as before.
        @test lowest_states(H_tolerance; nev=1).E == [1.0]

        cached = SpectrumCache(AffineFamily((H_tolerance,), t -> (1.0,)))
        cached_lowest!(cached, 0.0; nev=1)
        for invalid_tolerance in (Inf, NaN)
            @test_throws ArgumentError cached_lowest!(cached, 0.0;
                nev=1, tol=invalid_tolerance)
            @test_throws ArgumentError cached_lowest!(cached, 0.0;
                nev=1, atol=invalid_tolerance)
        end
    end

    @testset "Remaining public tolerances reject nonfinite values" begin
        H_tolerance = Matrix{Float64}(I, 2, 2)
        C_tolerance = zeros(2, 2)
        family = AffineFamily((H_tolerance,), t -> (1.0,))
        A_fit = reshape([1.0], 1, 1)

        for invalid_tolerance in (Inf, NaN)
            @test_throws ArgumentError solve_stress_anchor(
                H_tolerance, C_tolerance; tol=invalid_tolerance)
            @test_throws ArgumentError solve_penalized_eigenspace(
                H_tolerance, C_tolerance; tol=invalid_tolerance)
            @test_throws ArgumentError chebyshev_subspace(
                H_tolerance; tol=invalid_tolerance)
            @test_throws ArgumentError greedy_basis(
                family, [0.0, 1.0]; tol=invalid_tolerance)
            @test_throws ArgumentError fit_coefficients(
                A_fit, [1.0]; rtol=invalid_tolerance)
            @test_throws ArgumentError lowering_matrix(
                ones(1, 1), [0.0], [1.0]; atol=invalid_tolerance)
            @test !verify_representation(
                C_tolerance, ones(2), 0.0, invalid_tolerance)
        end
    end

    # --------------------------------------------------------------------------
    # 1. 物理测试 N=3, L=0（2态，参考值 3.259530126510192, 11.271269873489853）
    # --------------------------------------------------------------------------
    @testset "Physics: N=3, L=0 (2 singlet states)" begin
        s = SO5DQCP.build_sector(3; two_L=0, q1=0, q2=0)
        A = SO5DQCP.BlockAction(s, 1.0, -0.8717; parallel=false)
        project_casimir = (V_act) -> SO5DQCP.project_so5_casimir_subspace(s, V_act; parallel=false)
        
        expected = [3.259530126510192, 11.271269873489853]
        sol = solve_nullspace_projected(A, project_casimir; target_casimir=0.0, nev=2,
                                        m_krylov=size(A, 1), maxspace=size(A, 1), tol=1e-10, tol_null=0.05,
                                        casimir_action! = _full_so5_casimir_action(s; parallel=false))
        
        @test sol.status == :converged
        @test sol.representation_status == :verified
        @test sol.window_status == :complete
        @test sol.window_complete
        @test length(sol.values) == 2
        @test isapprox(sol.values, expected; atol=1e-8)
        @test maximum(sol.residuals) < 1e-8
        @test maximum(sol.casimir_residuals) < 1e-8
        @test norm(sol.vectors' * sol.vectors - I) < 1e-10
        
        println("[PASS] N=3, L=0 values: ", sol.values, " (max |diff| = ", maximum(abs.(sol.values .- expected)), ")")
    end

    # --------------------------------------------------------------------------
    # 2. 物理测试 N=4, L=0（3态，参考值 4.938828309370863, 11.917275988948578, 16.923389999999937）
    #    核心验证：不漏第3态！
    # --------------------------------------------------------------------------
    @testset "Physics: N=4, L=0 (3 singlet states, no missing 3rd state)" begin
        s = SO5DQCP.build_sector(4; two_L=0, q1=0, q2=0)
        A = SO5DQCP.BlockAction(s, 1.0, -0.8717; parallel=false)
        project_casimir = (V_act) -> SO5DQCP.project_so5_casimir_subspace(s, V_act; parallel=false)
        
        expected = [4.938828309370863, 11.917275988948578, 16.923389999999937]
        sol = solve_nullspace_projected(A, project_casimir; target_casimir=0.0, nev=3,
                                        m_krylov=size(A, 1), maxspace=size(A, 1), tol=1e-10, tol_null=0.05,
                                        casimir_action! = _full_so5_casimir_action(s; parallel=false))
        
        @test sol.status == :converged
        @test sol.representation_status == :verified
        @test sol.window_status == :complete
        @test sol.window_complete
        @test length(sol.values) == 3
        @test isapprox(sol.values, expected; atol=1e-8)
        # 严格验证第3态准确捕获
        @test isapprox(sol.values[3], expected[3]; atol=1e-8)
        @test maximum(sol.residuals) < 1e-8
        @test maximum(sol.casimir_residuals) < 1e-8
        @test norm(sol.vectors' * sol.vectors - I) < 1e-10
        
        println("[PASS] N=4, L=0 values: ", sol.values, " (max |diff| = ", maximum(abs.(sol.values .- expected)), ")")
    end

    # --------------------------------------------------------------------------
    # 3. 物理测试 N=4, L=1（1态，参考值 14.051689999999992）
    #    核心验证：目标 Casimir=0，全残差小于 1e-8，绝不给出错误的 8.74 / C2~2
    # --------------------------------------------------------------------------
    @testset "Physics: N=4, L=1 (1 singlet state, exact Casimir certification)" begin
        s = SO5DQCP.build_sector(4; two_L=2, q1=0, q2=0)
        A = SO5DQCP.BlockAction(s, 1.0, -0.8717; parallel=false)
        project_casimir = (V_act) -> SO5DQCP.project_so5_casimir_subspace(s, V_act; parallel=false)
        
        expected = [14.051689999999992]
        sol = solve_nullspace_projected(A, project_casimir; target_casimir=0.0, nev=1,
                                        m_krylov=size(A, 1), maxspace=size(A, 1), tol=1e-10, tol_null=0.05,
                                        casimir_action! = _full_so5_casimir_action(s; parallel=false))
        
        @test sol.status == :converged
        @test sol.representation_status == :verified
        @test sol.window_status == :complete
        @test sol.window_complete
        @test length(sol.values) == 1
        @test isapprox(sol.values[1], expected[1]; atol=1e-8)
        # 绝不能返回错误的非目标态 8.74212176426001 (其属于 C2≈2 表示)
        @test abs(sol.values[1] - 8.74212176426001) > 1.0
        # 逐态 Casimir 全残差必须严格小于 1e-8
        @test sol.casimir_residuals[1] < 1e-8
        @test sol.residuals[1] < 1e-8
        @test sol.c2_dev[1] < 1e-8
        
        println("[PASS] N=4, L=1 value: ", sol.values[1], " (Casimir residual = ", sol.casimir_residuals[1], ")")
    end

    # --------------------------------------------------------------------------
    # 4. F05 Block Lanczos: 简并矩阵提取完整简并空间 (H=I3, C2=0, nev=3, block_seeds=3)
    # --------------------------------------------------------------------------
    @testset "F05: Degenerate matrix full subspace resolution" begin
        H = Matrix{Float64}(I, 3, 3)
        C2 = zeros(Float64, 3, 3)
        sol = solve_nullspace_projected(H, C2; target_casimir=0.0, nev=3, block_seeds=3, tol=1e-10)
        
        @test sol.status == :converged
        @test length(sol.values) == 3
        @test isapprox(sol.values, [1.0, 1.0, 1.0]; atol=1e-12)
        @test size(sol.vectors) == (3, 3)
        @test norm(sol.vectors' * sol.vectors - I) < 1e-12
        @test maximum(sol.residuals) < 1e-12
        @test maximum(sol.casimir_residuals) < 1e-12
        @test maximum(sol.projected_casimir_residuals) < 1e-12
        @test sol.representation_status == :verified
        @test sol.window_status == :complete
        @test sol.window_complete
        
        println("[PASS] Degenerate matrix extracted 3 full states with orthogonality defect: ", norm(sol.vectors' * sol.vectors - I))
    end

    # --------------------------------------------------------------------------
    # 5. F05 收敛性判据：未收敛时返回 :not_converged，禁止伪装收敛
    # --------------------------------------------------------------------------
    @testset "F05: Convergence check reflects actual residual against tol" begin
        H_un = Diagonal(collect(1.0:100.0))
        C_un = zeros(100, 100)
        sol = solve_nullspace_projected(H_un, C_un; nev=1, m_krylov=1,
            maxiter=10, tol=1e-30)
        
        @test sol.status == :budget_exhausted
        @test sol.window_status == :budget_exhausted
        @test sol.residuals[1] > 1e-30
        println("[PASS] Incomplete search reports :budget_exhausted (residual = $(sol.residuals[1]))")
    end

    # --------------------------------------------------------------------------
    # 6. F01/F03 目标空间不足：全空间目标态不足 nev 时返回 :target_space_insufficient，禁止混入非目标态
    # --------------------------------------------------------------------------
    @testset "F01/F03: Insufficient target space handling" begin
        # 目标表示 (c=0) 只有 1 态 (E=10.0)，非目标表示 (c=2) 为低能态 (E=-1.0)
        H_ins = Diagonal([10.0, -1.0])
        C_ins = Diagonal([0.0, 2.0])
        sol = solve_nullspace_projected(H_ins, C_ins; target_casimir=0.0, nev=2)
        
        @test sol.status == :target_space_insufficient
        @test length(sol.values) == 1
        @test sol.values[1] == 10.0
        @test sol.casimir_residuals[1] <= 1e-12
        println("[PASS] Insufficient target space properly reports :target_space_insufficient without padding")
    end

    # --------------------------------------------------------------------------
    # 7. F10 泛型标量类型：原生支持 ComplexF64 复 Hermitian 矩阵
    # --------------------------------------------------------------------------
    @testset "F10: ComplexF64 Hamiltonian support" begin
        H_c = ComplexF64[0 -im; im 0]
        C_c = zeros(ComplexF64, 2, 2)
        sol = solve_nullspace_projected(H_c, C_c; nev=2, tol=1e-10)
        
        @test sol.status == :converged
        @test isapprox(sol.values, [-1.0, 1.0]; atol=1e-12)
        @test sol.window_evidence.grade == :exhaustive_full_space
        @test sol.window_evidence.full_physical_basis
        @test eltype(sol.vectors) == ComplexF64
        @test norm(sol.vectors' * sol.vectors - I) < 1e-12
        @test maximum(sol.residuals) < 1e-12
        println("[PASS] ComplexF64 Hermitian solve succeeded with machine precision residuals")
    end

    # --------------------------------------------------------------------------
    # W01: Compressed Casimir screening must not stand in for a full C residual.
    # W02: Breakdowns, hints, degeneracy boundaries and budgets must be explicit.
    # --------------------------------------------------------------------------
    @testset "W01/W02: Full Casimir certification and minimum-window evidence" begin
        # H=I80 has an 80-state boundary cluster. The solver must span the full
        # cluster before declaring the requested six-state window complete.
        H_id80 = Matrix{Float64}(I, 80, 80)
        C_zero80 = zeros(Float64, 80, 80)
        deg = solve_nullspace_projected(H_id80, C_zero80; nev=6, block_seeds=4,
                                        tol=1e-10, tol_casimir=1e-10)
        @test deg.status == :converged
        @test length(deg.values) == 6
        @test deg.representation_status == :verified
        @test deg.window_status == :complete
        @test deg.window_complete
        @test deg.window_evidence.grade == :exhaustive_full_space
        @test deg.window_evidence.full_physical_basis
        @test deg.window_evidence.global_minimum_certified
        @test maximum(deg.residuals) < 1e-12
        @test maximum(deg.casimir_residuals) < 1e-12

        # An e80 hint is not allowed to exhaust a one-vector search. Random
        # orthogonal starts must still discover the lowest part of diag(1:80).
        H_diag80 = Diagonal(collect(1.0:80.0))
        e80 = zeros(80); e80[end] = 1.0
        low = solve_nullspace_projected(H_diag80, zeros(80, 80); nev=6,
            block_seeds=1, v_initial=e80, tol=1e-9, tol_casimir=1e-9)
        @test low.status == :converged
        @test isapprox(low.values, collect(1.0:6.0); atol=1e-8)
        @test low.window_complete
        @test low.window_evidence.grade == :exhaustive_full_space
        @test low.window_evidence.current_basis_dimension == 80
        @test maximum(low.residuals) < 1e-8

        # A 120-dimensional flat spectrum with a 48-vector cap has candidates,
        # but not evidence that the degenerate minimum cluster is complete.
        H_id120 = Matrix{Float64}(I, 120, 120)
        budget = solve_nullspace_projected(H_id120, zeros(120, 120); nev=6,
            block_seeds=4, m_krylov=100, maxspace=48, maxiter=7, tol=1e-10)
        @test length(budget.values) == 6
        @test budget.status == :budget_exhausted
        @test budget.window_status == :budget_exhausted
        @test !budget.window_complete
        @test budget.representation_status == :verified
        @test budget.info.restart_count >= 1
        @test !budget.info.target_dim_proven_shortage
        @test budget.window_evidence.grade == :unresolved
        @test !budget.window_evidence.global_minimum_certified

        # A budget stop remains identifiable even when no full C action was
        # supplied; representation status stays separately unverified.
        budget_no_c_action = solve_nullspace_projected(H_id120,
            V -> zeros(size(V, 2), size(V, 2)); nev=2, block_seeds=2,
            m_krylov=2, maxiter=1, tol=1e-10)
        @test budget_no_c_action.status == :budget_exhausted
        @test budget_no_c_action.window_status == :budget_exhausted
        @test budget_no_c_action.representation_status == :unverified
        @test budget_no_c_action.window_evidence.grade == :unresolved

        # With an exact request window inside a smaller-than-full basis, the
        # solver may report local guard evidence, but must not call it exhaustive.
        H_local = Diagonal(collect(1.0:12.0))
        C_local = zeros(12, 12)
        local_seeds = Matrix{Float64}(I, 12, 12)[:, 1:4]
        local_window = solve_nullspace_projected(H_local, C_local; nev=2,
            block_seeds=1, window_guard=2, m_krylov=4, maxspace=8,
            v_initial=local_seeds, tol=1e-10)
        @test local_window.status == :window_converged_with_guards
        @test local_window.window_status == :window_converged_with_guards
        @test !local_window.window_complete
        @test local_window.window_evidence.grade == :window_converged_with_guards
        @test !local_window.window_evidence.full_physical_basis
        @test !local_window.window_evidence.global_minimum_certified
        @test local_window.window_evidence.guard_states_after_cluster == 2

        # The guard count starts after the complete boundary-degenerate cluster,
        # not immediately after nev.
        H_cluster = Diagonal([1.0, 2.0, 3.0, 3.0, 3.0, 4.0, 5.0, 6.0,
                              7.0, 8.0, 9.0, 10.0])
        cluster_seeds = Matrix{Float64}(I, 12, 12)[:, 1:7]
        clustered = solve_nullspace_projected(H_cluster, C_local; nev=3,
            block_seeds=7, window_guard=2, m_krylov=1, maxspace=8,
            v_initial=cluster_seeds, tol=1e-10)
        @test clustered.status == :window_converged_with_guards
        @test clustered.window_evidence.boundary_cluster_end == 5
        @test clustered.window_evidence.guard_states_after_cluster == 2
        @test !clustered.window_evidence.global_minimum_certified

        # The target sector is far above all other representations. A short
        # ambient-H search may spend its budget on the lower non-target sector;
        # it must report that the target window is unresolved instead of
        # treating a local Ritz gap as proof of the target-sector minimum.
        H_high_target = Diagonal(collect(1.0:80.0))
        C_high_target = Diagonal(vcat(fill(2.0, 78), 0.0, 0.0))
        high_target = solve_nullspace_projected(H_high_target, C_high_target;
            target_casimir=0.0, nev=2, block_seeds=2, window_guard=1,
            m_krylov=5, maxspace=8, maxiter=6,
            tol=1e-10, tol_casimir=1e-10, seed=42)
        @test high_target.info.basis_dim == 8
        @test high_target.info.maxspace == 8
        @test high_target.status != :target_space_insufficient
        if high_target.status == :converged
            @test high_target.representation_status == :verified
            @test high_target.window_complete
            @test length(high_target.values) == 2
            @test isapprox(high_target.values, [79.0, 80.0]; atol=1e-8)
        else
            @test high_target.status in (:insufficient_candidates, :unverified,
                                         :budget_exhausted, :window_converged_with_guards)
            @test high_target.window_status in (:insufficient_candidates, :unverified,
                                                :budget_exhausted, :window_converged_with_guards)
            @test !high_target.window_complete
        end

        # The callback sees a genuine mixed C block whose compression can place
        # a spurious c=0 direction near the target. Full C action and a full
        # search must recover the single true zero-C state, not report six.
        C_mixed = zeros(80, 80)
        C_mixed[2, 3] = 1.0
        C_mixed[3, 2] = 1.0
        for i in 4:80
            C_mixed[i, i] = 2.0
        end
        project_mixed = V -> FuzzySphereCore.parallel_matrix_inner_product(V, C_mixed * V)
        action_mixed! = (out, x) -> begin
            mul!(out, C_mixed, x)
            nothing
        end
        e2 = zeros(80); e2[2] = 1.0
        @test isapprox(project_mixed(reshape(e2, :, 1))[1, 1], 0.0; atol=1e-12)
        @test isapprox(norm(C_mixed * e2), 1.0; atol=1e-12)
        mixed = solve_nullspace_projected(zeros(80, 80), project_mixed;
            target_casimir=0.0, nev=6, block_seeds=4, v_initial=e2,
            tol=1e-10, tol_null=0.05, tol_casimir=1e-10,
            casimir_action! = action_mixed!)
        @test mixed.status == :target_space_insufficient
        @test length(mixed.values) == 1
        @test mixed.representation_status == :verified
        @test mixed.window_status == :complete
        @test mixed.window_complete
        @test mixed.casimir_residuals[1] < 1e-10
        @test isapprox(abs(mixed.vectors[1, 1]), 1.0; atol=1e-10)

        # A full-space C eigenvalue exactly on the requested membership
        # cutoff makes the target dimension ambiguous; do not certify shortage.
        H_cutoff = zeros(3, 3)
        C_cutoff = Diagonal([0.0, 1e-10, 2.0])
        cutoff = solve_nullspace_projected(H_cutoff, C_cutoff; nev=3,
            tol=1e-10, tol_casimir=1e-10)
        @test cutoff.status == :unverified
        @test cutoff.window_status == :unverified
        @test !cutoff.window_complete
        @test !cutoff.info.target_dim_proven_shortage
        @test cutoff.window_evidence.target_dimension_boundary_ambiguous

        # Projection-only callers may still receive candidates, but cannot label
        # them as representation-certified or as a complete physical result.
        unverified = solve_nullspace_projected(Matrix{Float64}(I, 8, 8),
            V -> zeros(size(V, 2), size(V, 2)); nev=2, block_seeds=2, m_krylov=6)
        @test unverified.status == :unverified
        @test unverified.representation_status == :unverified
        @test all(isnan, unverified.casimir_residuals)
        @test all(r -> r < 1e-12, unverified.projected_casimir_residuals)
    end

    @testset "W01/W03: Full C certification metadata and legacy seed filter" begin
        s = SO5DQCP.build_sector(3; two_L=0, q1=0, q2=0)
        base = (info=(source=:contract,), values=[1.0],
                casimir_residuals=[1e-7], representation_status=:verified)
        over_tolerance = SO5DQCP._attach_dqcp_info(base, s; compact=false,
            compact_dimension=s.dim, selected_characters=nothing, tol_casimir=1e-8)
        @test !over_tolerance.info.full_casimir_certified

        within_tolerance = merge(base, (casimir_residuals=[1e-9],))
        certified = SO5DQCP._attach_dqcp_info(within_tolerance, s; compact=false,
            compact_dimension=s.dim, selected_characters=nothing, tol_casimir=1e-8)
        @test certified.info.full_casimir_certified

        rejected_quality = merge(within_tolerance, (representation_status=:rejected,))
        uncertified_quality = SO5DQCP._attach_dqcp_info(rejected_quality, s; compact=false,
            compact_dimension=s.dim, selected_characters=nothing, tol_casimir=1e-8)
        @test !uncertified_quality.info.full_casimir_certified

        empty_result = merge(base, (values=Float64[], casimir_residuals=Float64[],))
        empty_info = SO5DQCP._attach_dqcp_info(empty_result, s; compact=false,
            compact_dimension=s.dim, selected_characters=nothing, tol_casimir=1e-8)
        @test !empty_info.info.full_casimir_certified

        # The historical 25-step filter exposed a finite-step vector without
        # proving its full-C residual. It now rejects before touching the seed.
        seed = ones(Float64, s.dim)
        seed_before = copy(seed)
        @test_throws ArgumentError SO5DQCP.purify_casimir_seed!(seed, s;
            target_casimir=0.0, parallel=false, n_steps=25)
        @test seed == seed_before
    end

    @testset "W02: n > 256 automatic full-space capacity and insufficient budget" begin
        n = 257
        H_full = Matrix{Float64}(I, n, n)
        C_full = zeros(Float64, n, n)

        # capacity=min(n, maxspace, m_krylov+width_request) reaches p=n
        # automatically, just above lowest_states' dense threshold.
        exhaustive = solve_nullspace_projected(H_full, C_full; nev=4,
            block_seeds=64, window_guard=2, m_krylov=193, maxspace=n,
            maxiter=8, tol=1e-9, tol_casimir=1e-10, seed=417)
        @test exhaustive.info.basis_capacity == n
        @test exhaustive.info.basis_dim == n
        @test exhaustive.status == :converged
        @test exhaustive.window_complete
        @test exhaustive.window_evidence.grade == :exhaustive_full_space
        @test exhaustive.window_evidence.current_basis_dimension == n
        @test exhaustive.window_evidence.global_minimum_certified
        @test isapprox(exhaustive.values, ones(4); atol=1e-10)

        # A genuinely smaller admitted basis is not allowed to masquerade as
        # exhaustive when the requested full space is above the budget.
        H_capped = Matrix{Float64}(I, n, n)
        C_capped = zeros(Float64, n, n)
        capped = solve_nullspace_projected(H_capped, C_capped; nev=4,
            block_seeds=32, window_guard=2, m_krylov=32, maxspace=64,
            maxiter=4, tol=1e-9, tol_casimir=1e-10, seed=418)
        @test capped.info.basis_capacity == 64
        @test capped.info.basis_capacity < n
        @test capped.status == :budget_exhausted
        @test capped.window_status == :budget_exhausted
        @test !capped.window_complete
        @test capped.window_evidence.grade == :unresolved
        @test !capped.window_evidence.global_minimum_certified
    end

end
