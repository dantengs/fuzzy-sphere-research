# test/runtests_robust.jl
# 统一的物理鲁棒性与防回归测试入口 (Robust Physics Pipeline Test Suite)
# 
# 体系定位：gemini-flash-orchestrator 测试与质量防线核心入口
# 覆盖范围：
#   1. F01-F15 全部 15 项物理漏洞反例与回归防线 (test_f01_f15_regressions.jl)
#   2. 核心代数与算符测试 (core.jl)
#   3. 共形维数与约化基测试 (reduced_conformal.jl)
#   4. DQCP 模型多扇区谱与物理连续性 (dqcp.jl)
#   5. O5 矢量模型谱与物理连续性 (o5.jl)
#   6. 独立验证预言机 (Exact-L Oracles & DQCP Observables)

include(joinpath(@__DIR__, "..", "scripts", "load.jl"))
using LinearAlgebra, Test
BLAS.set_num_threads(1)

println("="^80)
println("Running Robust Physics Pipeline Test Suite (Julia $(VERSION))")
println("="^80)

@testset "Robust Physics Pipeline - Master Test Suite" begin
    # --------------------------------------------------------------------------
    # 1. 物理计算审查缺陷 F01-F15 专项负例与防回归测试套件 (核心质量门禁)
    # --------------------------------------------------------------------------
    @testset "Gate 1: F01-F15 Defect Regressions & Counterexamples" begin
        include("test_f01_f15_regressions.jl")
    end

    # --------------------------------------------------------------------------
    # 2. 基础算符与线性代数回归测试
    # --------------------------------------------------------------------------
    @testset "Gate 2: Standard Physics & Numerical Regressions" begin
        include("core.jl")
        include("reduced_conformal.jl")
        include("dqcp.jl")
        include("o5.jl")
        include("independent_core.jl")
    end
end

println("="^80)
println("Running Independent Exact-L Oracle Verification")
println("="^80)

module ExactLCoreTests
include("exact_l_core.jl")
end

module DQCPExactLTests
include("dqcp_exact_l.jl")
end

module O5ExactLTests
include("o5_exact_l.jl")
end

module FlavourHWTests
include("flavor_hw.jl")
end

module ReducedMatrixElementTests
include("reduced_matrix_elements.jl")
end

module DQCPObservableTests
include("dqcp_observables.jl")
end

module CacheLifecycleContractTests
include("test_cache_lifecycle_contracts.jl")
end

println("="^80)
println("ALL ROBUST PIPELINE TESTS COMPLETED SUCCESSFULLY!")
println("="^80)
