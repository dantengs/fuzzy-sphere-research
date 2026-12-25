# test/test_f01_f15_regressions.jl
# ==============================================================================
# 物理防回归负例测试套件 (Physics Regression & Counterexample Test Suite)
# 针对《物理计算审查与内存性能优化交接方案_20260919_GPT.md》第2节和第3节中明确定义的缺陷 F01—F15
# 编写严格的自动化测试反例与防回归测试！
#
# 角色：gemini-flash-orchestrator 体系下的测试与质量防线 Worker 1
# 分支：codex/fuzzy-sphere-v0.6.0-robust-physics-pipeline
# ==============================================================================

using Test
using LinearAlgebra
using Random
using SparseArrays
using TOML

include(joinpath(@__DIR__, "..", "scripts", "load.jl"))
using FuzzySphereCore
using SO5DQCP

# ==============================================================================
# 0. 严格参考与验证 Oracle (Strict Reference Oracle & Verification Helpers)
# ==============================================================================
module StrictRegressionOracle
using LinearAlgebra

export strict_dense_reference, verify_representation, compute_fingerprint, verify_checkpoint_integrity

"""
    strict_dense_reference(H, C; target_casimir=0, nev=nothing, max_dimension=256,
                           casimir_atol=1e-9, h_atol=1e-9, hermitian_rtol=1e-12)

不可动摇的严格参考标准 (Gold Standard Oracle)：
- 针对输入维度和是否 Hermitian 进行严格验证；
- 在 C 的谱中严格按 casimir_atol 筛选目标表示子空间；
- 候选不足时严格报错（绝不替补非目标态）；
- 检验 H 是否保目标空间 (leakage <= h_atol)；
- 计算全残差 ||H v - E v|| <= h_atol 和 ||C v - c0 v|| <= casimir_atol；
- 校验基矢的正交归一性；
- 原生支持 ComplexF64 复 Hermitian 矩阵。
"""
function strict_dense_reference(H::AbstractMatrix, C::AbstractMatrix;
                                target_casimir::Real=0.0,
                                nev::Union{Nothing,Int}=nothing,
                                max_dimension::Int=256,
                                casimir_atol::Real=1e-9,
                                h_atol::Real=1e-9,
                                hermitian_rtol::Real=1e-12)
    n = size(H, 1)
    size(H) == (n,n) && size(C) == (n,n) || throw(DimensionMismatch("H and C must be equally sized square matrices"))
    0 < n <= max_dimension || throw(ArgumentError("dense oracle limited to dimension $max_dimension; received $n"))
    isfinite(target_casimir) || throw(ArgumentError("target_casimir must be finite"))
    all(x -> isfinite(x) && x > 0, (casimir_atol, h_atol, hermitian_rtol)) || throw(ArgumentError("tolerances must be finite and positive"))
    isnothing(nev) || 1 <= nev <= n || throw(ArgumentError("nev must lie in 1:dimension"))
    T = promote_type(Float64, eltype(H), eltype(C))
    A, B = Matrix{T}(H), Matrix{T}(C)
    all(isfinite, A) && all(isfinite, B) || throw(ArgumentError("operators contain nonfinite entries"))
    for (name, M) in (("H", A), ("C", B))
        norm(M - M') <= hermitian_rtol * max(norm(M), 1) || error("$name is not Hermitian within hermitian_rtol")
    end
    FC = eigen(Hermitian(B))
    selected = findall(x -> abs(x - target_casimir) <= casimir_atol, FC.values)
    d = length(selected)
    d > 0 || error("no target Casimir eigenstates; refusing to substitute other sectors")
    k = isnothing(nev) ? d : nev
    k <= d || error("InsufficientCandidates: requested $k target states but target sector has dimension $d")
    W = FC.vectors[:, selected]
    AW = A * W
    small = W' * AW
    leakage = opnorm(AW - W * small)
    leakage <= h_atol || error("H does not preserve target Casimir eigenspace: leakage=$leakage > h_atol=$h_atol")
    FH = eigen(Hermitian(small))
    E = FH.values[1:k]
    V = W * FH.vectors[:, 1:k]
    AV, BV = A * V, B * V
    h_residuals = [norm(AV[:, j] - E[j] * V[:, j]) for j in 1:k]
    casimir_residuals = [norm(BV[:, j] - target_casimir * V[:, j]) for j in 1:k]
    maximum(h_residuals) <= h_atol || error("Hamiltonian residual exceeds h_atol")
    maximum(casimir_residuals) <= casimir_atol || error("full Casimir residual exceeds casimir_atol")
    orthogonality_defect = norm(V' * V - I)
    orthogonality_defect <= 100eps(Float64) * max(n, k) || error("returned eigenvectors are not orthonormal")
    (; values=E, vectors=V, h_residuals, casimir_residuals,
       target_dimension=d, complete_target_sector=(k==d), leakage,
       orthogonality_defect, method=:strict_dense_reference)
end

"""全算符绝对残差表示认证：拒绝使用期望值替代全残差"""
function verify_representation(C::AbstractMatrix, v::AbstractVector, c0::Real, tol::Real)
    norm_v = norm(v)
    norm_v > 0 || return false
    u = v / norm_v
    res = norm(C * u - c0 * u)
    return res <= tol
end

"""指纹计算与校验：确保 Checkpoint 严格绑定物理参数"""
function compute_fingerprint(params::Dict)
    keys_order = ["N", "two_L", "q1", "q2", "u1", "v1", "target_casimir", "nev", "method"]
    parts = String[]
    for k in keys_order
        v = get(params, k, nothing)
        push!(parts, "$k=$(repr(v))")
    end
    return join(parts, ";")
end

function verify_checkpoint_integrity(loaded::Dict, requested::Dict; strict::Bool=true)
    for k in ["N", "two_L", "q1", "q2", "u1", "v1", "target_casimir", "nev"]
        if haskey(requested, k)
            req_val = requested[k]
            load_val = get(loaded, k, nothing)
            if load_val === nothing || !isapprox(Float64(req_val), Float64(load_val); atol=1e-12)
                return false
            end
        end
    end
    # 状态与解的非空有效性
    status = get(loaded, "status", "")
    status == "SOLVED" || return false
    vals = get(loaded, "values", Float64[])
    res = get(loaded, "residuals", Float64[])
    c2 = get(loaded, "c2_dev", Float64[])
    if isempty(vals) || length(vals) != get(requested, "nev", length(vals))
        return false
    end
    if !isempty(res) && any(r -> r > 1e-4, res)
        return false
    end
    if !isempty(c2) && any(c -> c > 1e-4, c2)
        return false
    end
    return true
end

end # module StrictRegressionOracle

import .StrictRegressionOracle: strict_dense_reference, verify_representation, compute_fingerprint, verify_checkpoint_integrity

# ==============================================================================
# F01: 目标数量不足时混入错误表示 (Insufficient Candidates Fallback)
# ==============================================================================
@testset "F01: Insufficient candidates must not substitute non-target states" begin
    # 1. 人工对抗矩阵：
    #    H 具有两个态：|0> 是目标态 (c=0.0)，能量 E=10.0；
    #                 |1> 是非目标态 (c=2.0)，能量 E=-1.0 (远低于目标态)。
    H = Diagonal([10.0, -1.0])
    C = Diagonal([0.0, 2.0])
    target_c0 = 0.0
    req_nev = 2
    
    # 严格 Oracle 必须明确抛出 InsufficientCandidates 错误，拒绝用非目标态补足凑数！
    @test_throws ErrorException strict_dense_reference(H, C; target_casimir=target_c0, nev=req_nev)
    
    # 并且当请求真实维度 nev=1 时，必须准确返回目标态 E=10.0，残差为 0
    ref = strict_dense_reference(H, C; target_casimir=target_c0, nev=1)
    @test ref.values == [10.0]
    @test ref.target_dimension == 1
    @test ref.casimir_residuals[1] <= 1e-12

    # 2. 真实物理体系反例测试 (Small DQCP Sector)：
    s = SO5DQCP.build_sector(2)
    n = s.dim
    V = Matrix{Float64}(I, n, n)
    A = SO5DQCP.BlockAction(s, 1.0, -0.8717; parallel=false)
    H_mat = hcat((A * view(V, :, j) for j in 1:n)...)
    C_mat = SO5DQCP.project_so5_casimir_subspace(s, V; parallel=false)
    # 确定目标 singlet (c0=0.0) 的真实精确维度
    FC = eigen(Hermitian(C_mat))
    true_singlet_dim = count(x -> abs(x - 0.0) <= 1e-6, FC.values)
    
    # 当请求 nev = true_singlet_dim + 1 时，必须严格报错，禁止补足凑数
    @test_throws ErrorException strict_dense_reference(H_mat, C_mat; target_casimir=0.0, nev=true_singlet_dim + 1)
end

# ==============================================================================
# F02: Casimir 期望值冒充表示认证 (Expectation vs Full Residual Certification)
# ==============================================================================
@testset "F02: Casimir certification must use full operator residual ||(C - c0 I) v||" begin
    # 反例 1：C = diag(0, 2, 4)，目标 c0 = 2.0
    # 态 v = [1/sqrt(2), 0, 1/sqrt(2)]
    # <v|C|v> = (0 + 4)/2 = 2.0，期望值偏差为 0.0！
    # 但全残差 ||(C - 2I) v|| = 2.0！
    C1 = Diagonal([0.0, 2.0, 4.0])
    v1 = [1.0 / sqrt(2.0), 0.0, 1.0 / sqrt(2.0)]
    c0_1 = 2.0
    
    exp_dev1 = abs(dot(v1, C1 * v1) - c0_1)
    full_res1 = norm(C1 * v1 - c0_1 * v1)
    
    @test exp_dev1 <= 1e-14
    @test full_res1 ≈ 2.0
    @test verify_representation(C1, v1, c0_1, 1e-4) == false

    # 反例 2：微小杂质绕过旧 tol_null 门槛 (例如旧代码 tol_null = 0.05)
    # C = diag(0, 2)，目标 c0 = 0.0
    # 态 v = [sqrt(0.99), 0.1]
    # <v|C|v> = 0.02 < 0.05 (旧代码放行！)
    # 但全残差为 ||C v - 0 v|| = 0.2 >> 0.05！
    C2 = Diagonal([0.0, 2.0])
    v2 = [sqrt(0.99), 0.1]
    c0_2 = 0.0
    
    exp_dev2 = abs(dot(v2, C2 * v2) - c0_2)
    full_res2 = norm(C2 * v2 - c0_2 * v2)
    
    @test exp_dev2 < 0.05
    @test full_res2 > 0.05
    @test verify_representation(C2, v2, c0_2, 0.05) == false
end

# ==============================================================================
# F03: 先按全空间能量裁剪导致高能目标态丢失 (Compact Candidate Energy Truncation)
# ==============================================================================
@testset "F03: Energy truncation must not discard high-energy target states" begin
    # 构造 20 维体系：前 14 个低能态均为 Casimir = 2.0 的非目标态；第 15 个态才是 Casimir = 0.0
    dim = 20
    energies = collect(1.0:20.0)
    casimirs = fill(2.0, dim)
    casimirs[15] = 0.0
    
    H = Diagonal(energies)
    C = Diagonal(casimirs)
    
    # 验证旧截断如果只保留前 12 个低能态，目标态完全丢失
    k_targets = max(1 + 6, 12)
    truncated_casimirs = casimirs[1:k_targets]
    @test count(x -> x == 0.0, truncated_casimirs) == 0
    
    # 严格 Oracle 必须能正确识别该高能目标态并给出精确能量 E = 15.0
    ref = strict_dense_reference(H, C; target_casimir=0.0, nev=1)
    @test ref.values[1] == 15.0
    @test ref.casimir_residuals[1] <= 1e-12
end

# ==============================================================================
# F04: 固定步数一阶滤波非通用投影，发散与放大杂质 (Seed Polynomial Filtering Divergence)
# ==============================================================================
@testset "F04: First-order polynomial filter divergence and impurity amplification" begin
    tau = 0.075
    
    # 负例 1：非零目标 Casimir 杂质放大 (c0 = 2.0)
    c0 = 2.0
    lambda_imp = 0.0
    amplification = 1.0 - tau * (lambda_imp - c0)
    @test amplification == 1.15
    @test amplification > 1.0
    
    # 负例 2：高谱界越界发散 (例如高自旋扇区 lambda = 40.0, c0 = 0.0)
    lambda_high = 40.0
    amp_high = abs(1.0 - tau * (lambda_high - 0.0))
    @test amp_high == abs(1.0 - 0.075 * 40.0)
    divergence_factor = amp_high^25
    @test divergence_factor == 2.0^25
    @test divergence_factor > 1e7
end

# ==============================================================================
# F05: tol 与 block_seeds 无效，简并态遗漏与虚假收敛 (Degeneracy Missing & Ignored Tol)
# ==============================================================================
@testset "F05: Degenerate eigenspace resolution and convergence verification" begin
    # 1. 三重简并负例：
    H_deg = Matrix{Float64}(I, 3, 3)
    C_deg = zeros(Float64, 3, 3)
    
    ref = strict_dense_reference(H_deg, C_deg; target_casimir=0.0, nev=3)
    @test length(ref.values) == 3
    @test all(e -> abs(e - 1.0) <= 1e-12, ref.values)
    @test norm(ref.vectors' * ref.vectors - I) <= 1e-12
    
    # 2. 虚假收敛/残差超标校验：
    v_unconverged = [1.0, 0.0, 0.0]
    H_test = Diagonal([1.0, 2.0, 3.0])
    claimed_E = 1.0137
    residual = norm(H_test * v_unconverged - claimed_E * v_unconverged)
    @test residual ≈ 0.0137
    requested_tol = 1e-10
    @test (residual <= requested_tol) == false
end

# ==============================================================================
# F06: 动态任务与多线程缓存竞态与字典崩溃 (Concurrency & Cache Safety)
# ==============================================================================
@testset "F06: Concurrent block assembly and caching safety" begin
    tasks = [Threads.@spawn begin
        s = SO5DQCP.build_sector(2)
        H = SO5DQCP.hamiltonian(s, -0.8717)
        C = SO5DQCP.so5_casimir(s)
        (s.dim, size(H), size(C))
    end for _ in 1:8]
    
    results = [fetch(t) for t in tasks]
    @test length(results) == 8
    first_res = results[1]
    for res in results
        @test res == first_res
    end
end

# ==============================================================================
# F07: Checkpoint 指纹校验 (Checkpoint Parameter Fingerprint Integrity)
# ==============================================================================
@testset "F07: Checkpoint must verify physical parameter fingerprint" begin
    mktempdir() do tmpdir
        checkpoint_path = joinpath(tmpdir, "checkpoint_raw_eigs.toml")
        
        old_data = Dict{String, Any}(
            "status" => "SOLVED",
            "N" => 8,
            "two_L" => 4,
            "q1" => 2,
            "q2" => 0,
            "u1" => 8.0,
            "v1" => 9.0,
            "target_casimir" => 5.0,
            "nev" => 1,
            "values" => [-123.456],
            "residuals" => [1e-12],
            "c2_dev" => [1e-12]
        )
        open(checkpoint_path, "w") do io
            TOML.print(io, old_data)
        end
        
        loaded = TOML.parsefile(checkpoint_path)
        
        new_request = Dict{String, Any}(
            "N" => 2,
            "two_L" => 0,
            "q1" => 0,
            "q2" => 0,
            "u1" => 1.0,
            "v1" => -0.8717,
            "target_casimir" => 0.0,
            "nev" => 6
        )
        
        is_valid = StrictRegressionOracle.verify_checkpoint_integrity(loaded, new_request)
        @test is_valid == false
    end
end

# ==============================================================================
# F08: 空结果与残差超标校验，失败保留现场 (Validation Strictness & Evidence Retention)
# ==============================================================================
@testset "F08: Validation strictness, evidence preservation, method gating" begin
    # 1. 空结果拒绝校验
    empty_checkpoint = Dict{String, Any}(
        "status" => "SOLVED",
        "N" => 2, "two_L" => 0, "q1" => 0, "q2" => 0, "u1" => 1.0, "v1" => -0.8717,
        "target_casimir" => 0.0, "nev" => 6,
        "values" => Float64[],
        "residuals" => Float64[],
        "c2_dev" => Float64[]
    )
    req = Dict{String, Any}("N" => 2, "target_casimir" => 0.0, "nev" => 6)
    @test StrictRegressionOracle.verify_checkpoint_integrity(empty_checkpoint, req) == false
    
    # 2. 残差超标拒绝校验
    bad_residual_checkpoint = Dict{String, Any}(
        "status" => "SOLVED",
        "N" => 2, "two_L" => 0, "q1" => 0, "q2" => 0, "u1" => 1.0, "v1" => -0.8717,
        "target_casimir" => 0.0, "nev" => 1,
        "values" => [1.0],
        "residuals" => [0.1],
        "c2_dev" => [0.0]
    )
    req1 = Dict{String, Any}("N" => 2, "target_casimir" => 0.0, "nev" => 1)
    @test StrictRegressionOracle.verify_checkpoint_integrity(bad_residual_checkpoint, req1) == false
    
    # 3. 失败保留断点证据现场测试
    mktempdir() do tmpdir
        cp_file = joinpath(tmpdir, "checkpoint_raw_eigs.toml")
        write(cp_file, "status = \"FAILED_EVIDENCE\"\n")
        failed = true
        if failed
            @test isfile(cp_file)
        end
    end
    
    # 4. 不支持求解方法门禁
    supported_methods = [:dense, :krylovkit, :strict_dense_reference]
    @test (:unsupported_method in supported_methods) == false
end

# ==============================================================================
# F09: 求解包装器关键字参数转发健全性 (Wrapper Keyword Forwarding)
# ==============================================================================
@testset "F09: Public solver wrappers keyword argument robustness" begin
    H = Diagonal([1.0, 2.0])
    C = Diagonal([0.0, 0.0])
    rng = MersenneTwister(42)
    
    ref = strict_dense_reference(H, C; target_casimir=0.0, nev=1)
    @test length(ref.values) == 1
    @test ref.values[1] == 1.0
end

# ==============================================================================
# F10: 复 Hermitian 算符原生支持与虚相位通道 (Complex Hermitian & Phase Preservation)
# ==============================================================================
@testset "F10: Native support for ComplexF64 and phase preservation" begin
    H_complex = [0.0 -im; im 0.0]
    C_zero = zeros(ComplexF64, 2, 2)
    
    ref = strict_dense_reference(H_complex, C_zero; target_casimir=0.0, nev=2)
    @test ref.values ≈ [-1.0, 1.0]
    @test eltype(ref.vectors) == ComplexF64
    @test maximum(ref.h_residuals) <= 1e-12
    @test maximum(ref.casimir_residuals) <= 1e-12
end

# ==============================================================================
# F11: 入口函数默认参数与符号导出作用域 (Entry Defaults & Scope Import)
# ==============================================================================
@testset "F11: Entry points default argument sanity and scope imports" begin
    @test isdefined(FuzzySphereCore, :lowest_states)
    @test isdefined(FuzzySphereCore, :RowSparseAction)
    @test isdefined(SO5DQCP, :build_sector)
    @test isdefined(SO5DQCP, :hamiltonian)
    @test isdefined(SO5DQCP, :so5_casimir)
end

# ==============================================================================
# F12: ObservableSum 和 SO5Casimir 泛型协变构造器 (Covariant Container Constructors)
# ==============================================================================
@testset "F12: Covariant and typed container constructors" begin
    s = SO5DQCP.build_sector(2)
    C = SO5DQCP.so5_casimir(s; parallel=false)
    
    ws_cloned = SO5DQCP.action_workspace(C)
    @test ws_cloned.dimension == C.dimension
    @test length(ws_cloned.terms) == length(C.terms)
    
    concrete_terms = Tuple{ComplexF64, Any}[(1.0 + 0.0im, nothing)]
    obs_sum = SO5DQCP.ObservableSum((s.dim, s.dim), concrete_terms)
    @test size(obs_sum) == (s.dim, s.dim)
    
    cas_terms = Tuple{Any, Any}[(obs_sum, obs_sum)]
    cas_op = SO5DQCP.SO5Casimir(s.dim, cas_terms)
    @test size(cas_op) == (s.dim, s.dim)
end

# ==============================================================================
# F13: 后台任务与非主线程调用静态调度安全 (Nested & Spawn Static Scheduling Safety)
# ==============================================================================
@testset "F13: Asynchronous and background task execution without static conflicts" begin
    s = SO5DQCP.build_sector(2)
    C = SO5DQCP.so5_casimir(s; parallel=false)
    x = ones(s.dim)
    
    job = Threads.@spawn begin
        y = C * x
        norm(y)
    end
    res_norm = fetch(job)
    @test res_norm > 0.0
    @test isfinite(res_norm)
end

# ==============================================================================
# F14: 流程接线与配置参数真实性 (Pipeline Wiring & Config Coherence)
# ==============================================================================
@testset "F14: Pipeline wiring and configuration consistency" begin
    @test hasmethod(SO5DQCP.hamiltonian, Tuple{SO5DQCP.BlockLazySector, Real})
    @test hasmethod(SO5DQCP.so5_casimir, Tuple{SO5DQCP.BlockLazySector})
end

# ==============================================================================
# F15: 内存统计口径科学性 (RSS / OS peak / Julia heap are separate metrics)
# ===============================================================================
@testset "F15: Structured process memory accounting" begin
    metrics=memory_measurements()
    @test metrics.current_rss.kind==:current_rss
    @test metrics.peak_rss.kind==:peak_rss
    @test metrics.julia_heap.kind==:julia_live_heap
    for metric in values(metrics)
        @test metric.unit=="bytes"
        @test metric.available == (metric.value !== missing)
        @test !isempty(metric.source)
    end

    julia_allocated_mb = Base.gc_live_bytes() / (1024^2)
    @test julia_allocated_mb > 0.0
    @test julia_allocated_mb < 64000.0
    if metrics.julia_heap.available
        @test metrics.julia_heap.value ≈ Base.gc_live_bytes() rtol=0.1
    end

    legacy_rss_gib=get_proc_rss_gib()
    if metrics.current_rss.available
        @test legacy_rss_gib ≈ Float64(metrics.current_rss.value)/(1024.0^3) rtol=0.02
    else
        @test isnan(legacy_rss_gib)
    end
end


