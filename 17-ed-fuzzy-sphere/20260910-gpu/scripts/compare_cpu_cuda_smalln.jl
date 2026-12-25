include(joinpath(@__DIR__, "Phase0Common.jl")); include(joinpath(@__DIR__, "IsingOracle.jl")); include(joinpath(@__DIR__, "SafeFuzzifiedCPU.jl"))
using .Phase0Common, .IsingOracle, .SafeFuzzifiedCPU
using LinearAlgebra
using FuzzifiED, CUDA, KrylovKit, SparseArrays

function sorted_pairs(values, vectors)
    p = sortperm(real.(values))
    return real.(values[p]), Matrix(vectors[:, p])
end

function solution_metrics(A, values, vectors, dense_values, dense_vectors, clusters)
    vals, vecs = sorted_pairs(values, vectors)
    res = residuals(A, vals, vecs)
    ps = [principal_sine(dense_vectors[:, r], vecs[:, r]) for r in clusters]
    return Dict("eigenvalues" => vals, "residuals" => res, "max_residual" => maximum(res),
        "orthogonality" => orthogonality(vecs), "eigenvalue_relative_error" => eigenvalue_error(dense_values, vals),
        "cluster_principal_sines" => ps, "max_cluster_principal_sine" => maximum(ps)), vals, vecs
end

function run_mode(cpu_hmat, gpu_hmat, A, dense_values, dense_vectors, clusters;
                  nev, ncv, tol, initvec::Union{Nothing,Vector{Float64}})
    cpu_values, cpu_vectors = initvec === nothing ?
        safe_native_get_eigensystem(cpu_hmat, nev; tol, ncv, disp_std=false) :
        safe_native_get_eigensystem(cpu_hmat, nev; tol, ncv, initvec=initvec, disp_std=false)
    GC.gc() # Regression guard: expose any native-buffer lifetime error immediately.
    cpu_metric, cpu_vals, cpu_vecs = solution_metrics(A, cpu_values, cpu_vectors, dense_values, dense_vectors, clusters)
    # The accepted contract bounds GPU residual relative to the observed CPU
    # residual.  Do not invent an additional absolute CPU residual gate.
    cpu_pass = all(isfinite, cpu_metric["residuals"]) && cpu_metric["orthogonality"] <= 1e-10 &&
        cpu_metric["eigenvalue_relative_error"] <= 1e-8 && cpu_metric["max_cluster_principal_sine"] <= 1e-6
    gpu_values = Vector{Vector{Float64}}(); gpu_vectors = Matrix{Float64}[]; gpu_metrics = Any[]
    for _ in 1:3
        # Explicit initvec must be device-resident: upstream defaults are CuArray too.
        vals, states = initvec === nothing ?
            FuzzifiED.GetEigensystemCuda(gpu_hmat, nev; tol, ncv, disp_std=false) :
            FuzzifiED.GetEigensystemCuda(gpu_hmat, nev; tol, ncv, initvec=CUDA.CuArray(initvec), disp_std=false)
        CUDA.synchronize()
        metric, sorted_vals, sorted_vecs = solution_metrics(A, vals, Array(states), dense_values, dense_vectors, clusters)
        metric["cpu_gpu_eigenvalue_relative_error"] = eigenvalue_error(cpu_vals, sorted_vals)
        cpu_gpu_sines = [principal_sine(cpu_vecs[:, r], sorted_vecs[:, r]) for r in clusters]
        metric["cpu_gpu_cluster_principal_sines"] = cpu_gpu_sines
        metric["cpu_gpu_max_cluster_principal_sine"] = maximum(cpu_gpu_sines)
        push!(gpu_metrics, metric); push!(gpu_values, sorted_vals); push!(gpu_vectors, sorted_vecs)
    end
    repeats = repeat_metrics(gpu_values, gpu_vectors)
    gpu_limit = max(10 * cpu_metric["max_residual"], 1e-8)
    pass = cpu_pass &&
        all(m -> m["max_residual"] <= gpu_limit && m["orthogonality"] <= 1e-10 &&
                 m["eigenvalue_relative_error"] <= 1e-8 && m["max_cluster_principal_sine"] <= 1e-6 &&
                 m["cpu_gpu_eigenvalue_relative_error"] <= 1e-8 &&
                 m["cpu_gpu_max_cluster_principal_sine"] <= 1e-6, gpu_metrics) &&
        repeats["eigenvalue_spread"] <= 1e-10 && repeats["projector_sine"] <= 1e-7
    return Dict("initvec" => initvec === nothing ? "upstream_default_CuArray" : "explicit_normalized_CuArray",
        "cpu" => cpu_metric, "cpu_pass" => cpu_pass, "gpu_repeats" => gpu_metrics, "repeat_metrics" => repeats,
        "gpu_residual_limit" => gpu_limit, "pass" => pass)
end

function main()
started = utc_now(); failures = String[]; metrics = Dict{String,Any}(); environment = Dict{String,Any}()
try
    CUDA.allowscalar(false)
    all(values(extension_status(FuzzifiED))) || error("required FuzzifiED extensions are not activated")
    nm, nev = env_int("PHASE0_COMPARE_NM", 6), env_int("PHASE0_COMPARE_NEV", 6)
    tol = env_float("PHASE0_EIG_TOL", 1e-8); ncv = env_int("PHASE0_NCV", max(2 * nev, nev + 10))
    diagnostic = get(ENV, "PHASE0_DIAGNOSTIC_MEMORY", "0") == "1"
    estimate = upstream_memory_estimate(build_ising_sector(nm); nev, ncv)
    memory_before = cuda_memory_snapshot(CUDA)
    external_used = env_int("PHASE0_EXTERNAL_USED_BYTES", 0)
    mem_gate = memory_gate(estimate["conservative_total_bytes"];
        current_used_bytes=max(memory_before["used_bytes"], external_used), diagnostic=diagnostic)
    mem_gate["pass"] || error("0C memory preflight failed: projected $(mem_gate["projected_total_used_gib"]) GiB")

    # CSC conversion sorts OpMat backing arrays in place; never share one object
    # across CPU, GPU, and dense reference paths.
    cpu_hmat = build_ising_sector(nm)
    gpu_hmat = build_ising_sector(nm)
    dense_hmat = build_ising_sector(nm)
    dim = Int(cpu_hmat.dimd)
    nev <= dim - 2 || error("nev=$(nev) must be <= dim-2=$(dim-2) for safe native CPU reference")
    ncv >= nev + 2 || error("ncv must be at least nev+2")
    A = SparseMatrixCSC(cpu_hmat)
    A_gpu_identity = SparseMatrixCSC(gpu_hmat)
    dense_matrix = Matrix(dense_hmat)
    A == A_gpu_identity || error("independently rebuilt CPU/GPU Hamiltonians differ")
    Matrix(A) == dense_matrix || error("independently rebuilt sparse/dense Hamiltonians differ")
    dense = eigen(Symmetric(dense_matrix))
    dense_values, dense_vectors = dense.values[1:nev], dense.vectors[:, 1:nev]
    all(isfinite, dense_values) || error("dense reference contains non-finite eigenvalues")
    full_clusters = eig_clusters(dense.values)
    clusters = [r for r in full_clusters if last(r) <= nev]
    length(clusters) == length([r for r in full_clusters if first(r) <= nev]) || error("requested nev cuts a degeneracy cluster; increase nev")
    init = [sin(0.37 * i) + cos(0.11 * i) for i in 1:dim]; init ./= norm(init)
    modes = Dict("no_initvec" => run_mode(cpu_hmat, gpu_hmat, A, dense_values, dense_vectors, clusters; nev, ncv, tol, initvec=nothing),
                 "explicit_initvec" => run_mode(cpu_hmat, gpu_hmat, A, dense_values, dense_vectors, clusters; nev, ncv, tol, initvec=init))
    CUDA.synchronize(); memory_after = cuda_memory_snapshot(CUDA)
    all(v["pass"] for v in values(modes)) || push!(failures, "one or more numerical acceptance predicates failed")
    environment = Dict("versions" => package_versions(["FuzzifiED", "CUDA", "KrylovKit"]),
        "extensions" => extension_status(FuzzifiED), "cuda_functional" => CUDA.functional(),
        "cpu_reference" => "safe native FuzzifiED ARPACK wrapper with dim×(nev+1) buffer and GC.@preserve")
    metrics = Dict("nm" => nm, "dimension" => dim, "nev" => nev, "ncv" => ncv, "tol" => tol,
        "dense_reference" => "LinearAlgebra.eigen(Symmetric(Matrix(OpMat))) FP64",
        "hamiltonian_independent_rebuild_equal" => true, "memory_estimate" => estimate,
        "memory_gate" => mem_gate, "memory_before" => memory_before,
        "external_baseline_used_bytes" => external_used, "memory_after" => memory_after,
        "complete_degeneracy_clusters" => [collect(r) for r in clusters], "modes" => modes,
        "thresholds" => Dict("gpu_residual" => "<= max(10*CPU residual, 1e-8)", "orthogonality" => 1e-10,
            "eigenvalue_relative_error" => 1e-8, "principal_sine" => 1e-6,
            "repeat_eigenvalue_spread" => 1e-10, "repeat_projector_sine" => 1e-7))
catch err
    push!(failures, sprint(showerror, err, catch_backtrace()))
end
write_component("0C"; started_utc=started, environment=environment, metrics=metrics, failures=failures)
return isempty(failures) ? 0 : 1
end
exit(main())
