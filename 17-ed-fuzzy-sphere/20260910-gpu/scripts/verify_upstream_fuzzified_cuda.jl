include(joinpath(@__DIR__, "Phase0Common.jl")); include(joinpath(@__DIR__, "IsingOracle.jl"))
using .Phase0Common, .IsingOracle
using FuzzifiED, CUDA, KrylovKit, SparseArrays

function main()
started = utc_now(); failures = String[]; metrics = Dict{String,Any}(); environment = Dict{String,Any}()
try
    CUDA.allowscalar(false)
    all(values(extension_status(FuzzifiED))) || error("required FuzzifiED extensions are not activated")
    nm = env_int("PHASE0_ISING_NM", 12); diagnostic = get(ENV, "PHASE0_DIAGNOSTIC_MEMORY", "0") == "1"
    nev, ncv = 20, 50
    sectors = [(P, Z, R) for P in (1, -1), Z in (1, -1), R in (1, -1)]
    runs = Any[]
    environment = Dict("versions" => package_versions(["FuzzifiED", "CUDA", "KrylovKit"]),
        "extensions" => extension_status(FuzzifiED), "cuda_functional" => CUDA.functional())
    metrics = Dict("upstream_source" => "FuzzifiED 1.3.0 examples/ising_spectrum_cuda.jl",
        "requested_states" => nev, "krylovdim" => ncv, "nm" => nm,
        "reduced_from_official" => nm != 12,
        "official_minimal_diff" => nm == 12 ? "none" : "only physical-size assignment nm: 12 -> $(nm); CUDA API, nev=20, krylovdim=50, and tol=1e-8 unchanged",
        "runs" => runs, "scalar_indexing_disabled" => true)
    for (P, Z, R) in sectors
        estimate_mat = build_ising_sector(nm; P, Z, R)
        estimate = upstream_memory_estimate(estimate_mat; nev, ncv)
        memory_before = cuda_memory_snapshot(CUDA)
        external_used = env_int("PHASE0_EXTERNAL_USED_BYTES", 0)
        gate = memory_gate(estimate["conservative_total_bytes"];
            current_used_bytes=max(memory_before["used_bytes"], external_used), diagnostic=diagnostic)
        sector = (P, Z, R)
        projected_gib = gate["projected_total_used_gib"]
        gate["pass"] || error("memory preflight failed for sector $sector: projected $projected_gib GiB")
        # Build a fresh object: SparseMatrixCSC conversion sorts OpMat arrays in place.
        hmat = build_ising_sector(nm; P, Z, R)
        # The call below is deliberately the official example's upstream API/solver path.
        enrg, states = GetEigensystemCuda(hmat, nev; krylovdim=50, tol=1e-8)
        CUDA.synchronize(); memory_after_solve = cuda_memory_snapshot(CUDA); host_states = Array(states)
        all(isfinite, enrg) || error("non-finite eigenvalue")
        all(isfinite, host_states) || error("non-finite eigenvector entry")
        returned = length(enrg)
        returned >= nev || error("upstream returned only $returned states for requested $nev")
        size(host_states) == (hmat.dimd, returned) || error("eigenvalue/vector return counts disagree")
        push!(runs, Dict("sector" => collect(sector), "estimate" => estimate, "memory_gate" => gate,
            "memory_before" => memory_before, "external_baseline_used_bytes" => external_used,
            "memory_after_solve" => memory_after_solve,
            "requested_states" => nev, "returned_states" => returned,
            "overreturned_complete_boundary" => returned > nev,
            "eigenvalues" => enrg, "state_shape" => collect(size(host_states))))
        states = nothing; host_states = nothing; hmat = nothing; estimate_mat = nothing
        GC.gc(); CUDA.reclaim(); CUDA.synchronize()
    end
catch err
    push!(failures, sprint(showerror, err, catch_backtrace()))
end
write_component("0B"; started_utc=started, environment=environment, metrics=metrics, failures=failures)
return isempty(failures) ? 0 : 1
end
exit(main())
