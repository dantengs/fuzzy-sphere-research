# Independent comparator of actual benchmark cases; no optimized imports.
# Usage: julia compare_results.jl BASELINE_CASE OPTIMIZED_CASE OUTPUT.toml
# Numerical equivalence evidence, not a timing or production/OPE approval.
using LinearAlgebra, Serialization, SHA, TOML

function digest(path)
    open(io -> bytes2hex(sha256(io)), path)
end

function checked(path)
    payload = joinpath(path, "payload.jls")
    digest(payload) == strip(read(joinpath(path, "sha256.txt"), String)) || error("Bad payload digest: $path")
    value = open(deserialize, payload)
    value isa NamedTuple || error("Not a benchmark NamedTuple: $path")
    value
end

function near!(metrics, label, a, b; atol=1e-8, rtol=1e-9)
    size(a) == size(b) || error("$label shape mismatch")
    all(isfinite, a) && all(isfinite, b) || error("$label nonfinite")
    delta = maximum(abs.(a .- b); init=0.)
    scale = max(maximum(abs, a; init=0.), maximum(abs, b; init=0.))
    metrics[label] = Dict("maximum_absolute_error" => delta, "atol" => atol, "rtol" => rtol, "scale" => scale)
    delta <= atol + rtol * scale || error("$label difference $delta exceeds tolerance")
end

function compare_solver(old, new)
    metrics = Dict{String,Any}()
    for x in (old, new)
        size(x.V, 2) == length(x.E) == length(x.d.C2) || error("Solver state inventory")
        issorted(x.E) && all(isfinite, x.E) && all(isfinite, x.V) || error("Invalid solver arrays")
        norm(x.V' * x.V - I) <= 1e-6 || error("Independent orthogonality check")
        length(x.d.rh) == length(x.E) == length(x.d.rc) || error("Diagnostic inventory")
        all(v -> isfinite(v) && 0 <= v <= 1e-6, x.d.rh) || error("H residual failure")
        all(v -> isfinite(v) && 0 <= v <= 1e-6, x.d.rc) || error("C2 residual failure")
        x.converged >= length(x.E) || error("Insufficient convergence")
        x.provenance in ("exact_dense_all_eigenvalues", "unfiltered_SR_random_full_basis") || error("Unexpected solver provenance")
    end
    size(old.V) == size(new.V) || error("Every returned eigenstate must be compared: solver dimensions differ")
    near!(metrics, "all_returned_energies", old.E, new.E; atol=1e-7, rtol=0.)
    # The overlap maps the baseline basis into the optimized basis. Degenerate
    # eigenvectors may rotate, so Casimir is compared after that actual map.
    O = new.V' * old.V
    sigma = svdvals(O)
    minimum(sigma) >= 1-1e-5 || error("Full returned subspaces differ")
    metrics["minimum_full_subspace_singular_value"] = minimum(sigma)
    near!(metrics, "gauge_aligned_C2", Diagonal(old.d.C2), O' * Diagonal(new.d.C2) * O; atol=1e-5, rtol=0.)
    near!(metrics, "gauge_aligned_H", Diagonal(old.E), O' * Diagonal(new.E) * O; atol=1e-5, rtol=0.)
    metrics["returned_states"] = length(old.E)
    metrics["basis_dimension"] = size(old.V, 1)
    metrics
end

function compare_measurements(old, new)
    metrics = Dict{String,Any}()
    # The measurement schema is intentionally explicit: silently skipping an
    # unrecognized or missing physical array cannot yield a pass.
    for key in (:N, :g, :a, :b, :source_l, :target_l, :source_sha, :target_sha, :basis_sha, :source_run_sha, :package_sha, :mode, :solver_seed, :solver_requested, :probe_indices)
        haskey(old, key) && haskey(new, key) || error("Missing physical identity $key")
        old[key] == new[key] || error("Physical identity mismatch $key")
    end
    for key in (:H_projected, :C2_projected, :overlaps, :image_gram)
        haskey(old, key) && haskey(new, key) || error("Missing physical measurement $key")
    end
    near!(metrics, "original_gauge_H", old.H_projected, new.H_projected)
    near!(metrics, "original_gauge_C2", old.C2_projected, new.C2_projected)
    length(old.overlaps) == length(new.overlaps) == 2 || error("Both generator candidates required")
    for i in 1:2
        near!(metrics, "original_gauge_KK_candidate_$i", old.overlaps[i], new.overlaps[i])
    end
    near!(metrics, "image_gram", old.image_gram, new.image_gram; atol=1e-8, rtol=1e-9)
    for key in (:source_E,:source_C2,:target_E,:target_C2)
        near!(metrics,string(key),old[key],new[key];atol=0.,rtol=0.)
    end
    for key in (:full_H_images,:full_C2_images)
        near!(metrics,string(key),old[key],new[key];atol=1e-9,rtol=1e-9)
    end
    length(old.full_KK_images)==length(new.full_KK_images)==2 || error("Both candidate full images required")
    for i in 1:2
        near!(metrics,"full_KK_images_$i",old.full_KK_images[i],new.full_KK_images[i];atol=1e-9,rtol=1e-9)
    end
    metrics
end

function main(args)
    length(args) == 3 || error("Usage: BASELINE_CASE OPTIMIZED_CASE OUTPUT.toml")
    before, after, out = abspath.(args)
    before != after || error("Self-comparison forbidden")
    ispath(out) && error("Preserve previous reviewer evidence")
    x,y=checked(joinpath(before,"measurements.ckpt")),checked(joinpath(after,"measurements.ckpt"))
    measurements = compare_measurements(x,y)
    full=x.mode=="full";x.mode in ("full","kernel") || error("Unknown benchmark mode")
    solver=Dict{String,Any}("verified"=>false,"reason"=>"explicit kernel-only benchmark")
    if full
        u,v=checked(joinpath(before,"solver.ckpt")),checked(joinpath(after,"solver.ckpt"))
        for (measurement,result) in ((x,u),(y,v)), key in (:N,:g,:a,:b,:source_sha,:target_sha,:basis_sha,:source_run_sha,:package_sha,:producer_code_sha,:producer_profile_sha,:solver_seed,:solver_requested)
            measurement[key]==result[key] || error("Solver belongs to a different case: $key")
        end
        solver=compare_solver(u,v);solver["verified"]=true
    end
    names=full ? ("measurements","solver") : ("measurements",)
    hashes = Dict(label => Dict(name => digest(joinpath(root, name * ".ckpt", "payload.jls")) for name in names)
                  for (label, root) in (("baseline", before), ("optimized", after)))
    report = Dict("status" => "numerical_benchmark_equivalence_pass", "baseline_case" => before, "optimized_case" => after,
        "measurements" => measurements, "solver" => solver, "input_payload_sha256" => hashes,
        "reviewer_sha256" => digest(@__FILE__),"mode"=>x.mode, "full_production_K2_Q_Hmix_OPE_validated" => false)
    mkpath(dirname(out))
    open(io -> TOML.print(io, report; sorted=true), out, "w")
    println("INDEPENDENT_BENCHMARK_EQUIVALENCE_PASS ", out)
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    main(ARGS)
end
