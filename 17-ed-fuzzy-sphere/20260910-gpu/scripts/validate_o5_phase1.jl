#!/usr/bin/env julia

# Contract-bound Phase 1 O(5) CUDA validation.  Source adaptation attribution:
# o5_vector_scan.jl, o5_fitzpatrick_hotstart.jl, o5_fitzpatrick_eigencache.jl,
# and compare_fitzpatrick_n67_cache_subspaces.jl at the hashes frozen in the
# local contract.  This script never includes or writes into that source tree.

include(joinpath(@__DIR__, "O5Phase1Common.jl"))
using .O5Phase1Common
using LinearAlgebra, SparseArrays, SHA, FuzzifiED, CUDA, KrylovKit

const TOL = 1e-8

function _environment()
    extension = Base.get_extension(FuzzifiED, :FuzzifiEDCUDAExt)
    extension === nothing && error("FuzzifiEDCUDAExt is not loaded")
    extension_source = pathof(extension)
    krylov_source = joinpath(dirname(pathof(KrylovKit)), "eigsolve", "eigsolve.jl")
    Dict("versions" => O5Phase1Common.Phase0Common.package_versions(["FuzzifiED", "CUDA", "KrylovKit"]),
         "extensions" => O5Phase1Common.Phase0Common.extension_status(FuzzifiED), "cuda_versioninfo" => sprint(CUDA.versioninfo),
         "cuda_functional" => CUDA.functional(), "scalar_indexing_disabled" => true,
         "solver_source" => Dict("fuzzified_cuda_extension"=>Dict("path"=>extension_source,"sha256"=>sha256_file(extension_source)),
             "krylovkit_eigsolve"=>Dict("path"=>krylov_source,"sha256"=>sha256_file(krylov_source))),
         "provenance" => provenance())
end

function _basis_and_matrix_checks(cpu, gpu, dense)
    bc, bg, bd = active_basis_fingerprint(cpu.basis), active_basis_fingerprint(gpu.basis), active_basis_fingerprint(dense.basis)
    bc == bg == bd || error("independent configuration/active-basis builds differ")
    active_basis_exact_equal(cpu.basis,gpu.basis) && active_basis_exact_equal(cpu.basis,dense.basis) ||
        error("independently rebuilt active basis coordinates are not exactly equal")
    terms_sha256(cpu.hterms) == terms_sha256(gpu.hterms) == terms_sha256(dense.hterms) || error("independent Hamiltonian terms differ")
    A, B, C = SparseMatrixCSC(cpu.hmat), SparseMatrixCSC(gpu.hmat), SparseMatrixCSC(dense.hmat)
    A == B == C || error("independent Hamiltonian matrices differ")
    hash = sparse_matrix_sha256(A)
    hash == sparse_matrix_sha256(B) == sparse_matrix_sha256(C) || error("Hamiltonian matrix fingerprints differ")
    return A, bc, terms_sha256(cpu.hterms), hash
end

function _matvec_gate(A, spec)
    all(isfinite, A.nzval) || error("nonfinite sparse Hamiltonian")
    G = CUDA.CUSPARSE.CuSparseMatrixCSC(A)
    dim, maxerr = size(A, 2), 0.0
    for j in 1:dim
        x = zeros(Float64, dim); x[j] = 1.0
        cpu = A * x; gx = CUDA.CuArray(x); gpu = Array(G * gx); CUDA.synchronize()
        all(isfinite, gpu) || error("GPU H*x emitted nonfinite data")
        maxerr = max(maxerr, norm(cpu-gpu) / max(norm(cpu), 1.0))
    end
    maxerr <= 1e-12 || error("N=4 $(spec.tag) every-column CPU/GPU H*x error $maxerr > 1e-12")
    return maxerr
end

function run_n4()
    started, failures, metrics = utc_now(), String[], Any[]
    env = Dict{String,Any}()
    try
        require_contract(); CUDA.allowscalar(false); CUDA.functional() || error("CUDA is not functional")
        ENV["PHASE1_CUDA_VERSION"] = string(CUDA.runtime_version())
        env = _environment()
        for spec in COARSE_SECTORS
            cpu, gpu, dense = build_o5_sector(4, spec), build_o5_sector(4, spec), build_o5_sector(4, spec)
            A, basis, termhash, matrixhash = _basis_and_matrix_checks(cpu, gpu, dense)
            denseA = Matrix(SparseMatrixCSC(dense.hmat))
            A == sparse(denseA) || error("dense and SparseMatrixCSC disagree")
            preflight = conservative_memory_estimate(A, 1; vectors=4)
            memory_gate = phase1_memory_gate(preflight["conservative_total_bytes"]; external_used_bytes=parse(Int,get(ENV,"PHASE1_EXTERNAL_USED_BYTES","0")))
            err = _matvec_gate(A, spec)
            push!(metrics, Dict("sector"=>spec.tag, "dimension"=>size(A,1), "configuration_count"=>basis.configuration_count,
                "active_basis_structure_sha256"=>basis.structure_sha256, "hamiltonian_terms_sha256"=>termhash,
                "hamiltonian_matrix_sha256"=>matrixhash, "dense_sparse_equal"=>true, "memory_preflight"=>preflight,"memory_gate"=>memory_gate,"every_column_matvec_relative_error"=>err))
            GC.gc(); CUDA.reclaim(); CUDA.synchronize()
        end
    catch err
        push!(failures, sprint(showerror, err, catch_backtrace()))
    end
    phase1_component("N4"; started_utc=started, environment=env, metrics=Dict("sectors"=>metrics, "fp64_matvec_threshold"=>1e-12), failures=failures)
    isempty(failures) || error("N=4 Phase 1 validation failed")
end

function _relative_residuals(A, vals, V)
    [norm(A*view(V,:,i) - vals[i]*view(V,:,i)) / max(norm(A*view(V,:,i)), abs(vals[i]), 1.0) for i in eachindex(vals)]
end

function _verify_gpu_input(cpu, A, basis, termhash, matrixhash, gpu)
    gbasis = active_basis_fingerprint(gpu.basis)
    gbasis == basis || error("GPU input active-basis fingerprint differs from CPU")
    active_basis_exact_equal(cpu.basis, gpu.basis) || error("GPU input basis arrays differ bitwise from CPU")
    terms_sha256(gpu.hterms) == termhash || error("GPU input Hamiltonian term hash differs from CPU")
    G = SparseMatrixCSC(gpu.hmat)
    G == A && sparse_matrix_sha256(G) == matrixhash || error("GPU input Hamiltonian matrix differs from CPU")
    return gbasis
end

_seed_hash(seed) = bytes2hex(sha256(codeunits(string(seed))))
_vector_hash(v) = bytes2hex(sha256(reinterpret(UInt8, Vector{Float64}(v))))

function _gpu_solve(nm, spec, solverstates, ncv, init, seed, cpu, A, basis, termhash, matrixhash)
    CUDA.seed!(seed)
    gpu = build_o5_sector(nm, spec; observables=false)
    gbasis = _verify_gpu_input(cpu,A,basis,termhash,matrixhash,gpu)
    vals, states = init === nothing ? FuzzifiED.GetEigensystemCuda(gpu.hmat, solverstates; tol=TOL, ncv=ncv, disp_std=false) :
        FuzzifiED.GetEigensystemCuda(gpu.hmat, solverstates; tol=TOL, ncv=ncv, initvec=CUDA.CuArray(init), disp_std=false)
    CUDA.synchronize(); v, X = Float64.(real.(vals)), Array(states); finite_eigensystem!(v, X)
    length(v) >= solverstates || error("upstream GPU returned fewer than requested solver states")
    return v, X, gbasis, payload_sha256(v,X)
end

function _one_mode(nm, spec, published, solverstates, ncv, gpuinit, cpuinit, mode, memory_preflight)
    # CPU is always the same deterministic analytic reference, including the
    # upstream-default GPU mode. This isolates GPU initialization as intended.
    cpu = build_o5_sector(nm, spec)
    A = SparseMatrixCSC(cpu.hmat); basis = active_basis_fingerprint(cpu.basis)
    actual = validate_solver_request(requested=published, solver_states=solverstates, dim=size(A,1), ncv=ncv,
        tol=TOL, active_basis_sha256=basis.structure_sha256, require_oversolve=true)
    cvals, cvecs = safe_native_get_eigensystem(cpu.hmat, solverstates; tol=TOL, ncv=actual, initvec=cpuinit, disp_std=false)
    finite_eigensystem!(cvals, cvecs); cpu_payload = payload_sha256(cvals,cvecs); cp = complete_prefix(cvals, published)
    cidx = cp.indices; cvals, cvecs = cvals[cidx], cvecs[:,cidx]
    validated = cp.validated_state_count
    clevels, cpu_refinement = refine_eigensystem!(cvals,cvecs,cpu.hmat,cpu.l2mat,cpu.c2mat)
    cres = [x.h_residual for x in clevels]
    gpuvals, gpuvecs, gmetrics = Vector{Vector{Float64}}(), Matrix{Float64}[], Any[]
    termhash, matrixhash = terms_sha256(cpu.hterms), sparse_matrix_sha256(A)
    for repeat in 1:3
        seed = 0x0a510000 + repeat
        vals, vecs, gbasis, gpu_payload = _gpu_solve(nm,spec,solverstates,actual,gpuinit,seed,cpu,A,basis,termhash,matrixhash)
        returned = length(vals)
        gp = complete_prefix(vals, published)
        gp.validated_state_count == validated || error("CPU/GPU complete-prefix state counts differ")
        vals, vecs = vals[gp.indices], vecs[:,gp.indices]
        glevels, gpu_refinement = refine_eigensystem!(vals,vecs,cpu.hmat,cpu.l2mat,cpu.c2mat)
        gres = [x.h_residual for x in glevels]; limit = max(10 * maximum(cres), 1e-8)
        maximum(gres) <= limit || error("GPU residual exceeds CPU-relative threshold")
        O5Phase1Common.Phase0Common.orthogonality(vecs) <= 1e-10 || error("GPU orthogonality gate failed")
        O5Phase1Common.Phase0Common.eigenvalue_error(cvals, vals) <= 1e-8 || error("CPU/GPU eigenvalue gate failed")
        blocks = labelled_projector_comparison(clevels,glevels)
        push!(gpuvals, vals); push!(gpuvecs, vecs)
        identity = cache_identity(backend_id=gpu_backend_id, namespace="phase1/o5-vector-highest-weight-v1/gpu", N=nm, sector=spec.tag,
            basis=gbasis,term_sha=termhash,matrix_sha=matrixhash,requested=published,solver_states=solverstates,returned=returned,published=validated,ncv=actual,
            seed_identity=mode*"-gpu-repeat-"*string(repeat)*"-"*_seed_hash(seed),payload_sha256=gpu_payload)
        push!(gmetrics, Dict("repeat"=>repeat,"cuda_rng_seed"=>string(seed),"seed_sha256"=>_seed_hash(seed),"returned_states"=>returned,
            "payload_sha256"=>gpu_payload,"published_prefix_payload_sha256"=>payload_sha256(vals,vecs),"max_residual"=>maximum(gres),"orthogonality"=>O5Phase1Common.Phase0Common.orthogonality(vecs),
            "cutoff"=>Dict("comparison_state_limit"=>gp.comparison_state_limit,"validated_state_count"=>gp.validated_state_count,
                "cutoff_action"=>gp.cutoff_action,"excluded_cutoff_cluster"=>gp.excluded_cutoff_cluster),
            "refinement"=>gpu_refinement,"block_comparison"=>blocks,"cache_identity"=>identity))
        GC.gc(); CUDA.reclaim(); CUDA.synchronize()
    end
    repeats = O5Phase1Common.Phase0Common.repeat_metrics(gpuvals, gpuvecs)
    repeats["eigenvalue_spread"] <= 1e-10 || error("GPU repeat eigenvalue spread gate failed")
    repeats["projector_sine"] <= 1e-7 || error("GPU repeat projector gate failed")
    cpuidentity = cache_identity(backend_id=cpu_backend_id, namespace="phase1/o5-vector-highest-weight-v1/cpu", N=nm, sector=spec.tag,
        basis=basis,term_sha=termhash,matrix_sha=matrixhash,requested=published,solver_states=solverstates,returned=solverstates,published=validated,ncv=actual,
        seed_identity="explicit-analytic-cpu-"*_vector_hash(cpuinit),payload_sha256=cpu_payload)
    foreach(m -> reject_collision(cpuidentity,m["cache_identity"]),gmetrics)
    return Dict("sector"=>spec.tag,"dimension"=>size(A,1),"comparison_state_limit"=>published,"validated_complete_states"=>validated,"solver_states"=>solverstates,
        "effective_ncv"=>actual,"mode"=>mode,"memory_preflight"=>memory_preflight,"cpu_refinement"=>cpu_refinement,"cpu_max_residual"=>maximum(cres),"gpu_repeats"=>gmetrics,"repeat_metrics"=>repeats,
        "cache_identity"=>Dict("cpu"=>cpuidentity,"gpu_repeats"=>[m["cache_identity"] for m in gmetrics]),
        "cutoff"=>Dict("comparison_state_limit"=>cp.comparison_state_limit,"validated_state_count"=>cp.validated_state_count,
            "cutoff_action"=>cp.cutoff_action,"excluded_cutoff_cluster"=>cp.excluded_cutoff_cluster,"energy_cluster_tolerance"=>cp.energy_cluster_tolerance))
end

function _run_solve_batch(nm, specs; n7=false)
    started, failures, rows = utc_now(), String[], Any[]; env=Dict{String,Any}()
    label = n7 ? "N7" : "N6"
    try
        require_contract(); CUDA.allowscalar(false); CUDA.functional() || error("CUDA is not functional")
        ENV["PHASE1_CUDA_VERSION"] = string(CUDA.runtime_version())
        env = _environment(); external = parse(Int, get(ENV,"PHASE1_EXTERNAL_USED_BYTES","0"))
        for spec in specs
            probe = build_o5_sector(nm, spec; observables=false); dim=Int(probe.basis.dim)
            published = n7 ? 96 : min(spec.published, dim-2)
            solverstates = n7 ? 128 : min(published + 8, dim-2)
            solverstates > published || error("contract requires an explicit oversolve above published prefix")
            preflight = conservative_memory_estimate(SparseMatrixCSC(probe.hmat), solverstates)
            memory_gate = phase1_memory_gate(preflight["conservative_total_bytes"]; external_used_bytes=external)
            init = explicit_initvec(dim)
            for (mode, gpuinit) in (("explicit_analytic_initvec", init), ("upstream_default_initvec", nothing))
                try
                    row = _one_mode(nm,spec,published,solverstates,0,gpuinit,init,mode,Dict("estimate"=>preflight,"gate"=>memory_gate))
                    row["status"] = "computed_unvalidated"
                    push!(rows, row)
                catch err
                    failure = "sector=$(spec.tag), mode=$mode: " * sprint(showerror, err, catch_backtrace())
                    push!(failures, failure)
                    push!(rows, Dict("sector"=>spec.tag,"mode"=>mode,"status"=>"failed","failure"=>failure,
                        "dimension"=>dim,"comparison_state_limit"=>published,"solver_states"=>solverstates,
                        "effective_ncv"=>effective_ncv(0,solverstates,dim),"memory_preflight"=>Dict("estimate"=>preflight,"gate"=>memory_gate)))
                end
            end
            GC.gc(); CUDA.reclaim(); CUDA.synchronize()
        end
    catch err
        push!(failures, sprint(showerror, err, catch_backtrace()))
    end
    phase1_component(label; started_utc=started, environment=env, metrics=Dict("runs"=>rows,"eig_tol"=>TOL,
        "memory_limit_gib"=>7.2,"gpu_repeats_per_mode"=>3,"n7_solver_request"=>n7 ? 128 : nothing), failures=failures)
    isempty(failures) || error("$(label) Phase 1 validation failed")
end

run_n6() = _run_solve_batch(6, COARSE_SECTORS)
run_n7() = _run_solve_batch(7, (only(filter(s -> s.tag == "00m", COARSE_SECTORS)),); n7=true)

function main()
    batch = get(ENV, "PHASE1_BATCH", "all")
    batch in ("all","N4","N6","N7") || error("PHASE1_BATCH must be all, N4, N6, or N7")
    batch in ("all","N4") && run_n4()
    batch in ("all","N6") && run_n6()
    batch in ("all","N7") && run_n7()
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
