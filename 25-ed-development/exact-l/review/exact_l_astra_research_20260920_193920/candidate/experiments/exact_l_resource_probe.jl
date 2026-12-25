# One fixed physical sector; resource/backend evidence, not spectrum completeness.
using FuzzySphereCore, LinearAlgebra, Random, TOML, Serialization, SHA, Dates
import SO5DQCP
include(joinpath(@__DIR__, "raw_helpers.jl"))

probe_seconds(t) = (time_ns() - t) * 1e-9
function probe_safe(x)
    x isa Symbol && return string(x)
    x isa NamedTuple && return Dict(string(k) => probe_safe(v) for (k,v) in pairs(x) if v !== nothing)
    x isa AbstractDict && return Dict(string(k) => probe_safe(v) for (k,v) in x if v !== nothing)
    x isa Tuple && return [probe_safe(v) for v in x]
    x isa AbstractArray && return [probe_safe(v) for v in x]
    x
end
function probe_write(out, summary)
    path = joinpath(out, "summary.toml")
    open(io -> TOML.print(io, probe_safe(summary); sorted=true), path * ".tmp", "w")
    mv(path * ".tmp", path; force=true)
end

function probe_verify(states, U, full_h, full_c2)
    V = Matrix{eltype(states.V)}(undef, size(U,1), length(states.E))
    for j in axes(V,2)
        mul!(view(V,:,j), U, view(states.V,:,j))
    end
    # Full exact-L action, including leakage outside the compact character space.
    HV = apply(full_h, V)
    # SO5Casimir requires matching input/output scalar types for mul!.
    # Generic apply on real V promotes only its output to ComplexF64.
    CV = Matrix{ComplexF64}(undef, size(V))
    c2_input = Vector{ComplexF64}(undef, size(V,1))
    c2_action = FuzzySphereCore.action_workspace(full_c2)
    for j in axes(V,2)
        copyto!(c2_input, view(V,:,j))
        mul!(view(CV,:,j), c2_action, c2_input)
    end
    labels = round.(Int, states.C2)
    hr = [norm(view(HV,:,j) - states.E[j]*view(V,:,j)) for j in axes(V,2)]
    cr = [norm(view(CV,:,j) - labels[j]*view(V,:,j)) for j in axes(V,2)]
    gram = norm(V' * V - I)
    norms = [abs(norm(view(V,:,j))-1) for j in axes(V,2)]
    label_error = maximum(abs.(states.C2 .- labels))
    finite = all(isfinite,V) && all(isfinite,HV) && all(isfinite,CV) && all(isfinite,states.E)
    passed = finite && maximum(hr) <= 2e-7 && maximum(cr) <= 5e-7 &&
        gram <= 1e-8 && maximum(norms) <= 1e-8 && label_error <= 1e-8
    Dict("passed"=>passed, "full_dimension"=>size(V,1), "finite"=>finite,
        "full_H_absolute_residuals"=>hr, "full_C2_residuals"=>cr,
        "max_H_absolute_residual"=>maximum(hr), "max_C2_residual"=>maximum(cr),
        "gram_defect"=>gram, "max_norm_error"=>maximum(norms),
        "max_C2_label_error"=>label_error, "C2_labels"=>labels)
end

function probe_compare(a, b)
    energies_ok = length(a["energies"]) == length(b["energies"])
    delta = energies_ok ? maximum(abs.(a["energies"] .- b["energies"])) : Inf
    labels_ok = energies_ok
    if energies_ok
        # Compare label multiplicity inside energy clusters, not arbitrary degenerate ordering.
        first = 1
        while first <= length(a["energies"])
            last = first
            while last < length(a["energies"]) && a["energies"][last+1]-a["energies"][first] <= 1e-8
                last += 1
            end
            labels_ok &= sort(a["verification"]["C2_labels"][first:last]) ==
                         sort(b["verification"]["C2_labels"][first:last])
            first = last + 1
        end
    end
    Dict("passed"=>delta<=1e-8 && labels_ok, "max_energy_difference"=>delta,
         "energy_cluster_C2_multiplicities_match"=>labels_ok,
         "scope"=>"requested low-energy states only; no completeness or eigenvector-subspace certification")
end

function resource_probe(out)
    isdir(out) && !isempty(readdir(out)) && error("output directory must be empty: $out")
    mkpath(out)
    N = parse(Int,get(ENV,"EXACT_L_PROBE_N","6"))
    L = parse(Int,get(ENV,"EXACT_L_PROBE_L","0"))
    nev = parse(Int,get(ENV,"EXACT_L_PROBE_NEV","12"))
    reps = parse(Int,get(ENV,"EXACT_L_PROBE_REPETITIONS","3"))
    2<=N<=15 && L>=0 && nev>=1 && reps>=1 || error("invalid probe dimensions or repetitions")
    backend_text = get(ENV,"EXACT_L_PROBE_BACKENDS","block_ritz,krylovkit")
    backend_names = String.(strip.(split(backend_text, ','; keepempty=true)))
    backends = Symbol.(backend_names)
    cores = parse(Int,get(ENV,"SLURM_CPUS_PER_TASK",string(Threads.nthreads())))
    cores == Threads.nthreads() || error("Julia threads differ from allocated CPUs")
    BLAS.set_num_threads(1)
    theta = -0.8904
    chars = (;C=(-1)^L,X1=1,X2=1,X=1)
    started = time_ns()
    records = Dict{String,Any}[]
    summary = Dict{String,Any}("schema"=>"exact-l-resource-probe/v1", "status"=>"running",
        "N"=>N,"L"=>L,"q"=>[0,0],"theta"=>theta,"characters"=>chars,
        "requested_nev"=>nev,"repetitions"=>reps,"cores"=>cores,
        "backends"=>backend_names,
        "julia_threads"=>Threads.nthreads(),"blas_threads"=>BLAS.get_num_threads(),
        "julia_version"=>string(VERSION),"host"=>get(ENV,"HOSTNAME","unknown"),
        "job_id"=>get(ENV,"SLURM_JOB_ID","local"),"created_utc"=>string(now(UTC)),
        "driver_sha256"=>bytes2hex(sha256(read(@__FILE__))),
        "deployment_id"=>get(ENV,"N8_DEPLOYMENT_ID","not_set"),
        "source_manifest_sha256"=>get(ENV,"N8_SOURCE_MANIFEST_SHA256","not_set"),
        "runs"=>records,"physical_gate"=>false,
        "timing_scope"=>"warmup excluded from steady repetitions; build and full process measured separately; process RSS in measure.py telemetry",
        "acceptance"=>Dict("H_absolute"=>2e-7,"C2_full_action"=>5e-7,"Gram"=>1e-8,
            "C2_label"=>1e-8,"energy_difference"=>1e-8))
    probe_write(out,summary)
    try
        allowed_backends = (:block_ritz,:krylovkit,:primme)
        !isempty(backend_names) && all(name -> !isempty(name),backend_names) ||
            error("EXACT_L_PROBE_BACKENDS must be a non-empty comma-separated list")
        all(backend -> backend in allowed_backends,backends) ||
            error("EXACT_L_PROBE_BACKENDS contains an unsupported backend")
        length(unique(backends)) == length(backends) ||
            error("EXACT_L_PROBE_BACKENDS must not contain duplicates")
        expected = length(backends)*reps
        t=time_ns(); s=SO5DQCP.build_sector(N;two_L=2L,q1=0,q2=0)
        summary["sector_build_seconds"]=probe_seconds(t)
        t=time_ns(); U=SO5DQCP.compact_isometry(s;chars...)
        summary["isometry_seconds"]=probe_seconds(t)
        n=size(U,2); nev<=n || error("requested nev=$nev exceeds compact dimension=$n")
        summary["full_dimension"]=length(s); summary["compact_dimension"]=n
        t=time_ns()
        family=SO5DQCP.affine_family(s;compact=true,isometry=U,parallel=true,materialize_terms=false)
        H=at(family,theta)
        full_h=SO5DQCP.hamiltonian(s,theta;parallel=true)
        full_c2=SO5DQCP.so5_casimir(s;parallel=true)
        C2=IsometryAction(full_c2,U)
        summary["action_setup_seconds"]=probe_seconds(t)
        seeds=randn(MersenneTwister(314159),n,nev)
        summary["seed_sha256"]=bytes2hex(sha256(reinterpret(UInt8,vec(seeds))))
        request=(;method=:iterative,tol=1e-10,atol=1e-9,maxiter=1200,
            blocksize=max(nev+2,4),maxspace=max(128,8nev+32))
        summary["solver_request"]=request
        # Warm this action before the standalone probe; eigensolver warmups remain separate.
        x=copy(view(seeds,:,1)); y=similar(x)
        mul!(y,H,x)
        t=time_ns(); mul!(y,H,x)
        summary["single_action_probe_seconds"]=probe_seconds(t)
        summary["single_action_probe_norm"]=norm(y)
        probe_write(out,summary)
        for backend in backends
            # Warm each backend and validation path once; keep warmup evidence separate.
            for repetition in 0:reps
                t=time_ns(); GC.gc(); gc_wall=probe_seconds(t)
                row=Dict{String,Any}("backend"=>string(backend),"repetition"=>repetition,
                    "warmup"=>repetition==0,"pre_solve_gc_seconds"=>gc_wall,"status"=>"running")
                push!(records,row); probe_write(out,summary)
                try
                    t=time_ns()
                    raw=lowest_states(H;nev,backend,request...,
                        seed=copy(seeds),rng=MersenneTwister(42))
                    row["solve_seconds"]=probe_seconds(t)
                    row["solver_info"]=probe_safe(raw.info)
                    t=time_ns(); states=labelled(raw,C2,H;atol=1e-8)
                    row["label_seconds"]=probe_seconds(t)
                    t=time_ns(); row["verification"]=probe_verify(states,U,full_h,full_c2)
                    row["verification_seconds"]=probe_seconds(t)
                    row["energies"]=states.E
                    row["compact_relative_residuals"]=states.residuals
                    row["status"]=row["verification"]["passed"] ? "passed" : "failed"
                    file="$(backend)_$(repetition).jls"
                    t=time_ns()
                    open(io->serialize(io,(;N,L,theta,chars,backend,repetition,E=states.E,V=states.V,
                        C2=states.C2,verification=row["verification"])),joinpath(out,file*".tmp"),"w")
                    mv(joinpath(out,file*".tmp"),joinpath(out,file);force=false)
                    row["state_output_seconds"]=probe_seconds(t)
                    row["state_file"]=file
                catch err
                    row["status"]="failed"; row["error"]=sprint(showerror,err,catch_backtrace())
                end
                probe_write(out,summary)
                println((stage="probe",backend,repetition,status=row["status"])); flush(stdout)
                row["status"]=="passed" || break
            end
        end
        good=filter(r->r["status"]=="passed" && !r["warmup"],records)
        summary["expected_steady_records"] = expected
        summary["passed_steady_records"] = length(good)
        summary["passed_run_records"] = count(r->r["status"]=="passed",records)
        comparisons=Dict{String,Any}[]
        if length(good)==expected
            reference=first(good)
            for row in good
                push!(comparisons,merge(probe_compare(reference,row),Dict(
                    "backend"=>row["backend"],"repetition"=>row["repetition"])))
            end
        end
        summary["comparisons"]=comparisons
        summary["physical_gate"]=length(good)==expected && all(r->r["status"]=="passed",records) &&
            all(c->c["passed"],comparisons)
        summary["status"]=summary["physical_gate"] ? "passed" : "failed"
    catch err
        summary["status"]="failed"; summary["error"]=sprint(showerror,err,catch_backtrace())
    end
    summary["total_seconds"]=probe_seconds(started)
    probe_write(out,summary)
    summary["physical_gate"] ? 0 : 1
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==1 || error("usage: exact_l_resource_probe.jl OUTPUT_DIR")
    exit(resource_probe(abspath(ARGS[1])))
end
