using FuzzySphereCore, LinearAlgebra, Serialization, TOML, Dates
import O5Vector, SO5DQCP
include("raw_helpers.jl")
include("raw_coordinates.jl")

const RAW_SECTORS = ("scalar", "descendant", "stress", "vector")
const RAW_STAGE_WORKER_BUDGET = 1
const RAW_STAGE_PREFETCH_ENABLED = false

rawfile(c, parts...) = joinpath(c["output"], parts...)
rawtheta(c) = c["model"] == "o5" ? (U1=c["U1"], h1=c["h1"]) : c["V0"]

function raw_stage_kind(name)
    name == "basis" && return "basis"
    name == "collect" && return "collect"
    startswith(name, "sector_") && return "sector"
    startswith(name, "transition_") && return "transition"
    throw(ArgumentError("unknown raw manifest stage: $name"))
end

function raw_memory_request_bytes(request)
    value = uppercase(strip(string(request)))
    value == "0" && return nothing
    matched = match(r"^([1-9][0-9]*)([KMGTPE]?)(?:B)?$", value)
    isnothing(matched) && throw(ArgumentError("unsupported Slurm memory request: $value"))
    factor = get(Dict("" => 1, "K" => 1024, "M" => 1024^2, "G" => 1024^3,
                      "T" => 1024^4, "P" => 1024^5, "E" => 1024^6), matched.captures[2], 0)
    bytes = try
        Base.Checked.checked_mul(parse(Int, matched.captures[1]), factor)
    catch
        throw(ArgumentError("Slurm memory request overflows byte budget: $value"))
    end
    bytes
end

function raw_assert_env_budget(name, planned::Integer)
    value = strip(get(ENV, name, ""))
    isempty(value) && return nothing
    parsed = tryparse(Int, value)
    isnothing(parsed) && throw(ArgumentError("$name must be an integer budget"))
    parsed == planned || throw(ArgumentError("$name=$parsed differs from planned $planned"))
    nothing
end

function raw_memory_env_bytes(name)
    value = strip(get(ENV, name, ""))
    isempty(value) && return nothing
    mebibytes = tryparse(Int, value)
    isnothing(mebibytes) && throw(ArgumentError("$name must be an integer MiB value"))
    mebibytes <= 0 && return nothing
    try
        Base.Checked.checked_mul(mebibytes, 1024^2)
    catch
        throw(ArgumentError("$name overflows the runtime memory budget"))
    end
end

"""Fail closed unless the Slurm memory request and granted limit are both known."""
function raw_memory_admission(memory_request::AbstractString, requested_bytes,
                              allocation_bytes; slurm_job_id=get(ENV, "SLURM_JOB_ID", ""))
    isempty(strip(slurm_job_id)) &&
        throw(ArgumentError("raw stages require a Slurm job allocation with a verifiable memory limit"))
    isnothing(allocation_bytes) &&
        throw(ArgumentError("Slurm did not report SLURM_MEM_PER_NODE; refusing an unbudgeted raw stage"))
    allocation_bytes isa Integer && allocation_bytes > 0 ||
        throw(ArgumentError("Slurm memory allocation must be a positive byte limit"))

    request = uppercase(strip(memory_request))
    if request == "0"
        return (; memory_budget_bytes=Int(allocation_bytes), memory_budget_known=true,
                 memory_source="SLURM_MEM_PER_NODE_full_node_limit")
    end
    request == "UNKNOWN" &&
        throw(ArgumentError("raw stage requires an explicit memory request; 'unknown' is not admissible"))
    requested_bytes isa Integer && requested_bytes > 0 ||
        throw(ArgumentError("raw stage memory request could not be resolved to a positive byte budget"))
    requested_bytes <= allocation_bytes ||
        throw(ArgumentError("planned memory request $(requested_bytes) exceeds Slurm allocation $(allocation_bytes)"))

    return (; memory_budget_bytes=Int(min(requested_bytes, allocation_bytes)),
             memory_budget_known=true,
             memory_source="configured_request_and_SLURM_MEM_PER_NODE")
end

function raw_stage_resource_contract(c, stage; set_blas=false)
    stage in ("basis", "sector", "transition", "collect") ||
        throw(ArgumentError("unknown raw stage: $stage"))
    workers = Int(get(c, "stage_workers", RAW_STAGE_WORKER_BUDGET))
    workers == RAW_STAGE_WORKER_BUDGET ||
        throw(ArgumentError("raw_pipeline currently admits one stage worker per process"))
    prefetch = Bool(get(c, "prefetch_enabled", RAW_STAGE_PREFETCH_ENABLED))
    prefetch == RAW_STAGE_PREFETCH_ENABLED ||
        throw(ArgumentError("raw_pipeline prefetch is disabled until next-task memory claims are reliable"))
    raw_assert_env_budget("RAW_STAGE_WORKERS", workers)
    raw_assert_env_budget("RAW_STAGE_PREFETCH", prefetch ? 1 : 0)

    cpu_key = stage * "_cpu_budget"
    julia_key = stage * "_julia_threads"
    blas_key = stage * "_blas_threads"
    mem_key = stage * "_memory_request"
    configured_julia = Int(get(c, julia_key, get(c, "julia_threads", Threads.nthreads())))
    configured_blas = Int(get(c, blas_key, get(c, "blas_threads", BLAS.get_num_threads())))
    cpu_budget = Int(get(c, cpu_key, get(c, "cpu_budget", configured_julia)))
    raw_assert_env_budget("RAW_STAGE_CPU_BUDGET", cpu_budget)
    raw_assert_env_budget("RAW_STAGE_JULIA_THREADS", configured_julia)
    raw_assert_env_budget("RAW_STAGE_BLAS_THREADS", configured_blas)
    cpu_budget > 0 || throw(ArgumentError("stage CPU budget must be positive"))
    configured_julia > 0 && configured_blas > 0 ||
        throw(ArgumentError("Julia and BLAS thread budgets must be positive"))
    thread_pressure = try
        Base.Checked.checked_mul(configured_julia, configured_blas)
    catch err
        err isa OverflowError || rethrow()
        throw(ArgumentError("Julia/BLAS thread budget overflows the CPU budget"))
    end
    thread_pressure <= cpu_budget ||
        throw(ArgumentError("Julia/BLAS thread product exceeds the stage CPU budget"))

    slurm_cpus = get(ENV, "SLURM_CPUS_PER_TASK", "")
    cpu_source = isempty(slurm_cpus) ? "config_or_local_default" : "SLURM_CPUS_PER_TASK"
    actual_cpu_budget = isempty(slurm_cpus) ? cpu_budget :
        something(tryparse(Int, slurm_cpus), 0)
    actual_cpu_budget == cpu_budget ||
        throw(ArgumentError("SLURM_CPUS_PER_TASK=$actual_cpu_budget differs from planned $cpu_budget"))

    julia_actual = Threads.nthreads()
    julia_actual == configured_julia ||
        throw(ArgumentError("Julia has $julia_actual threads; stage plan requires $configured_julia"))
    set_blas && BLAS.set_num_threads(configured_blas)
    blas_actual = BLAS.get_num_threads()
    blas_actual == configured_blas ||
        throw(ArgumentError("BLAS has $blas_actual threads; stage plan requires $configured_blas"))

    memory_request = string(get(c, mem_key, get(c, "memory_request", "unknown")))
    requested_bytes = memory_request == "unknown" ? nothing :
        raw_memory_request_bytes(memory_request)
    slurm_bytes = raw_memory_env_bytes("SLURM_MEM_PER_NODE")
    memory = raw_memory_admission(memory_request, requested_bytes, slurm_bytes)
    (; stage, workers, prefetch_enabled=prefetch, cpu_budget, cpu_source,
       julia_threads=configured_julia, julia_threads_actual=julia_actual,
       blas_threads=configured_blas, blas_threads_actual=blas_actual,
       memory_request, memory_request_bytes=isnothing(requested_bytes) ? 0 : requested_bytes,
       memory_request_bytes_known=!isnothing(requested_bytes),
       memory_budget_bytes=memory.memory_budget_bytes,
       memory_budget_known=memory.memory_budget_known, memory_source=memory.memory_source)
end

function raw_stage_temp_paths(c, stage, item="")
    outputs = String[]
    manifest = if stage == "basis"
        push!(outputs, rawfile(c, "basis.jls"))
        "basis"
    elseif stage == "sector"
        item in RAW_SECTORS || throw(ArgumentError("unknown raw sector: $item"))
        append!(outputs, [rawfile(c, "sectors", item * suffix) for suffix in
                          ("_coordinates.jls", "_partial.jls", ".jls")])
        "sector_" * item
    elseif stage == "transition"
        item in ("generator", "vector_insertion") ||
            throw(ArgumentError("unknown raw transition: $item"))
        push!(outputs, rawfile(c, "transitions", item * ".jls"))
        "transition_" * item
    elseif stage == "collect"
        "collect"
    else
        throw(ArgumentError("unknown raw stage: $stage"))
    end
    append!(outputs, [rawfile(c, "manifests", manifest * ".toml")])
    [path * ".tmp" for path in outputs]
end

"""Remove abandoned stage-owned `.tmp` files; durable outputs/checkpoints stay owned by consumers."""
function cleanup_raw_stage_temps!(c, stage, item="")
    for path in raw_stage_temp_paths(c, stage, item)
        isfile(path) || continue
        try
            rm(path; force=true)
        catch err
            println(stderr, "stage-owned temporary cleanup failed: $path: ",
                    sprint(showerror, err))
        end
    end
    nothing
end

function save_raw(path, value)
    mkpath(dirname(path))
    serialize(path*".tmp", value)
    mv(path*".tmp", path; force=true)
end

function raw_manifest(c, name; fields...)
    stage = raw_stage_kind(name)
    contract = raw_stage_resource_contract(c, stage)
    data = Dict{String,Any}("complete"=>true,
        "scientific_config_sha256"=>c["scientific_config_sha256"],
        "model"=>c["model"], "N"=>c["N"], "stage"=>name,
        "finished"=>string(now()),
        "stage_worker_budget"=>contract.workers,
        "julia_thread_budget"=>contract.julia_threads,
        "julia_threads_actual"=>contract.julia_threads_actual,
        "blas_thread_budget"=>contract.blas_threads,
        "blas_threads_actual"=>contract.blas_threads_actual,
        "cpu_budget"=>contract.cpu_budget,
        "cpu_budget_source"=>contract.cpu_source,
        "memory_request"=>contract.memory_request,
        "memory_request_bytes"=>contract.memory_request_bytes,
        "memory_request_bytes_known"=>contract.memory_request_bytes_known,
        "memory_budget_bytes"=>contract.memory_budget_bytes,
        "memory_budget_known"=>contract.memory_budget_known,
        "memory_budget_source"=>contract.memory_source,
        "prefetch_enabled"=>contract.prefetch_enabled)
    for (k,v) in fields; data[string(k)]=v; end
    path=rawfile(c,"manifests",name*".toml"); mkpath(dirname(path))
    open(io->TOML.print(io,data;sorted=true),path*".tmp","w")
    mv(path*".tmp",path;force=true)
    data
end

"""Retain ALL solved vectors, with a separately marked, cluster-closed window.

The optional gap is measured from this sector's own lowest energy, not from a
global vacuum or an imposed Delta_T. A state budget stops with a saved partial
spectrum, never with a false window-complete declaration.
"""
function raw_window(H, c; resume=nothing, on_solved=identity)
    n=size(H,1); limit=min(n,c["max_states"])
    nmin=min(n,c["min_states"]); guard=c["guard"]
    requested=isnothing(resume) ? min(limit,max(c["initial_nev"],nmin+guard)) : length(resume.states.E)
    history=isnothing(resume) ? Int[] : copy(resume.requested_history)
    seed=nothing
    while true
        if isnothing(resume)
            s=lowest_states(H;nev=requested,tol=c["tol"],atol=c["atol"],seed,
                maxiter=get(c,"maxiter",1200),maxspace=max(128,8requested+32))
            push!(history,requested)
        else
            s=resume.states
            resume=nothing
        end
        stop=min(nmin,length(s.E))
        cutoff=stop>0 ? s.E[stop] : -Inf
        if haskey(c,"energy_gap")
            cutoff=max(cutoff,s.E[1]+c["energy_gap"])
            stop=searchsortedlast(s.E,cutoff)
        end
        while 0<stop<length(s.E) && abs(s.E[stop+1]-s.E[stop])<=5e-7
            stop+=1
        end
        closed=length(s.E)>=nmin && (requested==n || length(s.E)-stop>=guard)
        result=(;states=s,published_indices=collect(1:stop),window_cutoff=cutoff,
            window_closed=closed,guard_states=length(s.E)-stop,
            solved_states=length(s.E),requested_history=copy(history))
        on_solved(result)
        closed && return result
        requested>=limit && error("raw window needs more states; saved partial spectrum, increase max_states=$limit")
        seed=s
        requested=min(limit,max(requested+guard,2requested))
    end
end

function raw_sector(c, name)
    seed=deserialize(rawfile(c,"basis.jls"))
    p=raw_prepare(c,name,seed)
    theta=rawtheta(c); H=at(p.family,theta)
    save_raw(rawfile(c,"sectors",name*"_coordinates.jls"),raw_coordinates(p,c["model"]))
    partial=rawfile(c,"sectors",name*"_partial.jls")
    previous=isfile(partial) ? deserialize(partial) : nothing
    if previous!==nothing
        previous.scientific_config_sha256==c["scientific_config_sha256"] ||
            error("partial spectrum belongs to another physical configuration")
    end
    window=raw_window(H,c;resume=previous,on_solved=x->save_raw(partial,
        merge(x,(scientific_config_sha256=c["scientific_config_sha256"],))))
    states=labelled(window.states,p.observables.C2,H)
    maximum(states.info.absolute_residuals[window.published_indices];init=0.)<=c["atol"] ||
        error("labelled H residual exceeds physical tolerance in $name")
    maximum(states.residuals[window.published_indices];init=0.)<=c["tol"] ||
        error("labelled relative H residual exceeds requested tolerance in $name")
    maximum(states.C2_residuals[window.published_indices];init=0.)<2e-5 ||
        error("unresolved Casimir multiplicity in $name; partial vectors retained")
    # Labelling can reorder within a near-degenerate energy cluster. The published
    # boundary is cluster-closed, so its prefix remains the same physical space.
    save_raw(rawfile(c,"sectors",name*".jls"),(;states,
        published_indices=window.published_indices,window_cutoff=window.window_cutoff,
        window_closed=true,guard_states=window.guard_states,
        requested_history=window.requested_history,model=c["model"],N=c["N"],theta,
        scientific_config_sha256=c["scientific_config_sha256"]))
    raw_manifest(c,"sector_"*name;dimension=size(H,1),
        published_states=length(window.published_indices),solved_states=length(states.E),
        guard_states=window.guard_states,window_cutoff=window.window_cutoff,
        max_H_residual=maximum(states.info.absolute_residuals[window.published_indices];init=0.),
        max_C2_residual=maximum(states.C2_residuals[window.published_indices];init=0.),
        max_saved_C2_residual=maximum(states.C2_residuals;init=0.),
        requested_history=window.requested_history,
        energies=states.E,C2=states.C2,
        coordinates="sectors/$(name)_coordinates.jls",spectrum="sectors/$name.jls")
end

function raw_transition(c, name)
    target=name=="generator" ? "descendant" : "vector"
    seed=deserialize(rawfile(c,"basis.jls"))
    source=raw_restore(c,deserialize(rawfile(c,"sectors","scalar_coordinates.jls")),seed)
    dest=raw_restore(c,deserialize(rawfile(c,"sectors",target*"_coordinates.jls")),seed)
    ss=deserialize(rawfile(c,"sectors","scalar.jls"))
    ts=deserialize(rawfile(c,"sectors",target*".jls"))
    for spectrum in (ss,ts)
        spectrum.window_closed && spectrum.scientific_config_sha256==c["scientific_config_sha256"] ||
            error("transition input is not a closed spectrum of this physical configuration")
    end
    matrices=Matrix[]
    names=name=="generator" ?
        (c["model"]=="o5" ? ["density_squared","vector_laplacian","field"] : ["density_squared","pair_squared"]) :
        ["vector_insertion"]
    # Retain raw candidate matrix elements for ALL saved eigenvectors, including
    # guards. Calibration, lowering masks, fitted coefficients and KK are absent.
    if name=="generator"
        for O in physical_candidates(c["model"],source,dest)
            push!(matrices,matrix_elements(O,ss.states,ts.states))
        end
    else
        O=vector_insertion(c["model"],source,dest)
        push!(matrices,matrix_elements(O,ss.states,ts.states))
    end
    save_raw(rawfile(c,"transitions",name*".jls"),(;names,matrices,
        source="scalar",target,source_energies=ss.states.E,target_energies=ts.states.E,
        source_indices=ss.published_indices,target_indices=ts.published_indices,
        scientific_config_sha256=c["scientific_config_sha256"],
        convention="target bra by source ket; complex phases preserved; uncalibrated, no lowering mask or KK projection"))
    raw_manifest(c,"transition_"*name;source="scalar",target,candidates=names,
        rows=length(ts.states.E),columns=length(ss.states.E),
        artifact="transitions/$name.jls")
end

function run_raw_stage(config, stage, item="")
    c=TOML.parsefile(config)
    raw_stage_temp_paths(c,stage,item) # Validate ownership before creating or deleting files.
    try
        contract=raw_stage_resource_contract(c,stage;set_blas=true)
        mkpath(c["output"])
        cleanup_raw_stage_temps!(c,stage,item)
        println((stage,item,event="start",N=c["N"],model=c["model"],
            stage_workers=contract.workers,cpu_budget=contract.cpu_budget,
            cpu_budget_source=contract.cpu_source,julia_threads=contract.julia_threads,
            blas_threads=contract.blas_threads,
            memory_request_bytes=contract.memory_request_bytes,
            memory_request_bytes_known=contract.memory_request_bytes_known,
            memory_budget_bytes=contract.memory_budget_bytes,
            memory_budget_known=contract.memory_budget_known,
            memory_budget_source=contract.memory_source,
            prefetch_enabled=contract.prefetch_enabled));flush(stdout)
        if stage=="basis"
            save_raw(rawfile(c,"basis.jls"),raw_basis(c))
            result=raw_manifest(c,"basis";artifact="basis.jls")
        elseif stage=="sector"
            result=raw_sector(c,item)
        elseif stage=="transition"
            result=raw_transition(c,item)
        elseif stage=="collect"
            required=vcat(["basis"],["sector_"*k for k in RAW_SECTORS],
                ["transition_generator","transition_vector_insertion"])
            for key in required
                m=TOML.parsefile(rawfile(c,"manifests",key*".toml"))
                m["complete"] && m["scientific_config_sha256"]==c["scientific_config_sha256"] ||
                    error("raw stage not complete for this physical configuration: $key")
            end
            result=raw_manifest(c,"collect";completed_stages=required,
                scope="Four configured exact-L low-energy sectors and uncalibrated generator/vector matrix elements, not the entire Hilbert spectrum. KK, fitting and OPE analysis are separate postprocessing.")
        else
            error("unknown raw stage: $stage")
        end
        println((stage,item,event="complete"));flush(stdout)
        result
    catch err
        println(stderr,(stage,item,event="failed",error=sprint(showerror,err)));flush(stderr)
        rethrow()
    finally
        cleanup_raw_stage_temps!(c,stage,item)
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    run_raw_stage(ARGS[1],ARGS[2],length(ARGS)>2 ? ARGS[3] : "")
end
