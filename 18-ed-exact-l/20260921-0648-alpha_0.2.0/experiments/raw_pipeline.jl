using FuzzySphereCore, LinearAlgebra, Serialization, TOML, Dates
import O5Vector, SO5DQCP
include("raw_helpers.jl")
include("raw_coordinates.jl")

const RAW_SECTORS = ("scalar", "descendant", "stress", "vector")

rawfile(c, parts...) = joinpath(c["output"], parts...)
rawtheta(c) = c["model"] == "o5" ? (U1=c["U1"], h1=c["h1"]) : c["V0"]

function save_raw(path, value)
    mkpath(dirname(path))
    serialize(path*".tmp", value)
    mv(path*".tmp", path; force=true)
end

function raw_manifest(c, name; fields...)
    data = Dict{String,Any}("complete"=>true,
        "scientific_config_sha256"=>c["scientific_config_sha256"],
        "model"=>c["model"], "N"=>c["N"], "stage"=>name,
        "finished"=>string(now()))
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
    BLAS.set_num_threads(get(c,"blas_threads",1))
    mkpath(c["output"])
    println((stage,item,event="start",N=c["N"],model=c["model"]));flush(stdout)
    if stage=="basis"
        save_raw(rawfile(c,"basis.jls"),raw_basis(c))
        result=raw_manifest(c,"basis";artifact="basis.jls")
    elseif stage=="sector"
        item in RAW_SECTORS || error("unknown raw sector: $item")
        result=raw_sector(c,item)
    elseif stage=="transition"
        item in ("generator","vector_insertion") || error("unknown raw transition: $item")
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
end

if abspath(PROGRAM_FILE)==@__FILE__
    run_raw_stage(ARGS[1],ARGS[2],length(ARGS)>2 ? ARGS[3] : "")
end
