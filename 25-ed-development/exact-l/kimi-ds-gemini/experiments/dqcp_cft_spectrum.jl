module DQCPCFTSpectrum

using LinearAlgebra, Random, TOML, Serialization
using FuzzySphereCore, SO5DQCP

const CLUSTER_TOL=1e-8
const C2_TOL=5e-7
const GRAM_TOL=1e-8
const SPECTRUM_COLUMNS=("task_L","branch_id","N","theta","q1","q2","state_index",
    "energy","C2","H_residual","C2_residual","H_relative_residual","C","X1","X2","X")
const STATUS_COLUMNS=("branch_id","status","requested","published","reason",
    "dimension","available_count","guard_count","dimension_exhausted")

csvcell(x)=begin
    s=string(x)
    occursin(r"[,\"\r\n]",s) ? "\""*replace(s,"\""=>"\"\"")*"\"" : s
end
csvrow(io,row)=println(io,join(csvcell.(row),','))
function write_summary(path,summary)
    temp=path*".tmp"
    open(io->TOML.print(io,summary;sorted=true),temp,"w")
    mv(temp,path;force=true)
end
positive_int(x,name)=x isa Integer && !(x isa Bool) && x>0 ? Int(x) :
    throw(ArgumentError("$name must be a positive integer"))
function finite_positive(x,name)
    x isa Real && !(x isa Bool) && isfinite(x) && x>0 ||
        throw(ArgumentError("$name must be finite and positive"))
    Float64(x)
end
function integer(x,name)
    x isa Integer && !(x isa Bool) || throw(ArgumentError("$name must be an integer"))
    Int(x)
end
function solver_config(task)
    s=get(task,"solver",Dict{String,Any}())
    backend=Symbol(get(s,"backend","block_ritz"))
    backend in (:block_ritz,:krylovkit) || throw(ArgumentError("unknown solver backend $backend"))
    save_vectors=get(s,"save_vectors",false)
    save_vectors isa Bool || throw(ArgumentError("save_vectors must be boolean"))
    (;backend,tol=finite_positive(get(s,"tol",1e-10),"tol"),
      atol=finite_positive(get(s,"atol",1e-9),"atol"),
      maxiter=positive_int(get(s,"maxiter",1200),"maxiter"),
      max_states=positive_int(get(s,"max_states",160),"max_states"),
      blocksize=haskey(s,"blocksize") ? positive_int(s["blocksize"],"blocksize") : nothing,
      maxspace=positive_int(get(s,"maxspace",128),"maxspace"),save_vectors)
end
function characters(branch)
    !haskey(branch,"characters") && return nothing
    chars=branch["characters"]
    chars isa AbstractDict || throw(ArgumentError("characters must be a table"))
    isempty(chars) && return nothing
    all(k->k in ("C","X1","X2","X"),keys(chars)) ||
        throw(ArgumentError("unknown character name"))
    for (name,value) in chars
        value isa Integer && !(value isa Bool) && value in (-1,1) ||
            throw(ArgumentError("character $name must be +1 or -1"))
    end
    haskey(chars,"X1") && branch["q1"]!=0 && throw(ArgumentError("X1 requires q1=0"))
    haskey(chars,"X2") && branch["q2"]!=0 && throw(ArgumentError("X2 requires q2=0"))
    haskey(chars,"X") && branch["q1"]!=branch["q2"] && throw(ArgumentError("X requires q1=q2"))
    # Missing characters deliberately disable that projection, including C.
    (;C=get(chars,"C",nothing),X1=get(chars,"X1",nothing),
      X2=get(chars,"X2",nothing),X=get(chars,"X",nothing))
end
function cluster_stop(E,requested)
    stop=min(requested,length(E))
    while 0<stop<length(E) && abs(E[stop+1]-E[stop])<=CLUSTER_TOL
        stop+=1
    end
    stop
end

function stage(name;kwargs...)
    println((stage=name,kwargs...)); flush(stdout)
end
function lift_column!(x,U,v)
    isnothing(U) ? copyto!(x,v) : mul!(x,U,v)
    x
end

# Real H Ritz vectors and the real isometry remain real. C2 and its rotations
# always retain complex phases: the existing real C2 mul! is never used.
# Full B/C2B exist for only one complete energy cluster, with single-column
# H/residual scratch. Compact Ritz vectors plus small rotations reconstruct V.
function labelled_full(raw,sector,U,H;force_complex=false)
    FuzzySphereCore.MemoryGovernance.with_workspace_arena() do
        plan=SO5DQCP.so5_casimir(sector;parallel=true)
        streamed=isdefined(SO5DQCP,:so5_casimir_apply_streamed!)
        C2=streamed ? nothing : action_workspace(plan)
        T=force_complex ? ComplexF64 : eltype(raw.V)
        count=length(raw.E); n=length(sector)
        E=zeros(count); C=zeros(count); hr=zeros(count); cr=zeros(count); relative=zeros(count)
        rotations=Any[]; gram_squared=0.0
        x=zeros(ComplexF64,n); hx=similar(x); cx=similar(x); cy=similar(x)
        first=1
        while first<=count
            last=first
            while last<count && abs(raw.E[last+1]-raw.E[last])<=CLUSTER_TOL
                last+=1
            end
            ids=first:last; width=length(ids)
            B=Matrix{T}(undef,n,width); CB=Matrix{ComplexF64}(undef,n,width)
            for (localj,j) in enumerate(ids)
                lift_column!(view(B,:,localj),U,view(raw.V,:,j))
            end
            if streamed
                SO5DQCP.so5_casimir_apply_streamed!(CB,plan,B;purge_terms=true)
            else
                for j in 1:width
                    copyto!(cx,view(B,:,j)); mul!(view(CB,:,j),C2,cx)
                end
            end
            # Full-space Gram including cross-cluster overlaps. Subsequent
            # unitary rotations preserve its Frobenius defect.
            G=B'*B
            for j in 1:width, i in 1:width
                gram_squared+=abs2(G[i,j]-(i==j))
            end
            for j in 1:first-1
                lift_column!(x,U,view(raw.V,:,j))
                for i in 1:width
                    gram_squared+=2abs2(dot(view(B,:,i),x))
                end
            end
            F=eigen(Hermitian(B'*CB)); Q=F.vectors
            projected_H=zeros(ComplexF64,width,width)
            for j in 1:width
                copyto!(x,view(B,:,j)); mul!(hx,H,x)
                for i in 1:width
                    projected_H[i,j]=dot(view(B,:,i),hx)
                end
            end
            j=1
            while j<=width
                k=j
                while k<width && abs(F.values[k+1]-F.values[j])<=CLUSTER_TOL
                    k+=1
                end
                W=Q[:,j:k]
                Q[:,j:k]=W*eigen(Hermitian(W'*projected_H*W)).vectors
                j=k+1
            end
            for (localj,j) in enumerate(ids)
                mul!(x,B,view(Q,:,localj)); mul!(hx,H,x)
                mul!(cy,CB,view(Q,:,localj))
                E[j]=real(dot(x,hx)); C[j]=real(dot(x,cy)); hnorm=norm(hx)
                for i in eachindex(x)
                    hx[i]-=E[j]*x[i]; cy[i]-=C[j]*x[i]
                end
                hr[j]=norm(hx); cr[j]=norm(cy)
                relative[j]=hr[j]/max(hnorm,abs(E[j]),1.0)
            end
            push!(rotations,(ids=ids,Q=Q))
            B=nothing; CB=nothing
            first=last+1
        end
        order=sortperm(E); gram=sqrt(gram_squared)
        all(isfinite,E) && all(isfinite,C) && all(isfinite,hr) && all(isfinite,cr) &&
            isfinite(gram) || error("nonfinite full-action verification")
        (;E=E[order],C=C[order],H_residual=hr[order],C2_residual=cr[order],
          relative=relative[order],gram,raw,rotations,order,U,full_dimension=n)
    end
end
function saved_compact_column!(v,saved,index)
    j=saved.published_order[index]
    r=only(filter(r->j in r.ids,saved.rotations))
    mul!(v,view(saved.ritz_vectors,:,r.ids),view(r.Q,:,j-first(r.ids)+1))
    v
end

function solve_branch(branch,sector,H,config)
    requested=positive_int(branch["states"],"states")
    chars=characters(branch)
    U=isnothing(chars) ? nothing : SO5DQCP.compact_isometry(sector;chars...)
    dimension=isnothing(U) ? length(sector) : U.compact_dimension
    dimension==0 && return (;status="empty",reason="empty character-projected space",
        requested,published=0,dimension,available_count=0,guard_count=0,
        dimension_exhausted=true,data=nothing,chars,solver_methods=String[])
    operator=isnothing(U) ? H : SO5DQCP.CompactAction(H,U)
    cap=min(dimension,config.max_states)
    k=min(cap,max(requested+2,4)); seed=nothing
    methods=String[]
    while true
        kwargs=(;nev=k,tol=config.tol,atol=config.atol,maxiter=config.maxiter,
            blocksize=isnothing(config.blocksize) ? max(k+2,4) : config.blocksize,
            maxspace=config.maxspace,seed,rng=MersenneTwister(42))
        started=time_ns(); stage("solve_start";branch=branch["id"],nev=k,dimension)
        raw=config.backend==:block_ritz ? lowest_states(operator;kwargs...) :
            lowest_states(operator;kwargs...,backend=:krylovkit)
        stage("solve_done";branch=branch["id"],seconds=(time_ns()-started)*1e-9)
        push!(methods,string(get(raw.info,:method,:unknown)))
        stop=cluster_stop(raw.E,requested)
        if k<cap && length(raw.E)-stop<2 && k<dimension
            seed=raw; k=min(cap,max(k+2,2k)); continue
        end
        seed=nothing
        GC.gc(true) # One phase boundary: release completed Krylov scratch before C2.
        started=time_ns(); stage("C2_start";branch=branch["id"],states=length(raw.E))
        data=labelled_full(raw,sector,U,H)
        stage("C2_done";branch=branch["id"],seconds=(time_ns()-started)*1e-9)
        stop=cluster_stop(data.E,requested)
        guards=length(data.E)-stop
        complete=length(data.E)==dimension
        if !complete && guards<2 && k<cap
            data=nothing
            seed=raw; k=min(cap,max(k+2,2k)); continue
        end
        data.gram<=GRAM_TOL || error("Gram defect $(data.gram) exceeds $GRAM_TOL")
        maximum(data.H_residual)<=config.atol && maximum(data.relative)<=config.tol ||
            error("full Hamiltonian residual exceeds requested tol/atol")
        maximum(view(data.C2_residual,1:stop))<=C2_TOL ||
            error("published full Casimir action residual exceeds $C2_TOL")
        status=complete && requested>dimension ? "dimension_exhausted" :
            ((complete || guards>=2) ? "passed" : "insufficient")
        reason=status=="dimension_exhausted" ? "requested exceeds full branch dimension" :
            status=="insufficient" ? "max_states reached without two guards beyond boundary cluster" :
            complete ? "full branch basis verified" : "guarded window; completeness remains heuristic"
        return (;status,reason,requested,published=stop,dimension,available_count=length(data.E),
            guard_count=guards,dimension_exhausted=complete,data,chars,solver_methods=methods)
    end
end

function run_task(task_path,output)
    task=TOML.parsefile(task_path)
    N=positive_int(task["N"],"N"); 2<=N<=15 || throw(ArgumentError("N must be in 2:15"))
    L=integer(task["L"],"L"); L>=0 || throw(ArgumentError("L must be nonnegative"))
    theta=Float64(task["theta"]); isfinite(theta) || throw(ArgumentError("theta must be finite"))
    config=solver_config(task)
    branches=task["branches"]
    branches isa AbstractVector && !isempty(branches) || throw(ArgumentError("branches must be nonempty"))
    ids=String[String(b["id"]) for b in branches]
    length(unique(ids))==length(ids) || throw(ArgumentError("branch ids must be unique"))
    all(id->occursin(r"^[A-Za-z0-9_-]+$",id),ids) || throw(ArgumentError("unsafe branch id"))
    mkpath(output)
    any(isfile(joinpath(output,f)) for f in ("spectrum.csv","branch_status.csv","summary.toml")) &&
        throw(ArgumentError("output already contains results; use a fresh directory"))
    open(io->csvrow(io,SPECTRUM_COLUMNS),joinpath(output,"spectrum.csv"),"w")
    open(io->csvrow(io,STATUS_COLUMNS),joinpath(output,"branch_status.csv"),"w")
    summary=Dict{String,Any}("N"=>N,"L"=>L,"theta"=>theta,"status"=>"running",
        "backend"=>string(config.backend),"requested_branches"=>length(branches),
        "completed_branches"=>0,"branches"=>Dict{String,Any}[],
        "physics_scope"=>"weight-sector exact-L spectrum; no primary or unique SO5 irrep identification",
        "energy_cluster_tol"=>CLUSTER_TOL,"C2_full_residual_tol"=>C2_TOL,"gram_tol"=>GRAM_TOL,
        "H_relative_tol"=>config.tol,"H_absolute_tol"=>config.atol,
        "save_vectors"=>config.save_vectors,"vector_format_version"=>2,
        "maxspace"=>config.maxspace,"blocksize"=>isnothing(config.blocksize) ? "automatic" : config.blocksize,
        "sector_build_count"=>0)
    write_summary(joinpath(output,"summary.toml"),summary)
    groups=Dict{Tuple{Int,Int},Vector{Any}}()
    for b in branches
        q=(integer(b["q1"],"q1"),integer(b["q2"],"q2"))
        push!(get!(groups,q,Any[]),b)
    end
    unsupported=config.backend==:krylovkit && !isdefined(FuzzySphereCore,:_lowest_states_krylovkit)
    for q in sort(collect(keys(groups)))
        sector=nothing; H=nothing; preparation_failure=nothing; empty=false
        if !unsupported
            try
                started=time_ns(); stage("build_sector_start";N,L,q)
                sector=SO5DQCP.build_sector(N;two_L=2L,q1=q[1],q2=q[2])
                stage("build_sector_done";dimension=length(sector),seconds=(time_ns()-started)*1e-9)
                summary["sector_build_count"]+=1
                started=time_ns()
                H=SO5DQCP.hamiltonian(sector,theta;parallel=true)
                stage("hamiltonian_done";seconds=(time_ns()-started)*1e-9)
            catch err
                preparation_failure=sprint(showerror,err)
                empty=err isa ArgumentError && occursin("empty sector",lowercase(preparation_failure))
            end
        end
        for b in groups[q]
            started=time_ns(); id=String(b["id"])
            result=try
                requested=positive_int(b["states"],"states")
                characters(b) # Reject unknown/invalid characters even for empty q sectors.
                if unsupported || !isnothing(preparation_failure)
                    (;status=unsupported ? "unsupported" : empty ? "empty" : "failed",
                      reason=unsupported ? "KrylovKit backend is not integrated in this Core; no fallback used" : preparation_failure,
                      requested,published=0,dimension=0,available_count=0,guard_count=0,
                      dimension_exhausted=empty,data=nothing,chars=nothing,solver_methods=String[])
                else
                    solve_branch(b,sector,H,config)
                end
            catch err
                (;status="failed",reason=sprint(showerror,err),requested=get(b,"states",0),
                  published=0,dimension=isnothing(sector) ? 0 : length(sector),available_count=0,
                  guard_count=0,dimension_exhausted=false,data=nothing,chars=nothing,solver_methods=String[])
            end
            if !isnothing(result.data)
                d=result.data
                cv=isnothing(result.chars) ? ("","","","") :
                    Tuple(isnothing(v) ? "" : v for v in values(result.chars))
                open(joinpath(output,"spectrum.csv"),"a") do io
                    for j in 1:result.published
                        csvrow(io,(L,id,N,theta,q...,j,d.E[j],d.C[j],d.H_residual[j],
                            d.C2_residual[j],d.relative[j],cv...))
                    end
                end
                if config.save_vectors
                    serialize(joinpath(output,id*"_vectors.jls"),
                        (;N,L,theta,q,branch_id=id,characters=result.chars,
                          format_version=2,E=d.E[1:result.published],C2=d.C[1:result.published],
                          ritz_vectors=d.raw.V,rotations=d.rotations,
                          published_order=d.order[1:result.published],isometry=d.U,
                          full_dimension=d.full_dimension,
                          basis=isnothing(d.U) ? "full exact-L weight sector" : "compact exact-L character sector",
                          reconstruction="j=published_order[state]; r=rotation whose ids contain j; compact_v=ritz_vectors[:,r.ids]*r.Q[:,j-first(r.ids)+1]; full_v=isnothing(isometry) ? compact_v : isometry*compact_v"))
                end
            end
            open(joinpath(output,"branch_status.csv"),"a") do io
                csvrow(io,(id,result.status,result.requested,result.published,result.reason,
                    result.dimension,result.available_count,result.guard_count,result.dimension_exhausted))
            end
            record=Dict{String,Any}("branch_id"=>id,"q1"=>q[1],"q2"=>q[2],
                "status"=>result.status,"reason"=>result.reason,"requested"=>result.requested,
                "published"=>result.published,"dimension"=>result.dimension,
                "available_count"=>result.available_count,"guard_count"=>result.guard_count,
                "dimension_exhausted"=>result.dimension_exhausted,"solver_methods"=>result.solver_methods,
                "wall_seconds"=>(time_ns()-started)*1e-9)
            push!(summary["branches"],record); summary["completed_branches"]+=1
            write_summary(joinpath(output,"summary.toml"),summary)
            println((branch_id=id,status=result.status,published=result.published,reason=result.reason))
            flush(stdout)
            # Release the lifted verification vectors before the next H solve.
            result=nothing; d=nothing
        end
    end
    statuses=[r["status"] for r in summary["branches"]]
    summary["status"]=unsupported ? "failed" : all(==("passed"),statuses) ? "passed" :
        any(s->s in ("failed","unsupported","insufficient"),statuses) ? "incomplete" : "completed_with_limits"
    write_summary(joinpath(output,"summary.toml"),summary)
    summary
end

function main(args=ARGS)
    length(args)==2 || error("usage: julia --project experiments/dqcp_cft_spectrum.jl TASK_TOML OUTPUT_DIR")
    result=run_task(args[1],args[2])
    result["status"] in ("passed","completed_with_limits") ? 0 : 1
end
end

if abspath(PROGRAM_FILE)==@__FILE__
    exit(DQCPCFTSpectrum.main())
end
