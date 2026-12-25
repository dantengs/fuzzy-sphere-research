include(joinpath(@__DIR__,"..","o5_v0.0.6","common.jl"))

# Independent v007 channel-batch runner. No code or coupling identity is changed
# in the frozen v002/v004/v006 releases, and no LockedLanczos path is used.
const CACHE_SCHEMA=1

function scientific_sources()
    repo=normpath(joinpath(@__DIR__,".."));v6=joinpath(repo,"o5_v0.0.6")
    project=dirname(Base.active_project())
    files=[joinpath(v6,f) for f in ("common.jl","worker.jl","ope_worker.jl",
                                    "observables_222.jl","cached_rectangular.jl","serial_controller.py")]
    append!(files,[joinpath(repo,"o5_v0.0.4",f) for f in
                   ("basis_pruned.jl","threaded_action.jl","couplings.toml","coupling_audit.json")])
    append!(files,[joinpath(repo,"o5_v0.0.2",f) for f in
                   ("run_so3lver.jl","basis_222.jl","model_222.jl","prepared_action.jl")])
    append!(files,[joinpath(project,"Project.toml"),joinpath(project,"Manifest.toml"),@__FILE__])
    for (directory,_,names) in walkdir(joinpath(project,"vendor")),name in names
        (endswith(name,".jl") || name=="Project.toml") && push!(files,joinpath(directory,name))
    end
    all(isfile,files) || error("scientific source snapshot is incomplete")
    # libuv realpath can be denied for readable files in the Windows sandbox.
    # These frozen Windows paths are ordinary files; retain absolute normalized
    # spelling. Linux resolves symlinks to match pathlib.Path.resolve().
    Dict((Sys.iswindows() ? normpath(abspath(f)) : realpath(f))=>file_sha(f)
         for f in sort!(unique(files)))
end

function cache_identity(cfg,sources)
    text=join(["schema=$CACHE_SCHEMA","Julia=$(VERSION)","FuzzifiED=$(pkgversion(FuzzifiED))",
               "Float64;Ne=Norb;R2=Norb;C2vector=2",
               join([cfg[k] for k in ("n","L","q1","q2","p")],",")],"\n")
    text*=join(("\n"*p*"="*sources[p] for p in sort!(collect(keys(sources)))))
    bytes2hex(sha256(text))
end

function guarded_stage(f,r,name,out,cfg)
    result=stage6(f,r,name,out)
    guard=Float64(get(cfg,"assembly_guard_gib",320.))*2.0^30
    memory()["peak_rss_bytes"]<guard || error("stage-boundary RSS guard exceeded after $name")
    result
end

function exact_mode_key(amd,rank)
    amd===:Identity && return :Identity
    Tuple(Tuple(sort!(collect(O5Model222.coefficient_map(amd.get_comp(rank,m)));by=first))
          for m in -rank:2:rank)
end

function exact_segment_pool!(pool,spaces,cpd,native_threads)
    operators=Matrix{SegOperator}(undef,3,length(cpd))
    for (d,c) in enumerate(cpd),p in 1:3
        rank=c.ch[1,p]
        # Include CAR strings, not upstream's collision-prone coefficient sum.
        key=(objectid(spaces[p]),rank,Tuple(c.sec[:,p]),exact_mode_key(c.amd[p],rank))
        operators[p,d]=get!(pool,key) do
            BuildSegOperator(spaces[p],spaces[p],c.amd[p],rank,c.sec[:,p];num_th=native_threads)
        end
    end
    operators
end

function build_prepared_component(space,cpd,pool,cfg)
    sgop=exact_segment_pool!(pool,space.sgsp,cpd,Int(get(cfg,"native_threads",cfg["threads"])))
    op,diagnostics=build_cached_rectangular(space,cpd,sgop;
                         max_cache_entries=Int(get(cfg,"max_cache_entries",2_000_000)))
    prepared=prepare_action(op)
    x=normalize(randn(MersenneTwister(20261009),space.dim))
    reference=*(op,x;num_th=Int(get(cfg,"native_threads",cfg["threads"])))
    relative_error=norm(prepared*x-reference)/max(1,norm(reference))
    relative_error<1e-10 || error("prepared component differs from original operator")
    diagnostics["original_operator_action_error"]=relative_error
    diagnostics["prepared_reachable_bytes"]=Base.summarysize(prepared)
    return prepared,diagnostics
end

function geometry(cfg,sources,r,out)
    identity=cache_identity(cfg,sources)
    cache_dir=get(cfg,"cache_dir","")
    cache_file=isempty(cache_dir) ? "" : joinpath(abspath(cache_dir),identity*".jls")
    metadata_file=cache_file*".toml"
    if !isempty(cache_file) && (isfile(cache_file)||isfile(metadata_file))
        isfile(cache_file)&&isfile(metadata_file) || error("incomplete cache pair; preserved for inspection")
        meta=TOML.parsefile(metadata_file)
        meta["identity"]==identity && meta["source_sha256"]==sources || error("cache identity differs")
        meta["artifact_sha256"]==file_sha(cache_file) || error("geometry cache hash differs")
        bundle=guarded_stage(r,"load_geometry_cache",out,cfg) do;deserialize(cache_file);end
        bundle.identity==identity || error("serialized cache identity differs")
        r["assembly"]=meta["assembly"]
        r["cache"]=Dict("hit"=>true,"identity"=>identity,"path"=>cache_file,"bytes"=>filesize(cache_file))
    else
        segments=guarded_stage(r,"basis",out,cfg) do
            build_pruned_segments(cfg["n"];L=cfg["L"],q1=cfg["q1"],q2=cfg["q2"],
                  parity=cfg["p"],num_th=Int(get(cfg,"native_threads",cfg["threads"])))
        end
        space=build_pruned_space(segments)
        model=guarded_stage(r,"component_model",out,cfg) do;build_model(cfg["n"]);end
        c2=guarded_stage(r,"casimir_model",out,cfg) do;build_casimir(cfg["n"]);end
        pool=Dict{Any,SegOperator}();prepared=Any[];assembly=Dict{String,Any}()
        for (name,cpd) in zip(("D","G","F","C2"),(model.density,model.gradient,model.field,c2.couplings))
            action,diag=guarded_stage(r,"prepare_"*name,out,cfg) do
                build_prepared_component(space,cpd,pool,cfg)
            end
            push!(prepared,action);assembly[name]=diag
            GC.gc()
        end
        bundle=(;identity,space,prepared=Tuple(prepared))
        r["assembly"]=assembly
        r["cache"]=Dict("hit"=>false,"identity"=>identity,"path"=>cache_file,
                        "retained_geometry_summarysize_bytes"=>Base.summarysize(bundle))
        # Drop unused composite geometry and unused segment blocks before I/O.
        model=nothing;c2=nothing;pool=nothing;segments=nothing;GC.gc()
        if !isempty(cache_file)
            mkpath(dirname(cache_file))
            guarded_stage(r,"save_geometry_cache",out,cfg) do
                digest=save_state(cache_file,bundle)
                save_atomic(metadata_file,Dict("identity"=>identity,"source_sha256"=>sources,
                    "artifact_sha256"=>digest,"bytes"=>filesize(cache_file),"assembly"=>assembly,
                    "schema"=>CACHE_SCHEMA,"julia_version"=>string(VERSION)))
            end
            r["cache"]["bytes"]=filesize(cache_file)
        end
    end
    d=bundle.space.dim
    haskey(cfg,"expected_dimension") && d!=cfg["expected_dimension"] &&
        error("independent integer dimension differs: $d != $(cfg["expected_dimension"])")
    length(bundle.prepared)==4 || error("cache misses an operator component")
    all(size(a)==(d,d) for a in bundle.prepared) || error("cache operator dimension mismatch")
    workers=Int(get(cfg,"workers",cfg["threads"]))
    actions=Tuple(workers==1 ? a : thread_action(a;workers) for a in bundle.prepared)
    r["dimension"]=d
    r["action_bundle_reachable_bytes"]=Base.summarysize((bundle,actions))
    r["state_identity_across_batches_unverified"]=isempty(cache_dir)
    return bundle,actions
end

mutable struct AffineHamiltonian{A}
    actions::A
    U1::Float64
    h1::Float64
    temporary::Vector{Float64}
end
function LinearAlgebra.mul!(y::AbstractVector{Float64},a::AffineHamiltonian,x::AbstractVector{Float64})
    mul!(y,a.actions[1],x)
    mul!(a.temporary,a.actions[2],x)
    @. y=y-a.U1*a.temporary
    mul!(a.temporary,a.actions[3],x)
    @. y=y+a.h1*a.temporary
    y
end
(a::AffineHamiltonian)(x)=mul!(similar(x),a,x)

function dense_matrix(action,d)
    matrix=Matrix{Float64}(undef,d,d);x=zeros(d)
    for j in 1:d
        x[j]=1;mul!(view(matrix,:,j),action,x);x[j]=0
    end
    matrix
end

function dense_projection(bundle,cfg)
    d=bundle.space.dim
    c=dense_matrix(bundle.prepared[4],d)
    norm(c-c')/max(1,norm(c))<1e-10 || error("dense C2 is not Hermitian")
    f=eigen(Symmetric((c+c')/2))
    ids=findall(v->abs(v-cfg["c2"])<1e-7,f.values)
    length(ids)>=cfg["count"] || error("target C2 multiplicity too small")
    p=f.vectors[:,ids]
    norm(c*p-cfg["c2"]*p)<1e-7 || error("dense C2 projector residual")
    reduced=Matrix{Float64}[];full_components=Matrix{Float64}[];leaks=Float64[]
    for action in bundle.prepared[1:3]
        matrix=dense_matrix(action,d)
        norm(matrix-matrix')/max(1,norm(matrix))<1e-10 || error("component is not Hermitian")
        small=p'*matrix*p
        leak=norm(matrix*p-p*small)/max(1,norm(matrix*p))
        leak<1e-9 || error("target C2 space is not invariant under a component")
        push!(reduced,small);push!(leaks,leak)
        vacuum_channel(cfg) && push!(full_components,matrix)
    end
    return (;p,reduced,leaks,full_components)
end

vacuum_channel(cfg)=cfg["L"]==0 && cfg["q1"]==0 && cfg["q2"]==0 &&
    cfg["p"]==0 && cfg["c2"]==0 && cfg["count"]==2

function direct_certificate(A,C,V,energies,c2)
    hv=hcat((A(Vector(v)) for v in eachcol(V))...)
    cv=hcat((C*Vector(v) for v in eachcol(V))...)
    hr=[norm(hv[:,i]-energies[i]*V[:,i]) for i in eachindex(energies)]
    cr=[norm(cv[:,i]-c2*V[:,i]) for i in eachindex(energies)]
    orth=norm(V'*V-I)
    maximum(hr)<1e-8 && maximum(cr)<1e-6 && orth<1e-8 || error("original H/C2 certificate failed")
    return (hr=maximum(hr),cr=maximum(cr),orth=orth,
            rayleigh_error=maximum(abs(dot(V[:,i],hv[:,i])-energies[i]) for i in eachindex(energies)))
end

function dense_point(projection,A,C,cfg)
    small=projection.reduced[1]-A.U1*projection.reduced[2]+A.h1*projection.reduced[3]
    f=eigen(Symmetric((small+small')/2));count=cfg["count"]
    if count<length(f.values) && abs(f.values[count+1]-f.values[count])<1e-7
        error("requested target states split a degenerate cluster")
    end
    v=projection.p*f.vectors[:,1:count];energies=f.values[1:count]
    cert=direct_certificate(A,C,v,energies,cfg["c2"])
    neutral_ground_error=0.0
    if vacuum_channel(cfg)
        full=projection.full_components[1]-A.U1*projection.full_components[2]+A.h1*projection.full_components[3]
        neutral_ground_error=abs(eigmin(Symmetric((full+full')/2))-energies[1])
        neutral_ground_error<1e-8 || error("selected singlet is not the neutral block ground state")
    end
    row=Dict{String,Any}("energies"=>energies,"method"=>"dense_exact_irrep",
        "max_H_residual"=>cert.hr,"max_C2_residual"=>cert.cr,"orthogonality"=>cert.orth,
        "independent_energy_error"=>cert.rayleigh_error,
        "span_min_singular_value"=>minimum(svdvals(v'*v)),
        "certificate_scope"=>"complete dense C2/irrep eigensystem plus original-action residuals",
        "solver_attempts"=>Any[],"target_irrep_dimension"=>size(projection.p,2))
    row["neutral_ground_state_checked"]=vacuum_channel(cfg)
    row["neutral_ground_state_energy_error"]=neutral_ground_error
    return row,v
end

function block_run(A,C,d,k,width,ncv,seed,cfg)
    rng=MersenneTwister(seed)
    initial=KrylovKit.Block([randn(rng,d) for _ in 1:min(width,d)])
    algorithm=KrylovKit.BlockLanczos(tol=Float64(get(cfg,"tolerance",1e-10)),
                krylovdim=min(d,ncv),maxiter=Int(get(cfg,"maxiter",1000)),verbosity=0)
    started=time_ns()
    es,vs,info=KrylovKit.eigsolve(A,initial,k,:SR,algorithm)
    info.converged>=k || error("BlockLanczos did not converge requested window")
    order=sortperm(es);es=es[order];v=hcat(vs... )[:,order]
    hv=hcat((A(Vector(x)) for x in eachcol(v))...)
    cv=hcat((C*Vector(x) for x in eachcol(v))...)
    cvalues=zeros(length(es))
    for ids in energy_clusters(es;tol=Float64(get(cfg,"cluster_tolerance",1e-7)))
        projected=v[:,ids]'*cv[:,ids]
        norm(projected-projected')<1e-7 || error("projected C2 is not Hermitian")
        eig=eigen(Hermitian((projected+projected')/2))
        v[:,ids]=v[:,ids]*eig.vectors;hv[:,ids]=hv[:,ids]*eig.vectors;cv[:,ids]=cv[:,ids]*eig.vectors
        cvalues[ids]=eig.values
    end
    es=[real(dot(v[:,i],hv[:,i])) for i in eachindex(es)]
    order=sortperm(es);es=es[order];v=v[:,order];hv=hv[:,order];cv=cv[:,order];cvalues=cvalues[order]
    hr=[norm(hv[:,i]-es[i]*v[:,i]) for i in eachindex(es)]
    cr=[norm(cv[:,i]-cvalues[i]*v[:,i]) for i in eachindex(es)]
    groups=energy_clusters(es;tol=Float64(get(cfg,"cluster_tolerance",1e-7)))
    cut=length(es)==d ? d : first(last(groups))-1
    orth=norm(v'*v-I)
    diag=Dict("requested"=>k,"returned"=>length(es),"converged"=>info.converged,
        "blocksize"=>width,"ncv"=>min(d,ncv),"seed"=>seed,"numops"=>info.numops,
        "seconds"=>(time_ns()-started)/1e9,"closed_window"=>cut,"orthogonality"=>orth,
        "energies"=>es,"C2"=>cvalues,"H_residuals"=>hr,"C2_residuals"=>cr)
    return (;es,v,cvalues,hr,cr,cut,orth,diag)
end

function selected_indices(run,cfg)
    count=cfg["count"];c2=cfg["c2"]
    ids=findall(i->abs(run.cvalues[i]-c2)<1e-6 && run.cr[i]<1e-6,1:run.cut)
    length(ids)>=count || error("closed window lacks target states")
    selected=ids[1:count];last_energy=run.es[last(selected)]
    lower=findall(e->e<=last_energy+1e-7,run.es)
    last(lower)<=run.cut || error("selected target meets the open last energy cluster")
    maximum(run.hr[lower])<1e-8 && maximum(run.cr[lower])<1e-6 && run.orth<1e-8 ||
        error("a lower cluster fails H/C2/orthogonality certification")
    allowed=unique([(a*(a+3)+b*(b+1))/2 for a in 0:cfg["n"] for b in 0:a if a+b<=cfg["n"]])
    all(minimum(abs.(allowed.-run.cvalues[i]))<1e-5 for i in lower) || error("invalid lower Casimir label")
    vacuum_channel(cfg) && first(selected)!=1 && error("selected singlet is not the neutral block ground state")
    if count<length(ids) && abs(run.es[ids[count+1]]-last_energy)<1e-7
        error("target selection splits a degenerate cluster")
    end
    selected
end

function certify_lower_clusters(first,second,threshold,cfg)
    tol=Float64(get(cfg,"cluster_tolerance",1e-7))
    left=[g for g in energy_clusters(first.es;tol) if first.es[Base.first(g)]<=threshold+tol]
    right=[g for g in energy_clusters(second.es;tol) if second.es[Base.first(g)]<=threshold+tol]
    length(left)==length(right) || error("independent lower cluster counts differ")
    spans=Float64[];errors=Float64[];rows=Any[]
    for (a,b) in zip(left,right)
        last(a)<=first.cut && last(b)<=second.cut || error("a lower energy cluster is open")
        length(a)==length(b) || error("independent lower cluster multiplicities differ")
        e=maximum(abs.(first.es[a]-second.es[b]))
        c=maximum(abs.(sort(first.cvalues[a])-sort(second.cvalues[b])))
        s=minimum(svdvals(first.v[:,a]'*second.v[:,b]))
        e<1e-8 && c<1e-6 && s>1-1e-7 || error("independent complete lower cluster differs")
        push!(spans,s);push!(errors,e)
        push!(rows,Dict("first_indices"=>collect(a),"second_indices"=>collect(b),
            "multiplicity"=>length(a),"C2_labels"=>sort(first.cvalues[a]),
            "energy_error"=>e,"C2_error"=>c,"span_min_singular_value"=>s))
    end
    return minimum(spans),maximum(errors),rows
end

function block_point(A,C,d,cfg,point_index)
    attempts=Any[]
    for k in (8,16,32)
        attempt=Dict{String,Any}("window"=>k)
        try
            first=block_run(A,C,d,k,16,max(128,8k),20261009+point_index,cfg)
            attempt["first"]=first.diag
            i=selected_indices(first,cfg)
            second=block_run(A,C,d,k,24,max(192,10k),20271009+point_index,cfg)
            attempt["second"]=second.diag
            j=selected_indices(second,cfg)
            stable=min(first.cut,second.cut,k)
            window_error=maximum(abs.(first.es[1:stable]-second.es[1:stable]))
            target_error=maximum(abs.(first.es[i]-second.es[j]))
            span=minimum(svdvals(first.v[:,i]'*second.v[:,j]))
            lower_span,lower_error,lower_rows=certify_lower_clusters(first,second,
                max(maximum(first.es[i]),maximum(second.es[j])),cfg)
            target_error<1e-8 && span>1-1e-7 || error("independent target block/subspace disagree")
            attempt["status"]="accepted";push!(attempts,attempt)
            row=Dict{String,Any}("energies"=>first.es[i],"method"=>"dual_block_certified",
                "max_H_residual"=>maximum(first.hr[i]),"max_C2_residual"=>maximum(first.cr[i]),
                "orthogonality"=>max(first.orth,second.orth),"independent_energy_error"=>max(lower_error,target_error),
                "span_min_singular_value"=>span,"solver_attempts"=>attempts,
                "lower_cluster_span_min"=>lower_span,"lower_clusters"=>lower_rows,
                "raw_common_window_count"=>stable,"raw_common_window_energy_difference"=>window_error,
                "neutral_ground_state_checked"=>vacuum_channel(cfg),
                "certificate_scope"=>"two independent block windows; no full-spectrum completeness theorem")
            return row,first.v[:,i]
        catch exc
            (exc isa OutOfMemoryError || exc isa InterruptException) && rethrow()
            attempt["status"]="not_certified";attempt["error"]=sprint(showerror,exc);push!(attempts,attempt)
        end
    end
    error("no certified target window through k=32: "*repr(attempts))
end

function frame_directory(cfg,identity)
    cache=get(cfg,"cache_dir","")
    isempty(cache) && return ""
    signature=bytes2hex(sha256(identity*";C2=$(cfg["c2"]);count=$(cfg["count"])"))
    joinpath(abspath(cache),"frames",signature)
end

function identity_check_and_save(cfg,identity,point,row,V,previous)
    directory=frame_directory(cfg,identity)
    candidates=Any[]
    if !isempty(directory) && isdir(directory)
        for name in readdir(directory;join=true)
            endswith(name,".toml") || continue
            meta=TOML.parsefile(name)
            meta["identity"]==identity || error("selected-state identity mismatch")
            push!(candidates,meta)
        end
    elseif previous!==nothing
        push!(candidates,previous)
    end
    check=Dict{String,Any}("across_batches_verified"=>!isempty(directory),"reference_exists"=>!isempty(candidates))
    if !isempty(candidates)
        distance(c)=((point["U1"]-c["U1"])/.01)^2+((point["h1"]-c["h1"])/.005)^2
        reference=candidates[argmin(distance.(candidates))]
        if haskey(reference,"artifact")
            file_sha(reference["artifact"])==reference["artifact_sha256"] || error("selected-state frame hash differs")
            state=deserialize(reference["artifact"])
            state.identity==identity || error("selected-state frame source mismatch")
            refV=state.V
        else
            refV=reference["V"]
        end
        size(refV)==size(V) || error("selected-state frame dimensions differ")
        overlaps=abs.(diag(refV'*V));span=minimum(svdvals(refV'*V))
        merge!(check,Dict("reference_id"=>reference["id"],"reference_U1"=>reference["U1"],
            "reference_h1"=>reference["h1"],"state_abs_overlaps"=>overlaps,"span_min"=>span))
        minimum(overlaps)>=.9 && span>=.9 || error("nearest-point target identity ambiguous: "*repr(check))
    end
    row["previous_point_overlap"]=check
    if !isempty(directory)
        mkpath(directory)
        key=bytes2hex(sha256(string(reinterpret(UInt64,Float64(point["U1"])),":",
                                   reinterpret(UInt64,Float64(point["h1"])))))
        path=joinpath(directory,key*".jls");meta_path=path*".toml"
        if isfile(path)||isfile(meta_path)
            isfile(path)&&isfile(meta_path) || error("incomplete selected-state cache pair")
            meta=TOML.parsefile(meta_path)
            file_sha(path)==meta["artifact_sha256"] || error("existing selected frame hash differs")
        else
            digest=save_state(path,(;identity,U1=point["U1"],h1=point["h1"],
                c2=cfg["c2"],count=cfg["count"],E=row["energies"],V=copy(V)))
            save_atomic(meta_path,Dict("identity"=>identity,"id"=>point["id"],"U1"=>point["U1"],
                "h1"=>point["h1"],"artifact"=>abspath(path),"artifact_sha256"=>digest,"bytes"=>filesize(path)))
        end
        row["selected_frame_artifact"]=abspath(path)
    end
    Dict{String,Any}("id"=>point["id"],"U1"=>point["U1"],"h1"=>point["h1"],"V"=>copy(V))
end

function run_worker(config_path,out)
    isfile(out) && error("refusing to overwrite existing batch receipt: $out")
    cfg=TOML.parsefile(config_path)
    all(haskey(cfg,k) for k in ("n","L","q1","q2","p","c2","count","threads","points")) || error("missing channel config")
    3<=cfg["n"]<=10 && cfg["L"]>=0 && cfg["p"] in (0,1) && cfg["count"]>=1 || error("invalid physical config")
    1<=cfg["threads"]<=Threads.nthreads() || error("invalid thread count")
    1<=length(cfg["points"])<=9 || error("batch must contain 1..9 points")
    limit=Int(get(cfg,"dense_limit",2500));0<=limit<=2500 || error("dense_limit exceeds tested cap")
    for point in cfg["points"]
        all(haskey(point,k) for k in ("id","U1","h1")) || error("point identity incomplete")
        all(isfinite,(point["U1"],point["h1"])) || error("nonfinite coupling")
    end
    FuzzifiED.ElementType=Float64;FuzzifiED.SilentStd=true;FuzzifiED.ObsMomIncr=true
    FuzzifiED.NumThreads=Int(get(cfg,"native_threads",cfg["threads"]));BLAS.set_num_threads(1)
    sources=scientific_sources();start=time_ns()
    r=Dict{String,Any}("version"=>"o5_v0.0.7","status"=>"running","config"=>cfg,
        "source_sha256"=>sources,"stages"=>Dict{String,Any}(),"points"=>Any[],
        "process_cpu_start_seconds"=>cpu_seconds(),"baseline_memory"=>memory(),
        "julia_version"=>string(VERSION),"fuzzified_version"=>string(pkgversion(FuzzifiED)),
        "scope"=>"one N and one channel; no cross-N objective or common-coupling constraint")
    try
        save_atomic(out,r)
        bundle,actions=geometry(cfg,sources,r,out)
        d=bundle.space.dim
        projection=if d<=limit
            guarded_stage(r,"dense_exact_projection",out,cfg) do
                dense_projection(bundle,cfg)
            end
        else
            nothing
        end
        GC.gc()
        if projection!==nothing
            r["dense_projection"]=Dict("full_dimension"=>d,"target_dimension"=>size(projection.p,2),
                                        "component_invariance_errors"=>projection.leaks)
        end
        previous=nothing
        for (index,point) in enumerate(cfg["points"])
            A=AffineHamiltonian(actions,Float64(point["U1"]),Float64(point["h1"]),zeros(d))
            row,V=guarded_stage(r,"point_"*string(point["id"]),out,cfg) do
                projection===nothing ? block_point(A,actions[4],d,cfg,index) : dense_point(projection,A,actions[4],cfg)
            end
            merge!(row,Dict("id"=>point["id"],"U1"=>point["U1"],"h1"=>point["h1"]))
            previous=identity_check_and_save(cfg,bundle.identity,point,row,V,previous)
            row["status"]="accepted";push!(r["points"],row);save_atomic(out,r)
        end
        scientific_sources()==sources || error("scientific source changed while worker was running")
        r["status"]="complete"
    catch exc
        r["status"]="failed";r["error"]=sprint(showerror,exc);rethrow()
    finally
        finish!(r,out,start)
    end
    r
end

if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==2 || error("usage: worker.jl config.toml out.toml")
    run_worker(ARGS[1],ARGS[2])
end
