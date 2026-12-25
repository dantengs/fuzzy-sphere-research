# Persistent role worker: immutable selected-vector cache and TOML file RPC.
using FuzzifiED,FuzzifiED.SO3lver,KrylovKit,LinearAlgebra,Random,Serialization,SHA,TOML,UUIDs
const OPT_PACKAGE="673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1"
const OPT_COMP="93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600"
const BASE_PACKAGE="5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b"
const BASE_WINDOWS="9d78d91a60aa3efc53cd3ce53a1827e73a8931b267d9f07e7dcc511cf4542f0f"
const SEG_SHA="a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6"
const REPAIR_SHA="7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad"
const MODEL_SHA="502f3144ae48f393e72f7afdf48a29a26433b03ebed0f6e83de26cb6e7f0f6eb"
const TARGETS=((name="ground",sa=0,sb=0,l=0,c2=0.),(name="current",sa=0,sb=1,l=1,c2=3.),(name="stress",sa=0,sb=0,l=2,c2=0.))
const SCHEMA="zhou-sector-rpc-v1"
const N12_RUN="7dc58101afb93de0a1ccc87d8fc01e6def1c81b4deaf2240c951a7a0a46c6b90"
const N12_BASIS="470e0d7418e3238d1fdf23ee01f778a1617bf2890d32f6980e555aa792d1f777"
sha(p)=open(io->bytes2hex(sha256(io)),p)
function tree_sha(root)
    files=String[]
    for (d,_,ns) in walkdir(root);append!(files,(joinpath(d,n) for n in ns if endswith(n,".jl")));end
    sort!(files);bytes2hex(sha256(join((replace(relpath(f,root),'\\'=>'/')*":"*sha(f) for f in files),"\n")))
end
function text_toml(data)
    io=IOBuffer();TOML.print(io,data;sorted=true);String(take!(io))
end
fingerprint(data)=bytes2hex(sha256(text_toml(data)))
function atomic_toml(path,data)
    body=text_toml(data);mkpath(dirname(path))
    if isfile(path);read(path,String)==body||error("Immutable TOML differs: $path");return;end
    tmp=path*".pending.$(getpid())";write(tmp,body);mv(tmp,path;force=false)
end
function loadck(path)
    f=joinpath(path,"payload.jls");sha(f)==strip(read(joinpath(path,"sha256.txt"),String))||error("Checkpoint checksum mismatch: $path")
    open(deserialize,f)
end
function saveck(path,data)
    ispath(path)&&error("Refuse overwrite checkpoint: $path");mkpath(dirname(path));tmp=mktempdir(dirname(path);prefix=".pending-")
    try
        ENDIAN_BOM==0x04030201||error("Vector export requires little-endian host")
        v=data.state.vector;vectorfile=joinpath(tmp,"vector.f64")
        open(io->write(io,v),vectorfile,"w");vsha=sha(vectorfile)
        saved=(identity=data.identity,stats=data.state.stats,vector_sha256=vsha,dimension=length(v),dtype="<f8")
        open(io->serialize(io,saved),joinpath(tmp,"payload.jls"),"w")
        write(joinpath(tmp,"sha256.txt"),sha(joinpath(tmp,"payload.jls"))*"\n")
        atomic_toml(joinpath(tmp,"vector.toml"),Dict("schema"=>"zhou-selected-raw-vector-v1","N"=>data.identity.N,"role"=>data.identity.role,
            "target"=>data.identity.target.name,"g"=>data.identity.g,"solver"=>data.identity.solver,"revision"=>data.identity.revision,
            "source_fingerprint"=>data.identity.source_fingerprint,"worker_fingerprint"=>data.identity.worker_fingerprint,
            "dtype"=>"<f8","dimension"=>length(v),"vector_sha256"=>vsha,"payload_sha256"=>sha(joinpath(tmp,"payload.jls")),"energy"=>data.state.stats["energy"]))
        mv(tmp,path;force=false)
    finally
        isdir(tmp)&&rm(tmp;recursive=true)
    end
end
struct WorkerTime;seconds::Int64;nanoseconds::Int64;end
function cpu_seconds()
    if Sys.iswindows()
        a,b,c,d=(Ref{UInt64}(0) for _ in 1:4);h=ccall((:GetCurrentProcess,"kernel32"),Ptr{Cvoid},())
        ccall((:GetProcessTimes,"kernel32"),Int32,(Ptr{Cvoid},Ref{UInt64},Ref{UInt64},Ref{UInt64},Ref{UInt64}),h,a,b,c,d)!=0||error("CPU clock failure")
        return (c[]+d[])*1e-7
    end
    x=Ref(WorkerTime(0,0));ccall(:clock_gettime,Cint,(Cint,Ref{WorkerTime}),2,x)==0||error("CPU clock failure");x[].seconds+x[].nanoseconds*1e-9
end
function rss()
    Sys.islinux()||return (-1,-1)
    s=read("/proc/self/status",String)
    get(k)=begin m=match(Regex("(?m)^"*k*":\\s*(\\d+)"),s);m===nothing ? -1 : parse(Int,m[1]);end
    (get("VmRSS"),get("VmHWM"))
end
function phase(f,out,label)
    c=cpu_seconds();tm=time_ns();before=rss();row=Dict{String,Any}("label"=>label,"pid"=>getpid(),"native_threads"=>FuzzifiED.NumThreads,"blas_threads"=>BLAS.get_num_threads(),"rss_before_kib"=>before[1],"hwm_before_kib"=>before[2],"status"=>"failed")
    println("BEGIN ",label);flush(stdout)
    try
        timed=@timed f();wall=(time_ns()-tm)*1e-9;used=cpu_seconds()-c;after=rss()
        merge!(row,Dict("status"=>"passed","wall_seconds"=>wall,"process_cpu_seconds"=>used,"busy_cores"=>used/wall,"gc_seconds"=>timed.gctime,"allocated_bytes"=>timed.bytes,"rss_after_kib"=>after[1],"hwm_after_kib"=>after[2]));return timed.value
    catch e
        merge!(row,Dict("wall_seconds"=>(time_ns()-tm)*1e-9,"process_cpu_seconds"=>cpu_seconds()-c,"error"=>sprint(showerror,e)));rethrow()
    finally
        mkpath(out);open(joinpath(out,"phases.toml"),"a") do io;TOML.print(io,Dict("phases"=>[row]);sorted=true);end
        println("END ",label," ",row["status"]," wall=",row["wall_seconds"]," CPU=",row["process_cpu_seconds"]);flush(stdout)
    end
end
function role_targets(role)
    role=="all" ? collect(TARGETS) : role=="00" ? [TARGETS[1],TARGETS[3]] : role=="01" ? [TARGETS[2]] : error("role must be all,00,01")
end
function settings(N,role,nth,targets)
    small=N<=6
    native=parse(Int,get(ENV,"ZHOU_BUILD_NATIVE",string(min(nth,small ? 2 : 8))))
    blas=parse(Int,get(ENV,"ZHOU_BUILD_BLAS",small ? string(min(nth,2)) : role=="all" ? "64" : "24"))
    # Match the validated v0.0.4 single-process action policy; do not weaken the baseline.
    action_default(t)=small ? min(nth,2) : t.name=="ground" ? 16 : t.name=="current" ? (role=="all" ? 64 : 32) : 32
    uniform=get(ENV,"ZHOU_ACTION_THREADS","")
    actions=Dict(t.name=>parse(Int,get(ENV,"ZHOU_ACTION_"*uppercase(t.name),isempty(uniform) ? string(action_default(t)) : uniform)) for t in targets)
    1<=native<=nth&&blas>=1&&all(1<=a<=nth for a in values(actions))||error("Thread settings outside Julia pool")
    Dict("role"=>role,"julia_threads"=>nth,"build_native"=>native,"build_blas"=>blas,"action_blas"=>1,"action_workers"=>actions,"initial_k"=>8,"maximum_k"=>24,"tolerance"=>1e-9,"maxiter"=>500,"row_cache_bytes"=>256*1024^2)
end
function assemble_rows(cache,spaces,terms,out,label,native)
    rows=Any[]
    for part in 1:2
        row=phase(out,label*"_part$(part)") do
            ZhouGScan.get_segment_operator_row!(cache,spaces[part],terms,part;num_th=native)
        end
        push!(rows,row)
    end
    result=Matrix{SegOperator}(undef,2,length(terms));result[1,:].=rows[1];result[2,:].=rows[2];result
end
function prepare(N,segments,targets,config,out)
    FuzzifiED.NumThreads=config["build_native"];BLAS.set_num_threads(config["build_blas"])
    nn,dd,c2=phase(out,"physical_model_terms") do;ZhouGScan.build_terms(N);end
    template=nn+dd;nc=ZhouGScan.real_coeff(nn);pc=ZhouGScan.real_coeff(dd)
    cache=ZhouGScan.SegmentOperatorRowCache(config["row_cache_bytes"]);pairs=Dict{Tuple{Int,Int},Any}();blocks=Dict{String,Any}()
    for t in targets
        pair=(t.sa,t.sb);ss=[segments[t.sa],segments[t.sb]]
        if !haskey(pairs,pair)
            sh=assemble_rows(cache,ss,template,out,"SG_$(t.sa)$(t.sb)_H",config["build_native"])
            sc=assemble_rows(cache,ss,c2,out,"SG_$(t.sa)$(t.sb)_C2",config["build_native"])
            pairs[pair]=(sh,sc)
        end
        space=phase(out,"space_"*t.name) do;BuildCompSpace(ss,[2N,0,0],2t.l);end
        H=phase(out,"assembly_"*t.name*"_H") do;BuildCompOperator(space,template,pairs[pair][1]);end
        C=phase(out,"assembly_"*t.name*"_C2") do;BuildCompOperator(space,c2,pairs[pair][2]);end
        blocks[t.name]=(H=H,C=C,dim=space.dim,workers=config["action_workers"][t.name])
    end
    (blocks=blocks,density=nc,pairing=pc,n_density=length(nn))
end
function set_g!(scan,g)
    isfinite(g)||error("Nonfinite g")
    for b in values(scan.blocks)
        b.H.coeff[1:scan.n_density].=scan.density
        b.H.coeff[scan.n_density+1:end].=-g.*scan.pairing
    end
end
function selected_state(block,t,solver,revision,out)
    solver in ("ordinary","locked")||error("Unsupported solver")
    if solver=="locked"
        isdefined(KrylovKit,:LockedLanczos)||error("LockedLanczos unavailable")
        sha(joinpath(dirname(pathof(KrylovKit)),"eigsolve","lockedlanczos.jl"))==REPAIR_SHA||error("Unreviewed locked solver")
    end
    FuzzifiED.NumThreads=block.workers;BLAS.set_num_threads(1)
    offset=revision=="main" ? 0 : Int(parse(UInt32,bytes2hex(sha256(revision))[1:8];base=16))
    seed=5052026+100*t.sa+10*t.sb+t.l+offset
    for k in unique(min.([8,12,24],block.dim))
        active=min(block.dim,solver=="ordinary" ? max(2k+8,32) : k<=8 ? 16 : 24)
        alg=solver=="ordinary" ? Lanczos(krylovdim=active,tol=1e-9,maxiter=500,verbosity=0) : KrylovKit.LockedLanczos(krylovdim=active,tol=1e-9,tol_lock=1e-11,maxiter=500,verbosity=0)
        x=normalize(randn(MersenneTwister(seed),block.dim));calls=Ref(0);callback=Ref(0.)
        action=v->begin start=time_ns();y=*(block.H,v;num_th=block.workers);callback[]+=(time_ns()-start)*1e-9;calls[]+=1;y;end
        began=time_ns()
        en,vs,info=phase(out,"eig_$(t.name)_$(solver)_$(revision)_k$k") do;eigsolve(action,x,k,:SR,alg);end
        elapsed=(time_ns()-began)*1e-9
        order=sortperm(en);E=Float64.(en[order]);V=[Vector{Float64}(vs[i]) for i in order]
        length(E)>=k&&info.converged>=k&&calls[]==info.numops||error("Solver count/convergence/callback gate failed")
        all(isfinite,E)&&all(v->length(v)==block.dim&&all(isfinite,v),V)||error("Nonfinite/wrong shape returned eigensystem")
        rh=phase(out,"certify_H_$(t.name)_$(solver)_$(revision)") do;[norm(*(block.H,v;num_th=block.workers)-E[i]*v) for (i,v) in enumerate(V)];end
        orth=norm([dot(a,b) for a in V,b in V]-I)
        maximum(rh)<=1e-7&&orth<=1e-7||error("Original H absolute residual/orthogonality failure")
        C,rc=phase(out,"certify_C2_$(t.name)_$(solver)_$(revision)") do
            cs=Float64[];rs=Float64[]
            for v in V;cv=*(block.C,v;num_th=block.workers);c=dot(v,cv);push!(cs,c);push!(rs,norm(cv-c*v));end
            (cs,rs)
        end
        ids=findall(i->abs(C[i]-t.c2)<=1e-5&&rc[i]<=1e-6,eachindex(E));gap=length(E)>1 ? E[end]-E[end-1] : Inf
        chosen=isempty(ids) ? 0 : first(ids)
        chosen>0&&!all(i->rc[i]<=1e-6&&abs(C[i]-round(C[i]))<=1e-5,1:chosen)&&error("Unresolved lower C2 may hide target")
        if chosen>0&&(chosen<length(E)||length(E)==block.dim)&&(gap>1e-6||length(E)==block.dim)
            stats=Dict("energy"=>E[chosen],"c2"=>C[chosen],"absolute_h_residual"=>rh[chosen],"absolute_c2_residual"=>rc[chosen],
                "maximum_absolute_H_residual_all_returned"=>maximum(rh),"orthogonality_frobenius"=>orth,"selected_index"=>chosen,
                "requested"=>k,"returned"=>length(E),"reported_converged"=>info.converged,"dimension"=>block.dim,"boundary_gap"=>gap,"solver"=>solver,"revision"=>revision,"active_dimension"=>active,
                "energies"=>E,"C2_values"=>C,"C2_residuals"=>rc,"H_residuals"=>rh,"seed"=>seed,"warmstart"=>false,
                "action_workers"=>block.workers,"numops"=>info.numops,"H_callback_calls"=>calls[],"H_callback_seconds"=>callback[],
                "eigsolve_wall_seconds"=>elapsed,"eigsolve_noncallback_seconds"=>max(0.,elapsed-callback[]))
            return (stats=stats,vector=V[chosen])
        end
        println("EXPAND ",t.name," k=",k," gap=",gap);flush(stdout)
    end
    error("Target/window coverage failed at k24")
end
valid_label(x)=x isa String&&occursin(r"^[A-Za-z0-9_-]{1,100}$",x)
function point_path(cache,g,solver,revision,target)
    valid_label(revision)&&solver in ("ordinary","locked")||error("Invalid solver/revision")
    joinpath(cache,"points",bitstring(g),solver,revision,target*".ckpt")
end
function point_identity(meta,t,g,solver,revision)
    (worker_fingerprint=meta.worker,source_fingerprint=meta.source,N=meta.N,role=meta.role,target=t,g=g,solver=solver,revision=revision,schema="zhou-sector-selected-state-v1")
end
function validated_point(path,identity,dimension)
    p=loadck(path);p.identity==identity||error("Checkpoint identity differs from current worker")
    p.dtype=="<f8"&&p.dimension==dimension||error("Cached vector encoding/dimension mismatch")
    vf=joinpath(path,"vector.f64");filesize(vf)==8dimension&&sha(vf)==p.vector_sha256||error("Cached raw vector SHA/size mismatch")
    v=Vector{Float64}(undef,dimension);open(io->read!(io,v),vf)
    s=p.stats
    v isa Vector{Float64}&&length(v)==dimension&&all(isfinite,v)&&abs(norm(v)-1)<=1e-7||error("Cached vector norm/dimension/type invalid")
    s["absolute_h_residual"]<=1e-7&&s["absolute_c2_residual"]<=1e-6&&s["orthogonality_frobenius"]<=1e-7&&s["returned"]>=s["requested"]||error("Cached numerical gates invalid")
    isfinite(s["energy"])&&abs(s["c2"]-identity.target.c2)<=1e-5||error("Cached target identity invalid")
    E=s["energies"];C=s["C2_values"];rh=s["H_residuals"];rc=s["C2_residuals"];j=s["selected_index"]
    length(E)==length(C)==length(rh)==length(rc)==s["returned"]&&s["reported_converged"]>=s["requested"]||error("Cached all-state counts invalid")
    all(isfinite,E)&&issorted(E)&&all(isfinite,C)&&all(x->isfinite(x)&&0<=x<=1e-7,rh)&&all(x->isfinite(x)&&x>=0,rc)||error("Cached all-state values/residuals invalid")
    1<=j<=length(E)&&s["energy"]==E[j]&&s["c2"]==C[j]&&all(i->rc[i]<=1e-6&&abs(C[i]-round(C[i]))<=1e-5,1:j)||error("Cached selected/lower-state identity invalid")
    (j<length(E)||length(E)==dimension)||error("Cached target lies at unguarded boundary")
    s["dimension"]==dimension&&(s["boundary_gap"]>1e-6||s["returned"]==dimension)||error("Cached boundary invalid")
    (stats=s,vector=v)
end
function evaluate(scan,meta,targets,cache,out,g,solver,revision,initial_g,refs)
    set_g!(scan,g);rows=Dict{String,Any}()
    for t in targets
        path=point_path(cache,g,solver,revision,t.name);id=point_identity(meta,t,g,solver,revision)
        hit=isdir(path)
        state=if hit
            validated_point(path,id,scan.blocks[t.name].dim)
        else
            st=selected_state(scan.blocks[t.name],t,solver,revision,out)
            if g==initial_g;abs(st.stats["energy"]-refs[t.name]["energy"])<=1e-6||error("Initial frozen anchor differs: $(t.name)");end
            saveck(path,(identity=id,state=st));st
        end
        if g==initial_g;abs(state.stats["energy"]-refs[t.name]["energy"])<=1e-6||error("Cached frozen anchor differs");end
        rows[t.name]=merge(copy(state.stats),Dict("checkpoint_path"=>abspath(path),"checkpoint_sha256"=>sha(joinpath(path,"payload.jls")),"vector_path"=>abspath(joinpath(path,"vector.f64")),"vector_sha256"=>sha(joinpath(path,"vector.f64")),"vector_dimension"=>scan.blocks[t.name].dim,"cache_hit"=>hit))
    end
    Dict("g"=>g,"solver"=>solver,"revision"=>revision,"targets"=>rows)
end
function compare_points(scan,meta,targets,cache,g1,g2,s1,s2,r1,r2)
    ov=Dict{String,Float64}();de=Dict{String,Float64}();origins=Dict{String,Any}()
    for t in targets
        p1=point_path(cache,g1,s1,r1,t.name);p2=point_path(cache,g2,s2,r2,t.name)
        a=validated_point(p1,point_identity(meta,t,g1,s1,r1),scan.blocks[t.name].dim)
        b=validated_point(p2,point_identity(meta,t,g2,s2,r2),scan.blocks[t.name].dim)
        ov[t.name]=abs(dot(a.vector,b.vector))/(norm(a.vector)*norm(b.vector));de[t.name]=abs(a.stats["energy"]-b.stats["energy"])
        origins[t.name]=Dict("first_sha256"=>sha(joinpath(p1,"payload.jls")),"second_sha256"=>sha(joinpath(p2,"payload.jls")))
    end
    Dict("g1"=>g1,"g2"=>g2,"solver1"=>s1,"solver2"=>s2,"revision1"=>r1,"revision2"=>r2,"overlaps"=>ov,"energy_differences"=>de,"checkpoint_origins"=>origins)
end
function run_worker(N,role,source,out,phys,nth)
    FuzzifiED.ElementType=Float64;FuzzifiED.SilentStd=true;BLAS.set_num_threads(1);FuzzifiED.NumThreads=1
    targets=role_targets(role);config=settings(N,role,nth,targets)
    package=dirname(pathof(FuzzifiED));tree_sha(package)==OPT_PACKAGE||error("Unapproved optimized source tree")
    sha(joinpath(package,"so3lver","core","comp_operator.jl"))==OPT_COMP&&sha(joinpath(package,"so3lver","core","seg_operator.jl"))==SEG_SHA||error("Wrong composite/segment source")
    source_run=phase(out,"load_source_run") do;loadck(joinpath(source,"run.ckpt"));end
    g0=N==12 ? .9753477137817606 : .9437
    source_run.meta.nm==N&&source_run.meta.g==g0&&source_run.meta.package_sha in (BASE_PACKAGE,BASE_WINDOWS)&&source_run.meta.julia_version==string(VERSION)||error("Source run physical identity mismatch")
    runsha=sha(joinpath(source,"run.ckpt","payload.jls"));basissha=phase(out,"hash_source_basis") do;sha(joinpath(source,"segment_spaces.ckpt","payload.jls"));end
    N==12&&(runsha!=N12_RUN||basissha!=N12_BASIS)&&error("N12 basis/run is not frozen Job3059")
    N==8&&(basissha!="cb700be45ed1b86ed24eb7d2a4dca347ae4ed7fc1d2e72bc466c530ee2b6c09b"||runsha!="a65fff77348f6554d415ba1d08497607a342cd08389ebc454fdfe8bab0928472")&&error("N8 frozen input differs")
    N==10&&(basissha!="9b7b4b991619f800011743b60053e22bac11deea28df424e0c5bf875dba10728"||runsha!="8d77e522c3838607fde87cafc5cdd6d5487e0e133695c99c0369bb0515016fba")&&error("N10 frozen input differs")
    refs=Dict{String,Any}()
    for t in TARGETS
        path=joinpath(source,"blocks","s$(t.sa)_s$(t.sb)_L$(t.l)","result_h.ckpt");p=loadck(path)
        p.meta.run==source_run.meta||error("Anchor diagnostic run differs")
        rows=filter(r->abs(r.c2-t.c2)<=1e-5&&r.rc<=1e-6&&r.rh!==nothing&&r.rh<=1e-6,p.rows)
        isempty(rows)&&error("Missing frozen anchor")
        refs[t.name]=Dict("energy"=>minimum(r.energy for r in rows),"payload_sha256"=>sha(joinpath(path,"payload.jls")))
    end
    klfile=joinpath(dirname(pathof(KrylovKit)),"eigsolve","lockedlanczos.jl")
    lockedsha=isfile(klfile) ? sha(klfile) : "unavailable"
    physics=Dict("N"=>N,"initial_g"=>g0,"source_run_sha"=>runsha,"basis_sha"=>basissha,"package_sha"=>OPT_PACKAGE,"comp_sha"=>OPT_COMP,"segment_sha"=>SEG_SHA,
        "julia_version"=>string(VERSION),"solver_sha"=>tree_sha(dirname(pathof(KrylovKit))),"locked_solver_sha"=>lockedsha,"krylov_version"=>string(Base.pkgversion(KrylovKit)),
        "worker_source_sha"=>sha(@__FILE__),"frozen_anchors"=>refs,"physics_files"=>Dict(f=>sha(joinpath(phys,f)) for f in ("so5_g_scan.jl","so5_g_checkpoint.jl","so5_c2_density_phase.jl","segment_operator_row_cache.jl")))
    sf=fingerprint(physics);wf=fingerprint(Dict("source_fingerprint"=>sf,"configuration"=>config));meta=(source=sf,worker=wf,N=N,role=role)
    cache=abspath(get(ENV,"ZHOU_POINT_CACHE_ROOT",joinpath(out,"cache")))
    atomic_toml(joinpath(cache,"identity.toml"),Dict("schema"=>SCHEMA,"source_fingerprint"=>sf,"worker_fingerprint"=>wf,"physics"=>physics,"configuration"=>config))
    segments=phase(out,"load_basis_keep_required_groups") do
        p=loadck(joinpath(source,"segment_spaces.ckpt"))
        p.meta.nm==N&&p.meta.package_sha==source_run.meta.package_sha&&p.meta.runner_sha==source_run.meta.runner_sha&&p.meta.julia_version==string(VERSION)||error("Basis/source metadata differ")
        needed=unique(vcat([t.sa for t in targets],[t.sb for t in targets]));Dict(s=>p.spaces[s+1] for s in needed)
    end
    GC.gc(true)
    scan=phase(out,"prepare_all_selected_roles") do;prepare(N,segments,targets,config,out);end
    set_g!(scan,g0);BLAS.set_num_threads(1)
    session=string(uuid4())
    mkpath(joinpath(out,"requests"));mkpath(joinpath(out,"replies"))
    ready=Dict("schema"=>SCHEMA,"session_id"=>session,"session"=>session,"pid"=>getpid(),"status"=>"ready","role"=>role,"N"=>N,"initial_g"=>g0,
        "source_fingerprint"=>sf,"worker_fingerprint"=>wf,"package_sha"=>OPT_PACKAGE,"comp_sha"=>OPT_COMP,"solver_sha"=>physics["solver_sha"],"locked_solver_sha"=>lockedsha,"source_run_sha"=>runsha,"basis_sha"=>basissha,
        "targets"=>[t.name for t in targets],"dimensions"=>Dict(t.name=>scan.blocks[t.name].dim for t in targets),"configuration"=>config,"cache_root"=>cache)
    atomic_toml(joinpath(out,"ready.toml"),ready);println("WORKER_READY ",role," ",session);flush(stdout)
    while true
        for file in sort(filter(f->endswith(f,".toml"),readdir(joinpath(out,"requests");join=true)))
            id=splitext(basename(file))[1];valid_label(id)||error("Unsafe RPC filename")
            requestsha=sha(file);reply=joinpath(out,"replies",id*".toml")
            if isfile(reply)
                old=TOML.parsefile(reply);old["request_sha256"]==requestsha&&old["worker_fingerprint"]==wf||error("Previously answered request changed");continue
            end
            response=Dict{String,Any}("schema"=>SCHEMA,"id"=>id,"session_id"=>session,"role"=>role,"N"=>N,"source_fingerprint"=>sf,"worker_fingerprint"=>wf,"request_sha256"=>requestsha,"status"=>"error")
            shutdown=false
            try
                req=TOML.parsefile(file)
                req["id"]==id&&req["session_id"]==session&&req["role"]==role&&req["N"]==N||error("RPC id/session/role/N mismatch")
                command=req["command"];response["command"]=command
                result=if command=="evaluate"
                    g=Float64(req["g"]);isfinite(g)&&.90<=g<=1.12||error("Requested g outside authorized [0.90,1.12]")
                    evaluate(scan,meta,targets,cache,out,g,get(req,"solver","ordinary"),get(req,"revision","main"),g0,refs)
                elseif command=="compare"
                    g1=Float64(req["g1"]);g2=Float64(req["g2"]);isfinite(g1)&&isfinite(g2)&&.90<=g1<=1.12&&.90<=g2<=1.12||error("Compare g outside authorized range")
                    compare_points(scan,meta,targets,cache,g1,g2,get(req,"solver1","ordinary"),get(req,"solver2","ordinary"),get(req,"revision1","main"),get(req,"revision2","main"))
                elseif command=="shutdown"
                    shutdown=true;Dict("shutdown"=>true)
                else
                    error("Unknown RPC command")
                end
                response["status"]="ok";response["result"]=result
            catch e
                response["error"]=sprint(showerror,e)
            end
            atomic_toml(reply,response)
            shutdown&&return
        end
        sleep(.1)
    end
end
function main(args=ARGS)
    length(args)==6||error("usage: sector_worker.jl N all|00|01 SOURCE_ROOT RPC_OUTPUT PHYSICS_DIR JULIA_THREADS")
    N=parse(Int,args[1]);role=args[2];source=abspath(args[3]);out=abspath(args[4]);phys=abspath(args[5]);nth=parse(Int,args[6])
    N in (4,6,8,10,12)&&nth==Threads.nthreads()||error("Bad N or Julia pool size");role_targets(role)
    source==out&&error("RPC output must differ from source");ispath(joinpath(out,"ready.toml"))&&error("Fresh RPC session directory required")
    mkpath(out);sha(joinpath(phys,"so5_g_scan.jl"))==MODEL_SHA||error("Physical model source differs")
    Base.include(Main,joinpath(phys,"so5_g_scan.jl"))
    try;Base.invokelatest(run_worker,N,role,source,out,phys,nth)
    catch e
        atomic_toml(joinpath(out,"worker_failure.toml"),Dict("status"=>"failed","error"=>sprint(showerror,e)));rethrow()
    end
end
abspath(PROGRAM_FILE)==abspath(@__FILE__)&&main()
