using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Serialization, SHA, TOML, Random, Printf
import KrylovKit
include(joinpath(@__DIR__,"KKProjection.jl"))
using .KKProjection
include(joinpath(@__DIR__,"physical_model.jl"))
FuzzifiED.ElementType=Float64
const PACKAGE_SHA="673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1"
const COMP_SHA="93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600"
const SOLVER_CONTRACT="unfiltered_SR_tol1e-10_ncv_minD_max2k20_80_maxiter500_independent_complete_prefix_seeds71231_99871_v1"
const HASH_CACHE=Dict{String,Any}()
const SMALL_CACHE=Dict{Any,Any}()
const IO_COUNTS=Dict("sha_streams"=>0,"sha_bytes"=>0,"payload_deserializations"=>0,"metadata_deserializations"=>0,"vector_window_loads"=>0,"metadata_window_loads"=>0)
key(a,b,l)="s$(a)_s$(b)_L$(l)"
function file_signature(path)
    s=stat(path);(device=s.device,inode=s.inode,size=s.size,mtime=s.mtime,ctime=s.ctime,mode=s.mode)
end
"""One streamed digest per unchanged stat identity; a changed file is rehashed."""
function hashfile(path)
    p=abspath(path);before=file_signature(p);cached=get(HASH_CACHE,p,nothing)
    cached!==nothing&&cached.signature==before&&return cached.digest
    digest=open(io->bytes2hex(sha256(io)),p)
    after=file_signature(p);after==before||error("File changed during SHA stream: $p")
    HASH_CACHE[p]=(signature=after,digest=digest)
    IO_COUNTS["sha_streams"]+=1;IO_COUNTS["sha_bytes"]+=before.size
    digest
end
function tree_sha(root)
    fs=sort([joinpath(d,n) for (d,_,ns) in walkdir(root) for n in ns if endswith(n,".jl")])
    bytes2hex(sha256(join((replace(relpath(f,root),'\\'=>'/')*":"*hashfile(f) for f in fs),"\n")))
end
const IMPORT_HELPER=joinpath(@__DIR__,"..","..","migration","CheckpointImport.jl")
isfile(IMPORT_HELPER)&&include(IMPORT_HELPER)
function code_sha()
    bytes2hex(sha256(tree_sha(@__DIR__)*"|import="*(isfile(IMPORT_HELPER) ? hashfile(IMPORT_HELPER) : "absent")))
end
function verify_target_identity(path,q,p,profile;kind="target")
    if hasproperty(q,:semantic_sha)&&q.semantic_sha==semantic_digest(p)&&q.code_sha==code_sha()&&q.package_sha==PACKAGE_SHA&&q.runner_sha==hashfile(joinpath(@__DIR__,"extend_targets.jl"))
        return true
    end
    isdefined(@__MODULE__,:CheckpointImport)||error("Checkpoint requires independent import receipt")
    CheckpointImport.verify_import_receipt(path,q,p,profile;kind,
        semantic_identity=semantic_identity(p),execution_policy=execution_policy(p),code_sha=code_sha(),
        verified_payload_sha=checked_checkpoint_cached(path;load=false).sha)
end
function authenticated_file(path,digest_path)
    expected=strip(read(digest_path,String));length(expected)==64||error("Malformed SHA sidecar")
    actual=hashfile(path);actual==expected||error("Checkpoint SHA mismatch: $path")
    p=abspath(path);signature=HASH_CACHE[p].signature
    file_signature(p)==signature||error("File changed after SHA verification")
    (path=p,sha=actual,signature=signature)
end
function deserialize_verified(w;small=false)
    file_signature(w.path)==w.signature||error("File changed before deserialization")
    x=open(deserialize,w.path)
    file_signature(w.path)==w.signature||error("File changed during deserialization")
    IO_COUNTS[small ? "metadata_deserializations" : "payload_deserializations"]+=1;x
end
function checked_checkpoint_cached(path;load=true,small=false)
    w=authenticated_file(joinpath(path,"payload.jls"),joinpath(path,"sha256.txt"));load||return w
    k=(w.path,w.sha,w.signature)
    small&&haskey(SMALL_CACHE,k)&&return SMALL_CACHE[k]
    x=deserialize_verified(w;small);x isa NamedTuple||error("Invalid checkpoint payload")
    small&&(SMALL_CACHE[k]=x);x
end
function save_indexed_checkpoint(path,value)
    ispath(path)&&error("Refusing indexed checkpoint overwrite: $path")
    mkpath(dirname(path));pending=mktempdir(dirname(path);prefix=".indexed-pending-")
    try
        ck=joinpath(pending,"checkpoint");mkpath(ck)
        payload=joinpath(ck,"payload.jls");open(io->serialize(io,value),payload,"w")
        digest=hashfile(payload);write(joinpath(ck,"sha256.txt"),digest*"\n")
        record=(;(k=>getproperty(value,k) for k in propertynames(value) if k!=:V)...)
        envelope=(payload_sha=digest,record=record,vector_shape=size(value.V),vector_type=string(eltype(value.V)))
        f=joinpath(ck,"index.jls");open(io->serialize(io,envelope),f,"w")
        write(joinpath(ck,"index.sha256.txt"),hashfile(f)*"\n");mv(ck,path)
    finally
        isdir(pending)&&rm(pending;recursive=true,force=true)
    end
    path
end
function checked_checkpoint_metadata(path)
    w=checked_checkpoint_cached(path;load=false)
    i=authenticated_file(joinpath(path,"index.jls"),joinpath(path,"index.sha256.txt"))
    k=(:indexed_metadata,w.path,w.sha,w.signature,i.sha,i.signature)
    haskey(SMALL_CACHE,k)&&return SMALL_CACHE[k]
    envelope=deserialize_verified(i;small=true)
    envelope.payload_sha==w.sha||error("Target metadata not bound to payload")
    r=envelope.record
    envelope.vector_type=="Float64"&&envelope.vector_shape==(r.dim,length(r.E))||error("Target metadata vector shape differs")
    all(isfinite,r.E)&&issorted(r.E)&&1<=length(r.E)<=r.dim||error("Invalid target metadata window")
    SMALL_CACHE[k]=r;r
end
function package_gate()
    root=dirname(pathof(FuzzifiED))
    tree_sha(root)==PACKAGE_SHA||error("Unaccepted package source")
    hashfile(joinpath(root,"so3lver/core/comp_operator.jl"))==COMP_SHA||error("Unaccepted composite operator")
end
function semantic_identity(p)
    (N=p["N"],g=p["g"],source_run_sha=p["source_run_sha256"],basis_sha=p["basis_sha256"],
     package_sha=PACKAGE_SHA,comp_sha=COMP_SHA,element_type="Float64",julia_version=string(VERSION),
     source_manifest_sha=get(p,"source_manifest_sha","explicit_low_N_fixture"),
     physical_model_sha=hashfile(joinpath(@__DIR__,"physical_model.jl")),
     c2_phase_sha=hashfile(joinpath(@__DIR__,"so5_c2_density_phase.jl")),
     generator_sha=hashfile(joinpath(@__DIR__,"ZhouGenerator.jl")),solver_contract=SOLVER_CONTRACT,
     dense_solver_max_dimension=512,degenerate_C2_energy_tolerance=1e-7,
     H_residual_tolerance=1e-6,C2_residual_tolerance=1e-6,orthogonality_tolerance=1e-6,
     energy_guard=1e-5,independent_energy_tolerance=1e-7,independent_subspace_minimum=1-1e-5)
end
function semantic_digest(p)
    io=IOBuffer();TOML.print(io,Dict(string(k)=>v for (k,v) in pairs(semantic_identity(p)));sorted=true)
    bytes2hex(sha256(take!(io)))
end
function execution_policy(p)
    (build_native=p["build_native"],build_blas=p["build_blas"],action_threads=p["action_threads"],
     action_blas=get(p,"action_blas",1),projection_blas=get(p,"projection_blas",1),orthog_blas=get(p,"orthog_blas",1),
     julia_threads=Threads.nthreads(),context_cache_gib=get(p,"context_cache_gib",64.),
     worker_memory_budget_gib=get(p,"worker_memory_budget_gib",330.),collect_between_stages=get(p,"collect_between_stages",true))
end
function source_file_sha(p,path)
    digest=hashfile(path)
    if p["N"]==11||haskey(p,"source_manifest_path")
        manifest=p["source_manifest_path"]
        pin=p["source_manifest_sha"]
        hashfile(manifest)==pin||error("Frozen source manifest changed")
        key=(:source_manifest,abspath(manifest),pin,file_signature(manifest))
        m=get!(SMALL_CACHE,key) do;TOML.parsefile(manifest);end
        m["schema"]=="n11-frozen-source-file-pins-v1"&&m["N"]==p["N"]&&m["g"]==p["g"]||error("Source manifest physical identity differs")
        m["source_run_sha256"]==p["source_run_sha256"]&&m["basis_sha256"]==p["basis_sha256"]||error("Source manifest run/basis differs")
        relative=replace(relpath(abspath(path),abspath(p["source_root"])), '\\'=>'/')
        startswith(relative,"../")&&error("Source file lies outside frozen root")
        get(m["sha256"],relative,"")==digest||error("Source file differs from independent frozen manifest: $relative")
    end
    digest
end
function load_profile(path)
    p=TOML.parsefile(path);package_gate()
    p["N"] in (4,6,11)||error("Unsupported N")
    p["N"]==11&&p["g"]!=.9753477137817606&&error("Frozen N11 g differs")
    src=p["source_root"]
    for (ck,pin) in (("run","source_run_sha256"),("segment_spaces","basis_sha256"))
        source_file_sha(p,joinpath(src,ck*".ckpt/payload.jls"))==p[pin]||error("Pinned $ck differs")
    end
    m=checked_checkpoint_cached(joinpath(src,"run.ckpt");small=true).meta
    m.nm==p["N"]&&m.g==p["g"]||error("Frozen physical identity differs")
    m.julia_version==string(VERSION)||error("Serialized source Julia version differs");p
end
"""Process-global settings are changed only at sequential stage boundaries."""
function threads(p,stage)
    stage in (:build,:action,:projection,:orthog)||error("Unknown thread stage: $stage")
    FuzzifiED.NumThreads=p[stage==:build ? "build_native" : "action_threads"]
    1<=FuzzifiED.NumThreads<=Threads.nthreads()||error("Invalid native pool")
    blas=stage==:build ? p["build_blas"] : get(p,string(stage)*"_blas",1)
    1<=blas<=Threads.nthreads()||error("Invalid BLAS count");BLAS.set_num_threads(blas)
end
function process_metrics()
    rss=0;hwm=0;cpu=NaN
    if isfile("/proc/self/status")
        s=read("/proc/self/status",String)
        r=match(r"(?m)^VmRSS:\s*(\d+)",s);h=match(r"(?m)^VmHWM:\s*(\d+)",s)
        rss=r===nothing ? 0 : parse(Int,r[1])*1024;hwm=h===nothing ? 0 : parse(Int,h[1])*1024
    end
    Sys.isunix()&&(cpu=ccall(:clock,Int64,())/1.0e6)
    (;rss,hwm,cpu)
end
function phase(f,p,label;detail="")
    before=process_metrics();t=time_ns();r=@timed f();after=process_metrics()
    path=joinpath(p["output_root"],"metrics","pid$(getpid()).tsv");mkpath(dirname(path));fresh=!isfile(path)
    open(path,"a") do io
        fresh&&println(io,"phase\tdetail\twall_s\tcpu_s\tallocated_bytes\tgc_s\trss_bytes\thwm_bytes\tnative_threads\tblas_threads")
        println(io,join((label,replace(string(detail),r"[\t\r\n]"=>" "),(time_ns()-t)/1e9,after.cpu-before.cpu,r.bytes,r.gctime,after.rss,after.hwm,FuzzifiED.NumThreads,BLAS.get_num_threads()),"\t"))
    end
    r.value
end
mutable struct PairContext
    p::Dict{String,Any}
    a::Int
    b::Int
    profile_path::String
    sp::Any
    m::Any
    sh::Any
    sc::Any
    spaces::Dict{Int,Any}
    cache::Dict{Any,Any}
    persistent::Dict{Any,Any}
    sizes::Dict{Any,Int}
    order::Vector{Any}
    cache_bytes::Int
    max_cache_bytes::Int
    identity::Any
end
function PairContext(p,a,b;profile_path="")
    0<=a<=b<=2||error("Unsupported pair")
    sp=phase(p,"basis_load";detail=key(a,b,-1)) do;basis_pair(p,a,b);end
    PairContext(p,a,b,string(profile_path),sp,physical_model(p["N"],p["g"]),nothing,nothing,Dict{Int,Any}(),Dict{Any,Any}(),Dict{Any,Any}(),Dict{Any,Int}(),Any[],0,round(Int,get(p,"context_cache_gib",64.)*2.0^30),(semantic_digest(p),code_sha(),a,b))
end
context_identity(ctx)=ctx.identity
function context_assert(ctx,p,a,b)
    ctx.identity==(semantic_digest(p),code_sha(),a,b)||error("Cross-pair/physical/code cache reuse forbidden")
    source_file_sha(p,joinpath(p["source_root"],"segment_spaces.ckpt/payload.jls"))==p["basis_sha256"]||error("Basis changed after context creation")
end
function context_get!(f,ctx,k;bytes=0,pin=false)
    haskey(ctx.persistent,k)&&return ctx.persistent[k]
    if haskey(ctx.cache,k)
        if pin
            value=pop!(ctx.cache,k);ctx.persistent[k]=value;filter!(!=(k),ctx.order);return value
        end
        return ctx.cache[k]
    end
    value=f();n=bytes>0 ? Int(bytes) : Base.summarysize(value)
    while ctx.cache_bytes+n>ctx.max_cache_bytes&&!isempty(ctx.order)
        old=popfirst!(ctx.order);ctx.cache_bytes-=pop!(ctx.sizes,old);delete!(ctx.cache,old)
    end
    if ctx.cache_bytes+n>ctx.max_cache_bytes
        pin&&error("Pinned pair cache exceeds memory budget")
        return value
    end
    if pin;ctx.persistent[k]=value;else;ctx.cache[k]=value;push!(ctx.order,k);end
    ctx.sizes[k]=n;ctx.cache_bytes+=n;value
end
function context_checkpoint(ctx,path;pin=false)
    w=checked_checkpoint_cached(path;load=false)
    context_get!(ctx,(:checkpoint,w.path,w.sha,w.signature,ctx.identity);pin) do
        deserialize_verified(w)
    end
end
function context_space(ctx,l)
    get!(ctx.spaces,l) do
        threads(ctx.p,:build)
        phase(ctx.p,"comp_space";detail=key(ctx.a,ctx.b,l)) do;BuildCompSpace(ctx.sp,ctx.m.sec_tot,2l);end
    end
end
function context_drop_operators!(ctx)
    ctx.sh=nothing;ctx.sc=nothing;nothing
end
function context_release!(ctx)
    empty!(ctx.cache);empty!(ctx.persistent);empty!(ctx.sizes);empty!(ctx.order);empty!(ctx.spaces)
    ctx.cache_bytes=0;ctx.sp=nothing;ctx.m=nothing;context_drop_operators!(ctx);nothing
end
function diagnostics(H,C,E,V;policy=nothing,known_orthogonality=nothing)
    size(V,2)==length(E)&&issorted(E)&&all(isfinite,E)&&all(isfinite,V)||error("Bad eigenwindow")
    policy===nothing||threads(policy,:orthog)
    orthogonality=known_orthogonality===nothing ? norm(V'*V-I) : known_orthogonality
    orthogonality<=1e-6||error("Orthogonality failure")
    C2=Float64[];rh=Float64[];rc=Float64[]
    for j in eachindex(E)
        v=V[:,j];c=C*v;cv=dot(v,c);push!(C2,cv)
        push!(rh,norm(H*v-E[j]*v));push!(rc,norm(c-cv*v))
        abs(norm(v)-1)<=1e-6||error("Norm failure")
    end
    maximum(rh;init=0.)<=1e-6&&maximum(rc;init=0.)<=1e-6||error("H/C2 residual failure")
    all(abs(c-round(c))<=1e-5 for c in C2)||error("Unresolved C2")
    (;C2,rh,rc,orthogonality)
end
function frozen_metadata(p,a,b,l)
    source_file_sha(p,joinpath(p["source_root"],"run.ckpt/payload.jls"))==p["source_run_sha256"]||error("Frozen run changed")
    dir=joinpath(p["source_root"],"blocks",key(a,b,l));eigdir=joinpath(dir,"eig.ckpt")
    ew=checked_checkpoint_cached(eigdir;load=false)
    iw=authenticated_file(joinpath(eigdir,"index.jls"),joinpath(eigdir,"index.sha256.txt"))
    rw=checked_checkpoint_cached(joinpath(dir,"result_h.ckpt");load=false)
    for witness in (ew,iw,rw);source_file_sha(p,witness.path)==witness.sha||error("Source file witness changed");end
    k=(:frozen_metadata,ew.path,ew.sha,ew.signature,iw.sha,iw.signature,rw.sha,rw.signature,p["source_run_sha256"])
    haskey(SMALL_CACHE,k)&&return SMALL_CACHE[k]
    i=deserialize_verified(iw;small=true);r=checked_checkpoint_cached(joinpath(dir,"result_h.ckpt");small=true)
    m=checked_checkpoint_cached(joinpath(p["source_root"],"run.ckpt");small=true).meta
    i.meta.run==m&&r.meta.run==m||error("Source producer differs")
    (i.meta.si,i.meta.sj,i.meta.l)==(a,b,l)&&(r.meta.si,r.meta.sj,r.meta.l)==(a,b,l)||error("Source metadata block differs")
    E=i.energy;rows=r.rows
    E isa Vector{Float64}&&issorted(E)&&all(isfinite,E)||error("Invalid source energy index")
    i.dim==r.dim&&i.vector_shape==(i.dim,length(E))&&i.vector_type=="Float64"||error("Invalid source index shape")
    1<=length(E)<=i.dim&&length(rows)==length(E)||error("Source index/result count differs")
    for j in eachindex(E)
        x=rows[j]
        x.energy==E[j]&&x.si==a&&x.sj==b&&x.l==l||error("Source row identity differs")
        x.rh!==nothing&&0<=x.rh<=1e-6&&0<=x.rc<=1e-6&&abs(x.norm-1)<=1e-6&&isfinite(x.c2)||error("Invalid source diagnostics")
    end
    w=(E=E,V=nothing,C2=[x.c2 for x in rows],dim=i.dim,sha=ew.sha,max_h=maximum(x.rh for x in rows),eig_witness=ew,index_sha=iw.sha,diagnostic_sha=rw.sha,meta=i.meta)
    SMALL_CACHE[k]=w;IO_COUNTS["metadata_window_loads"]+=1;w
end
function frozen_window(p,a,b,l;vectors=true,context=nothing)
    context===nothing||context_assert(context,p,a,b)
    w=frozen_metadata(p,a,b,l);vectors||return w
    loader=function()
        e=deserialize_verified(w.eig_witness);e.meta==w.meta&&e.energy==w.E&&e.dim==w.dim||error("Source payload/index mismatch")
        V=e.vectors;V isa Matrix{Float64}&&size(V)==(w.dim,length(w.E))&&all(isfinite,V)||error("Invalid source vectors")
        threads(p,:orthog);orthogonality=norm(V'*V-I);orthogonality<=1e-6||error("Source orthogonality failure")
        IO_COUNTS["vector_window_loads"]+=1;merge(w,(V=V,orthogonality=orthogonality))
    end
    context===nothing ? loader() : context_get!(loader,context,(:source,w.sha,w.eig_witness.signature,context.identity))
end
function basis_pair(p,a,b)
    source_file_sha(p,joinpath(p["source_root"],"segment_spaces.ckpt/payload.jls"))==p["basis_sha256"]||error("Basis pin differs")
    s=checked_checkpoint_cached(joinpath(p["source_root"],"segment_spaces.ckpt"));[s.spaces[a+1],s.spaces[b+1]]
end
function assemble_pair(p,a,b;context=nothing)
    ctx=context===nothing ? PairContext(p,a,b) : context;context_assert(ctx,p,a,b);threads(p,:build)
    if ctx.sh===nothing;ctx.sh=phase(p,"segment_H";detail=key(a,b,-1)) do;BuildSegOperators(ctx.sp,ctx.m.H);end;end
    if ctx.sc===nothing;ctx.sc=phase(p,"segment_C2";detail=key(a,b,-1)) do;BuildSegOperators(ctx.sp,ctx.m.C2);end;end
    ctx
end
function block_ops(p,ctx::PairContext,l)
    threads(p,:build);space=context_space(ctx,l)
    H=phase(p,"H_assembly";detail=key(ctx.a,ctx.b,l)) do;BuildCompOperator(space,ctx.m.H,ctx.sh);end
    C=phase(p,"C2_assembly";detail=key(ctx.a,ctx.b,l)) do;BuildCompOperator(space,ctx.m.C2,ctx.sc);end
    threads(p,:orthog);(;space,H,C)
end
function ensure_source_compatibility(ctx,l)
    p=ctx.p;a=ctx.a;b=ctx.b;context_assert(ctx,p,a,b)
    w=frozen_window(p,a,b,l;vectors=false,context=ctx)
    witness=joinpath(p["output_root"],"compatibility",key(a,b,l)*".toml")
    if isfile(witness)
        old=TOML.parsefile(witness)
        old["code_sha"]==code_sha()&&old["source_sha"]==w.sha&&old["basis_sha"]==p["basis_sha256"]&&old["package_sha"]==PACKAGE_SHA||error("Existing source compatibility identity differs")
        old["all_original_states_checked"]==length(w.E)&&0<=old["max_H_residual"]<=1e-6&&0<=old["max_C2_residual"]<=1e-6&&0<=old["max_C2_label_difference"]<=1e-6&&0<=old["orthogonality"]<=1e-6||error("Invalid source compatibility diagnostics")
        return old
    end
    assemble_pair(p,a,b;context=ctx);ops=block_ops(p,ctx,l)
    w=frozen_window(p,a,b,l;context=ctx);w.dim==ops.space.dim||error("Frozen basis dimension differs")
    d=phase(p,"reused_target_source_H_C2_validation";detail=key(a,b,l)) do
        diagnostics(ops.H,ops.C,w.E,w.V;policy=p,known_orthogonality=w.orthogonality)
    end
    difference=maximum(abs.(d.C2-w.C2));difference<=1e-6||error("Frozen C2 labels differ")
    receipt=Dict("source_sha"=>w.sha,"basis_sha"=>p["basis_sha256"],"package_sha"=>PACKAGE_SHA,"code_sha"=>code_sha(),"semantic_sha"=>semantic_digest(p),
        "max_H_residual"=>maximum(d.rh),"max_C2_residual"=>maximum(d.rc),"max_C2_label_difference"=>difference,"orthogonality"=>d.orthogonality,"all_original_states_checked"=>length(w.E))
    write_toml(witness,receipt);receipt
end
function write_toml(path,value)
    ispath(path)&&error("Refusing overwrite: $path")
    mkpath(dirname(path));open(io->TOML.print(io,value;sorted=true),path,"w")
end
function frontier_status(E,dim,required;guard=1e-5)
    isempty(E)&&return false
    length(E)==dim||length(E)>1&&E[end]-E[end-1]>guard&&E[end]>required+guard
end
function requests(initial,cap,dim)
    out=Int[];n=min(initial,dim)
    while true
        push!(out,n);n>=min(cap,dim)&&break;n=min(cap,dim,max(n+8,ceil(Int,1.5n)))
    end
    unique(out)
end
