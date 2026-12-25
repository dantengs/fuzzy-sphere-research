module TunedSourceViews
using FuzzifiED,LinearAlgebra,SHA,Serialization,TOML
using ..KKProjection: checked_checkpoint,state_window
export expected_g,validate_run,validate_basis,physical_match,load_window,small_window,
       source_selection,descriptor,view_fields,view_metadata,coverage_frontier,PACKAGE_SHA,COMP_SHA,profile_path,thread_policy
const PACKAGE_SHA="673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1"
const COMP_SHA="93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600"
const GSTAR=1.0092383457693275
const SELECTION_SHA="f2ad2546709118e176b369ce6b6a36511a51a5ba19c39361211c3e972e37c390"
const N12_BASIS="470e0d7418e3238d1fdf23ee01f778a1617bf2890d32f6980e555aa792d1f777"
hashfile(p)=open(io->bytes2hex(sha256(io)),p)
profile_path()=get(ENV,"TUNED_POSTPROCESS_PROFILE",joinpath(@__DIR__,"..","profile.toml"))
function thread_policy(N,nth)
    native=parse(Int,get(ENV,"TUNED_BUILD_NATIVE",string(min(Threads.nthreads(),N<=8 ? 2 : 8))))
    blas=parse(Int,get(ENV,"TUNED_BUILD_BLAS",N<=8 ? "2" : "64"))
    1<=native<=Threads.nthreads()&&1<=nth<=Threads.nthreads()&&blas>0||error("Invalid construction/action thread policy")
    (build_native=native,build_blas=blas,action_threads=nth)
end
function tree_sha(root)
    files=String[]
    for (d,_,ns) in walkdir(root);append!(files,(joinpath(d,n) for n in ns if endswith(n,".jl")));end
    sort!(files);bytes2hex(sha256(join((replace(relpath(f,root),'\\'=>'/')*":"*hashfile(f) for f in files),"\n")))
end
function expected_g(N)
    N==12 && return GSTAR
    N in (4,6,8) && get(ENV,"TUNED_LOWN_SMOKE","0")=="1" && return .95
    error("Only N12 accepted point or explicit low-N .95 smoke is authorized")
end
function physical_match(a,b)
    fields=(:nm,:g,:package_sha,:runner_sha,:c2_phase_sha,:source_sha,:element_type,:issymmetric,:basis_origin)
    all(k->hasproperty(a,k)&&hasproperty(b,k)&&getproperty(a,k)==getproperty(b,k),fields)||error("Different actual tuned-run physical identity")
end
function validate_run(root,N)
    run=checked_checkpoint(joinpath(root,"run.ckpt"));m=run.meta
    m.nm==N && m.g==expected_g(N)||error("Tuned N/g mismatch; old coupling is forbidden")
    N==12 && !(m.nev in (24,40)) && error("N12 producer must retain its actual k24/k40 minimum request")
    m.package_sha==PACKAGE_SHA && tree_sha(dirname(pathof(FuzzifiED)))==PACKAGE_SHA||error("Unapproved tuned source tree")
    hashfile(joinpath(dirname(pathof(FuzzifiED)),"so3lver","core","comp_operator.jl"))==COMP_SHA||error("Unapproved composite operator")
    runner=joinpath(@__DIR__,"run_tuned_spectrum.jl")
    isfile(runner)&&hashfile(runner)==m.runner_sha||error("Actual tuned spectrum runner SHA mismatch")
    p=TOML.parsefile(profile_path())
    p["schema"]=="tuned-postprocess-v1"&&p["N"]==N&&p["g"]==m.g&&p["source_minimum_count"]==10||error("Explicit postprocess profile mismatch")
    p["package_sha256"]==PACKAGE_SHA&&p["comp_operator_sha256"]==COMP_SHA&&p["spectrum_runner_sha256"]==m.runner_sha||error("Profile source pin mismatch")
    p["legacy_basis_sha256"]==m.basis_origin.payload_sha||error("Profile basis origin mismatch")
    if N==12
        selection=joinpath(@__DIR__,"..","receipts","selected_g.json")
        isfile(selection)&&hashfile(selection)==SELECTION_SHA&&p["selection_receipt_sha256"]==SELECTION_SHA||error("Accepted g selection receipt changed/missing")
    end
    m
end
function validate_basis(root,m;load_spaces=true)
    hasproperty(m,:basis_origin)||error("Missing explicit legacy-basis import provenance")
    o=m.basis_origin
    o.g_independent===true && o.original_segment_meta.nm==m.nm||error("Basis is not a declared g-independent same-N import")
    m.nm==12 && o.payload_sha!=N12_BASIS && error("Wrong original N12 basis")
    p=joinpath(root,"segment_spaces.ckpt","payload.jls")
    digest=hashfile(p)
    digest==o.payload_sha && digest==strip(read(joinpath(dirname(p),"sha256.txt"),String))||error("Legacy segment bytes changed")
    load_spaces||return nothing
    seg=open(deserialize,p)
    seg.meta==o.original_segment_meta||error("Legacy segment metadata was relabelled")
    seg
end
function source_selection(E,dimension;minimum_count=10,tolerance=1e-6)
    !isempty(E)&&issorted(E)&&all(isfinite,E)||error("Invalid full saved energies")
    n=min(minimum_count,dimension)
    length(E)>=n||error("Full spectrum cannot supply requested source prefix")
    while n<length(E)&&E[n+1]-E[n]<=tolerance;n+=1;end
    n==length(E)&&n<dimension&&error("Source boundary cluster reaches saved frontier; extend spectrum")
    (indices=collect(1:n),boundary_gap=n==dimension ? Inf : E[n+1]-E[n],minimum_count=minimum_count,tolerance=tolerance)
end
function descriptor(E,C,dim,payload_sha;source=false,max_h=0.)
    tol=max(1e-6,10max_h)
    choose=source ? source_selection(E,dim;tolerance=tol) :
        (indices=collect(eachindex(E)),boundary_gap=length(E)==dim ? Inf : E[end]-E[end-1],minimum_count=length(E),tolerance=tol)
    !source && length(E)<dim && choose.boundary_gap<=tol && error("Full target terminal boundary needs extension")
    inds=choose.indices
    (selected_indices=inds,full_count=length(E),full_E=copy(E),full_C2=copy(C),
     full_complete=length(E)==dim,view_complete=length(inds)==dim,view_kind=source ? "source_prefix_closed_cluster" : "full_target",
     source_minimum_count=choose.minimum_count,view_boundary_gap=choose.boundary_gap,view_boundary_tolerance=tol,
     view_sha=bytes2hex(sha256(payload_sha*"|"*join(inds,","))))
end
function load_window(root,a,b,l,m;source=false)
    dir=joinpath(root,"blocks","s$(a)_s$(b)_L$(l)")
    e=checked_checkpoint(joinpath(dir,"eig.ckpt"));d=checked_checkpoint(joinpath(dir,"result_h.ckpt"))
    e.meta.run==d.meta.run||error("Mixed eig/result metadata")
    physical_match(e.meta.run,m)
    (e.meta.si,e.meta.sj,e.meta.l)==(a,b,l) && (d.meta.si,d.meta.sj,d.meta.l)==(a,b,l)||error("Wrong block identity")
    w=state_window(e,d);C=[r.c2 for r in w.rows]
    e.actual_requested==d.actual_requested&&min(e.meta.run.nev,e.dim)<=e.actual_requested<=length(w.E)||error("Actual producer request/count mismatch")
    all(0<=r.rh<=1e-6&&0<=r.rc<=1e-6 for r in w.rows)||error("Invalid absolute H/C2 diagnostic")
    all(abs(c-round(c))<1e-5 for c in C)||error("Unresolved full-window Casimir")
    ip=joinpath(dir,"eig.ckpt","index.jls")
    if isfile(ip)
        hashfile(ip)==strip(read(joinpath(dirname(ip),"index.sha256.txt"),String))||error("Index SHA mismatch")
        idx=open(deserialize,ip)
        idx.meta==e.meta&&idx.energy==e.energy&&idx.vector_shape==size(e.vectors)&&idx.actual_requested==e.actual_requested||error("Index/payload/request mismatch")
    end
    digest=hashfile(joinpath(dir,"eig.ckpt","payload.jls"))
    desc=descriptor(w.E,C,e.dim,digest;source,max_h=maximum(r.rh for r in w.rows))
    inds=desc.selected_indices
    # Copy only selected columns so a source view need not retain all producer vectors.
    V=length(inds)==length(w.E) ? w.V : w.V[:,inds]
    merge((E=w.E[inds],V=V,C2=C[inds],dim=e.dim,sha=digest,producer_nev=e.meta.run.nev,actual_requested=e.actual_requested,
        diagnostic_sha=hashfile(joinpath(dir,"result_h.ckpt","payload.jls")),
        terminal_gap=length(inds)>1 ? w.E[inds[end]]-w.E[inds[end-1]] : 0.,full_max_h=maximum(r.rh for r in w.rows),full_max_c2=maximum(r.rc for r in w.rows),
        max_h=maximum(w.rows[i].rh for i in inds),max_c2=maximum(w.rows[i].rc for i in inds)),desc)
end
function small_window(w)
    (;(k=>getproperty(w,k) for k in propertynames(w) if k!=:V)...)
end
function view_metadata(w)
    Dict("payload_sha256"=>w.sha,"diagnostic_sha256"=>w.diagnostic_sha,"view_sha256"=>w.view_sha,
        "selected_indices"=>w.selected_indices,"full_count"=>w.full_count,"selected_count"=>length(w.E),
        "dimension"=>w.dim,"view_kind"=>w.view_kind,"minimum_count"=>w.source_minimum_count,
        "producer_nev"=>w.producer_nev,"actual_requested"=>w.actual_requested,
        "boundary_gap"=>w.view_boundary_gap,"boundary_tolerance"=>w.view_boundary_tolerance,
        "full_complete"=>w.full_complete,"view_complete"=>w.view_complete)
end
function view_fields(side,w)
    Dict(side*"_selected_indices"=>w.selected_indices,side*"_full_count"=>w.full_count,
        side*"_producer_nev"=>w.producer_nev,side*"_actual_requested"=>w.actual_requested,
        side*"_full_max_h"=>w.full_max_h,side*"_full_max_c2"=>w.full_max_c2,
        side*"_view_sha"=>w.view_sha,side*"_view_kind"=>w.view_kind,side*"_view_boundary_gap"=>w.view_boundary_gap,
        side*"_view_boundary_tolerance"=>w.view_boundary_tolerance,side*"_minimum_count"=>w.source_minimum_count,
        side*"_view_complete"=>w.view_complete,side*"_full_complete"=>w.full_complete)
end
coverage_frontier(w,padding)=w.view_complete ? Inf : maximum(w.E)-padding
end
