using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Serialization, SHA, TOML, Random
using Printf
import KrylovKit
include(joinpath(@__DIR__,"KKProjection.jl"))
using .KKProjection
include(joinpath(@__DIR__,"physical_model.jl"))
FuzzifiED.ElementType=Float64
const PACKAGE_SHA="673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1"
const COMP_SHA="93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600"
hashfile(p)=open(io->bytes2hex(sha256(io)),p)
key(a,b,l)="s$(a)_s$(b)_L$(l)"
function tree_sha(root)
    fs=sort([joinpath(d,n) for (d,_,ns) in walkdir(root) for n in ns if endswith(n,".jl")])
    bytes2hex(sha256(join((replace(relpath(f,root),'\\'=>'/')*":"*hashfile(f) for f in fs),"\n")))
end
code_sha()=tree_sha(@__DIR__)
function package_gate()
    root=dirname(pathof(FuzzifiED))
    tree_sha(root)==PACKAGE_SHA||error("Unaccepted package source")
    hashfile(joinpath(root,"so3lver/core/comp_operator.jl"))==COMP_SHA||error("Unaccepted composite operator")
end
function load_profile(path)
    p=TOML.parsefile(path);package_gate()
    p["N"] in (4,6,11)||error("Unsupported N")
    p["N"]==11&&p["g"]!=.9753477137817606&&error("Frozen N11 g differs")
    src=p["source_root"]
    for (ck,pin) in (("run","source_run_sha256"),("segment_spaces","basis_sha256"))
        hashfile(joinpath(src,ck*".ckpt/payload.jls"))==p[pin]||error("Pinned $ck differs")
    end
    m=checked_checkpoint(joinpath(src,"run.ckpt")).meta
    m.nm==p["N"]&&m.g==p["g"]||error("Frozen physical identity differs")
    m.julia_version==string(VERSION)||error("Serialized source Julia version differs")
    p
end
function threads(p,stage)
    FuzzifiED.NumThreads=p[stage==:build ? "build_native" : "action_threads"]
    1<=FuzzifiED.NumThreads<=Threads.nthreads()||error("Invalid native pool")
    BLAS.set_num_threads(stage==:build ? p["build_blas"] : 1)
end
function diagnostics(H,C,E,V)
    size(V,2)==length(E)&&issorted(E)&&all(isfinite,E)&&all(isfinite,V)||error("Bad eigenwindow")
    norm(V'*V-I)<=1e-6||error("Orthogonality failure")
    C2=Float64[];rh=Float64[];rc=Float64[]
    for j in eachindex(E)
        v=V[:,j];c=C*v;cv=dot(v,c);push!(C2,cv)
        push!(rh,norm(H*v-E[j]*v));push!(rc,norm(c-cv*v))
        abs(norm(v)-1)<=1e-6||error("Norm failure")
    end
    maximum(rh;init=0.)<=1e-6&&maximum(rc;init=0.)<=1e-6||error("H/C2 residual failure")
    all(abs(c-round(c))<=1e-5 for c in C2)||error("Unresolved C2")
    (;C2,rh,rc,orthogonality=norm(V'*V-I))
end
function frozen_window(p,a,b,l;vectors=true)
    d=joinpath(p["source_root"],"blocks",key(a,b,l))
    e=checked_checkpoint(joinpath(d,"eig.ckpt"));r=checked_checkpoint(joinpath(d,"result_h.ckpt"))
    m=checked_checkpoint(joinpath(p["source_root"],"run.ckpt")).meta
    e.meta.run==m&&r.meta.run==m||error("Source block producer differs")
    (e.meta.si,e.meta.sj,e.meta.l)==(a,b,l)||error("Source block identity differs")
    (r.meta.si,r.meta.sj,r.meta.l)==(a,b,l)||error("Source diagnostics block identity differs")
    w=state_window(e,r);issorted(w.E)||error("Source energies not sorted")
    (;E=w.E,V=vectors ? w.V : nothing,C2=[x.c2 for x in r.rows],dim=e.dim,
      sha=hashfile(joinpath(d,"eig.ckpt/payload.jls")),max_h=maximum(x.rh for x in r.rows))
end
function basis_pair(p,a,b)
    s=checked_checkpoint(joinpath(p["source_root"],"segment_spaces.ckpt"))
    [s.spaces[a+1],s.spaces[b+1]]
end
function assemble_pair(p,a,b)
    threads(p,:build);sp=basis_pair(p,a,b);m=physical_model(p["N"],p["g"])
    sh=BuildSegOperators(sp,m.H);sc=BuildSegOperators(sp,m.C2)
    (;sp,m,sh,sc)
end
function block_ops(p,pair,l)
    threads(p,:build);space=BuildCompSpace(pair.sp,pair.m.sec_tot,2l)
    H=BuildCompOperator(space,pair.m.H,pair.sh);C=BuildCompOperator(space,pair.m.C2,pair.sc)
    threads(p,:action);(;space,H,C)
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
        push!(out,n);n>=min(cap,dim)&&break
        n=min(cap,dim,max(n+8,ceil(Int,1.5n)))
    end
    unique(out)
end
