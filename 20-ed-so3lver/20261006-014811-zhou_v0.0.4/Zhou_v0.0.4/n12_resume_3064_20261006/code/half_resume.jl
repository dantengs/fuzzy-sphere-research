using FuzzifiED,FuzzifiED.SO3lver,LinearAlgebra,Serialization,SHA,TOML
import KrylovKit
include(joinpath(@__DIR__,"half_model.jl"))
const BASE_PACKAGE="5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b"
const BASE_COMP="192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
const OPT_PACKAGE="673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1"
const OPT_COMP="93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600"
const SEG_SHA="a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6"
const OLD_RUNNER="a503d716d451fa35d2d93482145077befdc0b169a18a126e003945e31cdf9459"
const MODEL_SHA="4c5c9e9d7ba52b774da530d58cea3ce2ee15fb13a47e3d57faa7d8eb656f1cf8"
const FROZEN_RUNNER="83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf"
const N12_SOURCE="7dc58101afb93de0a1ccc87d8fc01e6def1c81b4deaf2240c951a7a0a46c6b90"
const N12_NORM="479b1c8db881c9f934f32fcff82d083f3e95b95da20da7317790547355d13091"
const LEGACY_FORMAT="zhou-so5-fixedg-half-weight11-ope-v2"
const G_FIXED=.9753477137817606
const ANCHORS=(phi=16.250271655001502,current=18.416864416605975,tensor=17.581851865969568)
const ALLOWED_FILES=("segment.ckpt/payload.jls","blocks/L0/eig.ckpt/payload.jls","blocks/L0/eig.ckpt/index.jls")
const PRODUCTION_SHA=("a0188178a08bc9211036bdf11c88e4fde35723e9b340588ad36cbc38c82c6ab7","2c22fdd865bd95546e9da100149e2094e52c1bc07cad2200eea74f209a33c889","ca7244e7869d5c419f82183e7019f6acf002392a1c266d1630cda77b9d9ba70a")
sha(p)=open(io->bytes2hex(sha256(io)),p)
function tree_sha(root)
    fs=String[]
    for (d,_,ns) in walkdir(root);append!(fs,(joinpath(d,n) for n in ns if endswith(n,".jl")));end
    sort!(fs);bytes2hex(sha256(join((replace(relpath(p,root),'\\'=>'/')*":"*sha(p) for p in fs),"\n")))
end
struct HalfTimespec;seconds::Int64;nanoseconds::Int64;end
function cpu_seconds()
    if Sys.iswindows()
        a,b,c,d=(Ref{UInt64}(0) for _ in 1:4);h=ccall((:GetCurrentProcess,"kernel32"),Ptr{Cvoid},())
        ccall((:GetProcessTimes,"kernel32"),Int32,(Ptr{Cvoid},Ref{UInt64},Ref{UInt64},Ref{UInt64},Ref{UInt64}),h,a,b,c,d)!=0||error("CPU clock failed")
        return Float64(c[]+d[])*1e-7
    end
    t=Ref(HalfTimespec(0,0));ccall(:clock_gettime,Cint,(Cint,Ref{HalfTimespec}),2,t)==0||error("CPU clock failed")
    t[].seconds+t[].nanoseconds*1e-9
end
function rss()
    Sys.islinux()||return (-1,-1)
    s=read("/proc/self/status",String)
    value(k)=begin m=match(Regex("(?m)^"*k*":\\s*(\\d+)"),s);m===nothing ? -1 : parse(Int,m[1]);end
    (value("VmRSS"),value("VmHWM"))
end
function phase(f,root,label)
    mkpath(root);before=rss();start=time_ns();cpu=cpu_seconds();row=Dict{String,Any}("label"=>label,"status"=>"failed","native_threads"=>FuzzifiED.NumThreads,"blas_threads"=>BLAS.get_num_threads(),"rss_before_kib"=>before[1],"hwm_before_kib"=>before[2])
    println("BEGIN ",label);flush(stdout)
    try
        t=@timed f();dt=(time_ns()-start)*1e-9;used=cpu_seconds()-cpu;after=rss()
        merge!(row,Dict("status"=>"passed","wall_seconds"=>dt,"process_cpu_seconds"=>used,"busy_cores"=>used/dt,"gc_seconds"=>t.gctime,"allocated_bytes"=>t.bytes,"rss_after_kib"=>after[1],"hwm_after_kib"=>after[2]));return t.value
    catch e
        merge!(row,Dict("error"=>sprint(showerror,e),"wall_seconds"=>(time_ns()-start)*1e-9,"process_cpu_seconds"=>cpu_seconds()-cpu));rethrow()
    finally
        open(joinpath(root,"phases.toml"),"a") do io;TOML.print(io,Dict("phases"=>[row]);sorted=true);end
        println("END ",label," ",row["status"]," wall=",row["wall_seconds"]," CPU=",row["process_cpu_seconds"]);flush(stdout)
    end
end
function puttoml(path,x)
    io=IOBuffer();TOML.print(io,x;sorted=true);body=String(take!(io));mkpath(dirname(path))
    if isfile(path);read(path,String)==body||error("Immutable receipt differs: $path");return;end
    temp=path*".pending.$(getpid())";write(temp,body);mv(temp,path;force=false)
end
function saveck(path,payload;index=nothing)
    ispath(path)&&error("Immutable checkpoint exists $path");mkpath(dirname(path));tmp=mktempdir(dirname(path);prefix=".pending-")
    try
        open(io->serialize(io,payload),joinpath(tmp,"payload.jls"),"w");write(joinpath(tmp,"sha256.txt"),sha(joinpath(tmp,"payload.jls"))*"\n")
        if index!==nothing
            open(io->serialize(io,index),joinpath(tmp,"index.jls"),"w");write(joinpath(tmp,"index.sha256.txt"),sha(joinpath(tmp,"index.jls"))*"\n")
        end
        mv(tmp,path;force=false)
    finally
        isdir(tmp)&&rm(tmp;recursive=true)
    end
end
function checked_new(path,meta,stage)
    f=joinpath(path,"payload.jls");sha(f)==strip(read(joinpath(path,"sha256.txt"),String))||error("New checkpoint digest mismatch")
    p=open(deserialize,f);p.meta==meta&&p.stage==stage||error("New checkpoint metadata mismatch");p
end
function manifest(path)
    m=TOML.parsefile(path);m["schema"]=="half-legacy-import-v1"||error("Wrong import schema")
    n=m["N"];n in (4,6,12)||error("Unsupported N")
    m["g"]==(n==12 ? G_FIXED : .9437)||error("Coupling must remain fixed")
    m["legacy_runner_sha256"]==OLD_RUNNER&&m["legacy_model_sha256"]==MODEL_SHA||error("Unapproved legacy runner/model")
    m["julia_version"]==string(VERSION)||error("Legacy Julia runtime differs")
    Set(keys(m["files"]))==Set(ALLOWED_FILES)&&Set(keys(m["sizes"]))==Set(ALLOWED_FILES)||error("Only legacy segment and L0 are importable")
    all(m["sizes"][f]>0 for f in ALLOWED_FILES)||error("Missing file size")
    isempty(m["provenance"])&&error("Manifest provenance required")
    expected=n==12 ? N12_SOURCE : "standalone_lowN_reference"
    m["frozen_run_sha256"]==expected||error("Unapproved frozen source run")
    if n==12
        all(m["files"][p]==h for (p,h) in zip(ALLOWED_FILES,PRODUCTION_SHA))||error("Unapproved 3064 import payloads")
        [m["sizes"][p] for p in ALLOWED_FILES]==[10272406470,1372152871,1114]||error("Unexpected 3064 file lengths")
    end
    m
end
function expected_legacy(m)
    n=m["N"]
    (format=LEGACY_FORMAT,nm=n,g=m["g"],segment_spin2=(1,1),segment_weight2=(1,1),total_sector=(2n,0,2),target_L=(0,1),
     source_comp_sha=BASE_COMP,package_sha=BASE_PACKAGE,frozen_runner_sha=FROZEN_RUNNER,frozen_run_sha=m["frozen_run_sha256"],
     half_model_sha=MODEL_SHA,production_sha=OLD_RUNNER,julia_version=m["julia_version"],element_type="Float64",radius_squared=n,
     c2_density_phase=.5,exchange_parity="unprojected; no exchange-to-spacetime parity inference")
end
function import_file(legacy,m,relative;deserialize_payload=true)
    relative in ALLOWED_FILES||error("Legacy import not allowlisted: $relative")
    p=joinpath(legacy,split(relative,'/')...);isfile(p)&&filesize(p)==m["sizes"][relative]||error("Legacy file size mismatch $relative")
    sha(p)==m["files"][relative]||error("Legacy digest mismatch $relative")
    side=endswith(relative,"index.jls") ? "index.sha256.txt" : "sha256.txt"
    strip(read(joinpath(dirname(p),side),String))==m["files"][relative]||error("Legacy sidecar mismatch")
    deserialize_payload ? open(deserialize,p) : p
end
function preflight_legacy(legacy,m)
    # Read only the tiny pinned index; do not deserialize the 10 GB segment on a login node.
    for relative in ALLOWED_FILES
        p=joinpath(legacy,split(relative,'/')...);isfile(p)&&filesize(p)==m["sizes"][relative]||error("Legacy file size mismatch")
        side=endswith(relative,"index.jls") ? "index.sha256.txt" : "sha256.txt"
        strip(read(joinpath(dirname(p),side),String))==m["files"][relative]||error("Legacy sidecar differs")
    end
    idx=import_file(legacy,m,"blocks/L0/eig.ckpt/index.jls")
    validate_legacy_index(idx,m)
end
function validate_legacy_index(idx,m)
    idx.meta==expected_legacy(m)&&idx.ell==0&&idx.dim==DIMS[m["N"]][1]||error("Legacy index FULL metadata mismatch")
    idx.vector_type=="Float64"&&idx.vector_shape==(idx.dim,length(idx.energy))||error("Legacy index shape/type mismatch")
    idx.boundary_gap>1e-6&&issorted(idx.energy)&&all(isfinite,idx.energy)||error("Legacy index spectral window mismatch")
    idx
end
function legacy_segment(legacy,m)
    p=import_file(legacy,m,"segment.ckpt/payload.jls")
    p.meta==expected_legacy(m)&&p.stage=="segment"&&p.dims==DIMS[m["N"]]||error("Legacy segment FULL metadata mismatch")
    p.segment
end
function legacy_l0(legacy,m)
    idx=preflight_legacy(legacy,m);p=import_file(legacy,m,"blocks/L0/eig.ckpt/payload.jls")
    p.meta==expected_legacy(m)&&p.meta==idx.meta&&p.stage=="eig"&&p.ell==0&&p.dim==idx.dim||error("Legacy L0 FULL metadata mismatch")
    p.energy==idx.energy&&size(p.vectors)==idx.vector_shape&&eltype(p.vectors)==Float64||error("Legacy L0/index mismatch")
    p.requested==idx.requested&&p.boundary_gap==idx.boundary_gap&&length(p.rows)==length(p.energy)||error("Legacy L0 spectral metadata mismatch")
    for (i,r) in enumerate(p.rows)
        r.index==i&&r.energy==p.energy[i]&&r.h_residual<=1e-6&&r.c2_residual<=1e-6&&abs(r.state_norm-1)<=1e-6||error("Invalid legacy L0 diagnostic row")
    end
    p
end
function new_metadata(m,manifest_path,source)
    src=dirname(pathof(FuzzifiED));tree_sha(src)==OPT_PACKAGE||error("Not the approved composite-only package")
    sha(joinpath(src,"so3lver","core","comp_operator.jl"))==OPT_COMP||error("Wrong optimized CompOperator")
    sha(joinpath(src,"so3lver","core","seg_operator.jl"))==SEG_SHA||error("Segment builder changed")
    sha(joinpath(@__DIR__,"half_model.jl"))==MODEL_SHA||error("Physical half model changed")
    if m["N"]==12
        f=joinpath(source,"run.ckpt","payload.jls")
        sha(f)==N12_SOURCE&&strip(read(joinpath(dirname(f),"sha256.txt"),String))==N12_SOURCE||error("Frozen source run SHA mismatch")
        r=open(deserialize,f).meta
        r.nm==12&&r.g==G_FIXED&&r.package_sha==BASE_PACKAGE&&r.runner_sha==FROZEN_RUNNER||error("Frozen source run identity mismatch")
    end
    build_native=parse(Int,get(ENV,"HALF_BUILD_NATIVE",m["N"]==12 ? "8" : "2"))
    build_blas=parse(Int,get(ENV,"HALF_BUILD_BLAS",m["N"]==12 ? "64" : "2"))
    action=parse(Int,get(ENV,"HALF_ACTION_THREADS",m["N"]==12 ? "64" : "2"))
    1<=build_native<=Threads.nthreads()&&1<=action<=Threads.nthreads()&&build_blas>=1||error("Invalid separate thread controls")
    (format="zhou-so5-half-resume-3064-v1",nm=m["N"],g=m["g"],legacy_meta=expected_legacy(m),
        import_manifest_sha=sha(manifest_path),segment_payload_sha=m["files"][ALLOWED_FILES[1]],L0_payload_sha=m["files"][ALLOWED_FILES[2]],L0_index_sha=m["files"][ALLOWED_FILES[3]],
        package_sha=OPT_PACKAGE,source_comp_sha=OPT_COMP,source_seg_sha=SEG_SHA,half_model_sha=MODEL_SHA,production_sha=sha(@__FILE__),
        julia_version=string(VERSION),krylov_source_sha=tree_sha(dirname(pathof(KrylovKit))),krylov_version=string(Base.pkgversion(KrylovKit)),
        solver="ordinary GetEigensystem, default Lanczos; no LockedLanczos",build_native=build_native,build_blas=build_blas,action_threads=action,
        radius_squared=m["N"],c2_density_phase=.5,exchange_parity="unprojected; no exchange-to-spacetime parity inference")
end
function build_policy(meta)
    FuzzifiED.NumThreads=meta.build_native;BLAS.set_num_threads(meta.build_blas)
end
function action_policy(meta)
    FuzzifiED.NumThreads=meta.action_threads;BLAS.set_num_threads(1)
end
function check_vectors(H,C,energy,vectors,meta)
    action_policy(meta);rows=NamedTuple[]
    all(isfinite,energy)&&all(isfinite,vectors)||error("Nonfinite eigensystem")
    for i in eachindex(energy)
        v=vectors[:,i];cv=*(C,v;num_th=meta.action_threads);c2=dot(v,cv)
        rh=norm(*(H,v;num_th=meta.action_threads)-energy[i]*v);rc=norm(cv-c2*v);vn=norm(v)
        rh<=1e-6&&rc<=1e-6&&abs(vn-1)<=1e-6||error("Absolute H/C2/norm gate failed i=$i H=$rh C=$rc norm=$vn")
        push!(rows,(index=i,energy=energy[i],c2=c2,h_residual=rh,c2_residual=rc,state_norm=vn))
    end
    orth=norm(vectors'*vectors-I);orth<=1e-6||error("Eigenvector orthogonality failure")
    rows,orth
end
function revalidate_l0(root,legacy,m,meta,seg,ht,ct,sh,sc)
    build_policy(meta)
    space=phase(root,"legacy_L0_space") do;BuildCompSpace([seg,seg],[2meta.nm,0,2],0);end
    space.dim==DIMS[meta.nm][1]||error("Legacy L0 basis dimension differs")
    H,C=phase(root,"legacy_L0_optimized_operators") do;(BuildCompOperator(space,ht,sh),BuildCompOperator(space,ct,sc));end
    old=phase(root,"legacy_L0_SHA_load") do;legacy_l0(legacy,m);end
    action_policy(meta)
    rows,orth=phase(root,"legacy_L0_original_vectors_optimized_action") do;check_vectors(H,C,old.energy,old.vectors,meta);end
    maximum(abs(rows[i].c2-old.rows[i].c2) for i in eachindex(rows))<=1e-6||error("Legacy C2 identities changed")
    report=Dict("status"=>"passed_all_saved_L0_vectors_without_eigensolve","N"=>meta.nm,"g"=>meta.g,"L0_payload_sha256"=>meta.L0_payload_sha,
        "legacy_package_sha256"=>BASE_PACKAGE,"optimized_package_sha256"=>OPT_PACKAGE,"optimized_comp_sha256"=>OPT_COMP,
        "count"=>length(rows),"energies"=>old.energy,"C2"=>[r.c2 for r in rows],"H_residuals"=>[r.h_residual for r in rows],"C2_residuals"=>[r.c2_residual for r in rows],"orthogonality"=>orth)
    path=joinpath(root,"legacyL0_validation.ckpt")
    isdir(path) ? (checked_new(path,meta,"legacyL0_validation");nothing) : saveck(path,(meta=meta,stage="legacyL0_validation",report=report))
    stable=checked_new(path,meta,"legacyL0_validation").report
    puttoml(joinpath(root,"legacyL0_revalidation.toml"),stable)
    sha(joinpath(path,"payload.jls"))
end
function validate_new_l1(root,meta)
    path=joinpath(root,"blocks","L1","eig.ckpt");p=checked_new(path,meta,"eig")
    idxfile=joinpath(path,"index.jls");sha(idxfile)==strip(read(joinpath(path,"index.sha256.txt"),String))||error("New L1 index SHA mismatch")
    i=open(deserialize,idxfile)
    i.meta==meta&&i.ell==p.ell==1&&i.dim==p.dim==DIMS[meta.nm][2]&&i.energy==p.energy&&i.vector_shape==size(p.vectors)||error("New L1 index/payload identity mismatch")
    issorted(p.energy)&&all(isfinite,p.energy)&&eltype(p.energy)==Float64&&eltype(p.vectors)==Float64&&all(isfinite,p.vectors)&&p.orthogonality<=1e-6&&length(p.energy)>=p.requested||error("New L1 finite/type/count/orthogonality gate")
    p.boundary_gap>1e-6&&length(p.rows)==length(p.energy)&&p.requested==i.requested&&p.boundary_gap==i.boundary_gap||error("New L1 window mismatch")
    for (j,r) in enumerate(p.rows)
        r.index==j&&r.energy==p.energy[j]&&r.h_residual<=1e-6&&r.c2_residual<=1e-6&&abs(r.state_norm-1)<=1e-6||error("New L1 diagnostic mismatch")
    end
    target=findfirst(r->abs(r.c2-3)<1e-4,p.rows)
    target!==nothing&&(target<length(p.rows)||length(p.rows)==p.dim)||error("Current is absent or at unguarded window edge")
    p.legacy_validation_sha==sha(joinpath(root,"legacyL0_validation.ckpt","payload.jls"))||error("Legacy validation receipt changed")
    checked_new(joinpath(root,"legacyL0_validation.ckpt"),meta,"legacyL0_validation")
    p
end
function solve_l1(root,legacy,m,meta)
    if isdir(joinpath(root,"blocks","L1","eig.ckpt"));validate_new_l1(root,meta);println("L1_ALREADY_COMPLETE");return;end
    seg=phase(root,"legacy_segment_SHA_load") do;legacy_segment(legacy,m);end
    build_policy(meta)
    ht,ct=phase(root,"physical_terms") do;build_half_terms(meta.nm,meta.g);end
    sh=phase(root,"half_segment_H_operators") do;BuildSegOperators([seg,seg],ht;num_th=meta.build_native);end
    sc=phase(root,"half_segment_C2_operators") do;BuildSegOperators([seg,seg],ct;num_th=meta.build_native);end
    validation_sha=revalidate_l0(root,legacy,m,meta,seg,ht,ct,sh,sc)
    GC.gc();build_policy(meta)
    space=phase(root,"new_L1_space") do;BuildCompSpace([seg,seg],[2meta.nm,0,2],2);end
    space.dim==DIMS[meta.nm][2]||error("New L1 dimension differs")
    H,C=phase(root,"new_L1_operators") do;(BuildCompOperator(space,ht,sh),BuildCompOperator(space,ct,sc));end
    action_policy(meta)
    local E,V,gap,requested,have
    for nev in (min(6,space.dim-2),min(10,space.dim-2))
        requested=nev
        en,vec=phase(root,"ordinary_L1_eigensolve_k$nev") do;GetEigensystem(H,nev;issymmetric=true,tol=1e-9,num_th=meta.action_threads);end
        order=sortperm(real.(en));E=Float64.(real.(en[order]));V=Matrix{Float64}(vec[:,order])
        length(E)>=requested&&size(V)==(space.dim,length(E))||error("Ordinary solver returned fewer states or wrong vector shape")
        gap=length(E)>1 ? E[end]-E[end-1] : Inf
        cs=phase(root,"L1_C2_target_presence") do;[dot(V[:,i],*(C,V[:,i];num_th=meta.action_threads)) for i in eachindex(E)];end
        ids=findall(c->abs(c-3)<1e-4,cs)
        have=!isempty(ids)&&(first(ids)<length(E)||length(E)==space.dim)
        gap>1e-6&&have&&break
    end
    gap>1e-6&&have||error("Original k6/k10 stopping gate failed")
    rows,orth=phase(root,"new_L1_direct_residuals") do;check_vectors(H,C,E,V,meta);end
    meta.nm==12&&abs(first(filter(r->abs(r.c2-3)<1e-4,rows)).energy-ANCHORS.current)>1e-6&&error("N12 current energy anchor mismatch")
    payload=(meta=meta,stage="eig",ell=1,dim=space.dim,requested=requested,boundary_gap=gap,energy=E,vectors=V,rows=rows,orthogonality=orth,legacy_validation_sha=validation_sha)
    index=(meta=meta,ell=1,dim=space.dim,energy=copy(E),vector_shape=size(V),vector_type="Float64",requested=requested,boundary_gap=gap)
    phase(root,"save_new_L1_checkpoint") do;saveck(joinpath(root,"blocks","L1","eig.ckpt"),payload;index);end
    println("NEW_L1_SAVED dimension=",space.dim," k=",length(E))
end
function pick(saved,c2)
    rows=filter(r->abs(r.c2-c2)<1e-4,saved.rows);isempty(rows)&&error("Missing C2=$c2")
    r=first(rows);(row=r,state=saved.vectors[:,r.index])
end
function measure(root,legacy,m,meta,normpath)
    receipt=meta.nm==12 ? TOML.parsefile(normpath) : Dict{String,Any}()
    normsha=meta.nm==12 ? sha(normpath) : "lowN_reference"
    normref=meta.nm==12 ? receipt["density_normalization"] : DENOM_R2_1[meta.nm]/meta.nm
    if meta.nm==12
        normsha==N12_NORM||error("Not the frozen raw normalization receipt")
        receipt["N"]==12&&receipt["g"]==G_FIXED&&receipt["radius_squared"]==12||error("Raw normalization identity differs")
        all(abs(receipt[string(k)*"_energy"]-getproperty(ANCHORS,k))<1e-6 for k in (:phi,:current,:tensor))||error("Raw anchor energies differ")
    end
    isfinite(normref)&&normref>1e-12||error("Invalid raw vacuum-phi normalization")
    out=joinpath(root,"measurement.ckpt")
    if isdir(out)
        p=checked_new(out,meta,"measurement");p.report["normalization_receipt_sha256"]==normsha||error("Changed normalization receipt")
        csvpath=joinpath(root,"paper_phi_phi_J.csv")
        if isfile(csvpath);sha(csvpath)==p.report["csv_sha256"]||error("Measurement CSV changed");else;write(csvpath,p.csv_text);end
        puttoml(joinpath(root,"paper_phi_phi_J.toml"),p.report);println("MEASUREMENT_ALREADY_COMPLETE");return
    end
    l0=phase(root,"measurement_legacy_L0_SHA_load") do;legacy_l0(legacy,m);end
    l1=phase(root,"measurement_new_L1_load") do;validate_new_l1(root,meta);end
    phi=pick(l0,2);tensor=pick(l0,5);current=pick(l1,3)
    if meta.nm==12
        abs(phi.row.energy-ANCHORS.phi)<1e-6&&abs(tensor.row.energy-ANCHORS.tensor)<1e-6&&abs(current.row.energy-ANCHORS.current)<1e-6||error("N12 identity anchors differ")
    end
    seg=phase(root,"measurement_legacy_segment_SHA_load") do;legacy_segment(legacy,m);end
    build_policy(meta)
    spaces=phase(root,"measurement_spaces") do;build_half_spaces(meta.nm,seg);end
    op0,op1,back=phase(root,"measurement_density_operators") do
        obs=AngModes(GetDensityObs(meta.nm,2,Matrix{Int}(I,2,2);norm_r2=Float64(meta.nm)));q=[0,0,0]
        d0=SingleSegCouple(2,1,FilterL2(obs,0),0,q)-SingleSegCouple(2,2,FilterL2(obs,0),0,q)
        d1=SingleSegCouple(2,1,FilterL2(obs,1),2,q)-SingleSegCouple(2,2,FilterL2(obs,1),2,q)
        (BuildCompOperator(spaces[1],d0;num_th=meta.build_native),BuildCompOperator(spaces[1],spaces[2],d1,2;num_th=meta.build_native),BuildCompOperator(spaces[2],spaces[1],d1,2;num_th=meta.build_native))
    end
    action_policy(meta)
    at,atb,aj,ajb=phase(root,"measurement_density_actions") do
        (dot(phi.state,*(op0,tensor.state;num_th=meta.action_threads)),dot(tensor.state,*(op0,phi.state;num_th=meta.action_threads)),
         dot(current.state,*(op1,phi.state;num_th=meta.action_threads)),dot(phi.state,*(back,current.state;num_th=meta.action_threads))/sqrt(3))
    end
    magnitude=max(abs(abs(at)-abs(atb)),abs(abs(aj)-abs(ajb)));signed=max(abs(at-conj(atb)),abs(aj+conj(ajb)))
    magnitude<=1e-7&&signed<=1e-7||error("Rank0/rank1 conjugacy gate failed")
    fj=sqrt(3)*abs(aj)/normref;ft=sqrt(2)*abs(at)/normref
    meta.nm in (4,6)&&(abs(fj-REF_J[meta.nm])>1e-7||abs(ft-REF_T[meta.nm])>1e-7)&&error("Low-N OPE reference mismatch")
    report=Dict("N"=>meta.nm,"g"=>meta.g,"radius_squared"=>meta.nm,"status"=>"validated_raw_finite_N_OPE_mixed_checkpoint_origins",
        "f_phi_phi_J"=>fj,"f_phi_phi_T"=>ft,"Gamma2_rank1_phi_to_J"=>aj,"reverse_rank1_div_sqrt3"=>ajb,"Gamma2_rank0_T_to_phi"=>at,
        "density_normalization"=>normref,"normalization_receipt_sha256"=>normsha,"phi_energy"=>phi.row.energy,"tensor_energy"=>tensor.row.energy,"current_energy"=>current.row.energy,
        "magnitude_conjugacy_error"=>magnitude,"signed_conjugacy_error"=>signed,"rank1_relation"=>"reverse/sqrt(3) = -conj(forward)",
        "J_factor"=>"sqrt(3)*abs(rank1)/raw_vacuum_phi_density","T_factor"=>"sqrt(2)*abs(rank0)/raw_vacuum_phi_density",
        "legacy_package_sha256"=>BASE_PACKAGE,"optimized_package_sha256"=>OPT_PACKAGE,"legacy_runner_sha256"=>OLD_RUNNER,"new_runner_sha256"=>meta.production_sha,
        "legacy_segment_payload_sha256"=>meta.segment_payload_sha,"legacy_L0_payload_sha256"=>meta.L0_payload_sha,"legacy_L0_index_sha256"=>meta.L0_index_sha,
        "new_L1_payload_sha256"=>sha(joinpath(root,"blocks","L1","eig.ckpt","payload.jls")),"L0_revalidation_sha256"=>l1.legacy_validation_sha,
        "import_manifest_sha256"=>meta.import_manifest_sha,"frozen_source_run_sha256"=>m["frozen_run_sha256"],"legacy_metadata_unchanged"=>true,
        "krylov_source_sha256"=>meta.krylov_source_sha,"krylov_version"=>meta.krylov_version,"solver"=>meta.solver,
        "interpretation"=>"Legacy raw L0 vectors plus new ordinary-Lanczos raw L1; no continuum extrapolation or KK-projected normalization")
    maximum_H_residual=maximum(r.h_residual for saved in (l0,l1) for r in saved.rows)
    maximum_C2_residual=maximum(r.c2_residual for saved in (l0,l1) for r in saved.rows)
    report["maximum_H_residual"]=maximum_H_residual;report["maximum_C2_residual"]=maximum_C2_residual
    report["conjugacy_error"]=magnitude
    io=IOBuffer()
    println(io,"N,g,source_sector,phi_L0_index,phi_energy,phi_C2,current_L1_index,current_energy,current_C2,tensor_L0_index,tensor_energy,tensor_C2,dim_L0,dim_L1,amp_phi_to_J_rank1,amp_J_to_phi_rank1_m0,amp_T_to_phi_rank0,density_normalization_R2_N,f_phi_phi_J,f_phi_phi_T,conjugacy_error,maximum_H_residual,maximum_C2_residual,L0_payload_sha256,L1_payload_sha256,status")
    println(io,join((meta.nm,meta.g,"half_half_weight11",phi.row.index,phi.row.energy,phi.row.c2,current.row.index,current.row.energy,current.row.c2,
        tensor.row.index,tensor.row.energy,tensor.row.c2,spaces[1].dim,spaces[2].dim,aj,ajb,at,normref,fj,ft,magnitude,
        maximum_H_residual,maximum_C2_residual,meta.L0_payload_sha,report["new_L1_payload_sha256"],report["status"]),','))
    csv_text=String(take!(io));report["csv_sha256"]=bytes2hex(sha256(csv_text))
    saveck(out,(meta=meta,stage="measurement",report=report,csv_text=csv_text))
    path=joinpath(root,"paper_phi_phi_J.csv")
    if isfile(path);read(path,String)==csv_text||error("Existing CSV differs");else;write(path,csv_text);end
    puttoml(joinpath(root,"paper_phi_phi_J.toml"),report)
    println("OPE_VALIDATED fJ=",fj," fT=",ft)
end
function run_resume(stage,root,legacy,source,manifest_path,nth,normpath="")
    stage in ("preflight","L1","measure")||error("Only preflight, L1, measure are authorized; never solve L0")
    root=abspath(root);legacy=abspath(legacy)
    root==legacy&&error("Output must differ from legacy input")
    sep=Sys.iswindows() ? '\\' : '/'
    startswith(root,legacy*sep)&&error("Output may not be inside legacy input")
    nth==Threads.nthreads()||error("THREADS must equal Julia thread pool")
    m=manifest(manifest_path);meta=new_metadata(m,manifest_path,source);preflight_legacy(legacy,m)
    puttoml(joinpath(root,"run_identity.toml"),Dict("N"=>meta.nm,"g"=>meta.g,"package_sha256"=>meta.package_sha,"comp_sha256"=>meta.source_comp_sha,
        "runner_sha256"=>meta.production_sha,"model_sha256"=>MODEL_SHA,"import_manifest_sha256"=>meta.import_manifest_sha,
        "legacy_segment_sha256"=>meta.segment_payload_sha,"legacy_L0_sha256"=>meta.L0_payload_sha,"legacy_L0_index_sha256"=>meta.L0_index_sha,
        "krylov_source_sha256"=>meta.krylov_source_sha,"krylov_path"=>pathof(KrylovKit),"krylov_version"=>meta.krylov_version,
        "build_native_threads"=>meta.build_native,"build_blas_threads"=>meta.build_blas,"action_threads"=>meta.action_threads,
        "action_policy"=>"fixed explicit worker count; no claim of a measured N12 half-sector optimum","solver"=>meta.solver,"legacy_metadata_unchanged"=>true))
    if stage=="preflight";println("PREFLIGHT_INDEX_METADATA_PASS full_payload_SHA_checks_deferred_to_compute_load");return;end
    stage=="L1" ? solve_l1(root,legacy,m,meta) : measure(root,legacy,m,meta,normpath)
end
function main(args=ARGS)
    length(args) in (6,7)||error("usage: half_resume.jl preflight|L1|measure OUTPUT LEGACY_HALF_ROOT SOURCE_RUN_ROOT IMPORT_TOML THREADS [RAW_NORMALIZATION_TOML]")
    run_resume(args[1],args[2],args[3],args[4],args[5],parse(Int,args[6]),length(args)==7 ? args[7] : "")
end
abspath(PROGRAM_FILE)==abspath(@__FILE__)&&main()
