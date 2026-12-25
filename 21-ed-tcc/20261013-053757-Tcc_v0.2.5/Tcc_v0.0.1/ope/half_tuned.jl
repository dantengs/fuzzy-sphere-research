#!/usr/bin/env julia
# Restartable fixedg SO5 (sA,sB)=(1/2,1/2), weight(1,1) phi/J/T calculation.
# Stages: segments | block 0 | block 1 | measure. Frozen checkpoints are read-only.

using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
using Printf
using TOML

include(joinpath(@__DIR__, "half_model.jl"))

const COMP_SHA = "93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600"
const FROZEN_RUNNER_SHA = "83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf"
const GSTAR = 1.0092383457693275
const BASE_PACKAGE="5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b"
const OLD_COMP="192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
const OLD_HALF_RUNNER="a503d716d451fa35d2d93482145077befdc0b169a18a126e003945e31cdf9459"
const MODEL_SHA="4c5c9e9d7ba52b774da530d58cea3ce2ee15fb13a47e3d57faa7d8eb656f1cf8"
const LEGACY_BASIS_ROOT=Ref("")
const BUILD_NATIVE=Ref(1)
const BUILD_BLAS=Ref(1)
const ACTION_THREADS=Ref(1)
const RECEIPT_SHA="f2ad2546709118e176b369ce6b6a36511a51a5ba19c39361211c3e972e37c390"
function build_policy();FuzzifiED.NumThreads=BUILD_NATIVE[];BLAS.set_num_threads(BUILD_BLAS[]);end
function action_policy();FuzzifiED.NumThreads=ACTION_THREADS[];BLAS.set_num_threads(1);end
const FORMAT = "zhou-so5-tuned-half-weight11-ope-v1"
const PACKAGE_SHA = "673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1"
sha(path) = bytes2hex(open(sha256,path))
function source_tree_sha(root)
    files=String[]
    for (dir,_,names) in walkdir(root)
        append!(files,joinpath(dir,name) for name in names if endswith(name,".jl"))
    end
    sort!(files)
    bytes2hex(sha256(join((replace(relpath(f,root),'\\'=>'/')*":"*sha(f) for f in files),"\n")))
end
function metadata(source,nm,g,integer)
    nm in (4,6,12)||error("Supported N4/N6 tests or N12 production")
    (nm==12 ? g==GSTAR : g in (.9437,.95))||error("Unapproved tuned coupling")
    comp=joinpath(dirname(pathof(FuzzifiED)),"so3lver","core","comp_operator.jl")
    sha(comp)==COMP_SHA&&source_tree_sha(dirname(pathof(FuzzifiED)))==PACKAGE_SHA||error("Loaded optimized package differs")
    sha(joinpath(@__DIR__,"half_model.jl"))==MODEL_SHA||error("Half physical model changed")
    irun=checked_source_payload(joinpath(integer,"run.ckpt"))
    irun.meta.nm==nm&&irun.meta.g==g&&irun.meta.package_sha==PACKAGE_SHA||error("New integer run g/producer mismatch")
    irun.meta.runner_sha==sha(joinpath(@__DIR__,"run_tuned_spectrum.jl"))||error("Integer producer differs")
    basis=strip(read(joinpath(source,"segment.ckpt","sha256.txt"),String))
    nm==12&&basis!="a0188178a08bc9211036bdf11c88e4fde35723e9b340588ad36cbc38c82c6ab7"&&error("Wrong N12 half basis")
    oldg=nm==12 ? .9753477137817606 : .9437
    oldsource=nm==12 ? "7dc58101afb93de0a1ccc87d8fc01e6def1c81b4deaf2240c951a7a0a46c6b90" : "standalone_lowN_reference"
    old=(format="zhou-so5-fixedg-half-weight11-ope-v2",nm=nm,g=oldg,segment_spin2=(1,1),segment_weight2=(1,1),total_sector=(2nm,0,2),target_L=(0,1),
        source_comp_sha=OLD_COMP,package_sha=BASE_PACKAGE,frozen_runner_sha=FROZEN_RUNNER_SHA,frozen_run_sha=oldsource,
        half_model_sha=MODEL_SHA,production_sha=OLD_HALF_RUNNER,julia_version=string(VERSION),element_type="Float64",radius_squared=nm,c2_density_phase=.5,
        exchange_parity="unprojected; no exchange-to-spacetime parity inference")
    receipt=nm==12 ? get(ENV,"TUNED_RECEIPT",joinpath(@__DIR__,"..","receipts","selected_g.json")) : ""
    nm==12&&sha(receipt)!=RECEIPT_SHA&&error("Tuning receipt differs")
    (format=FORMAT,nm=nm,g=g,segment_spin2=(1,1),segment_weight2=(1,1),total_sector=(2nm,0,2),target_L=(0,1),
        source_comp_sha=COMP_SHA,package_sha=PACKAGE_SHA,half_model_sha=MODEL_SHA,production_sha=sha(@__FILE__),
        frozen_run_sha=sha(joinpath(integer,"run.ckpt","payload.jls")),integer_run_meta=irun.meta,
        basis_origin=(payload_sha=basis,original_segment_meta=old,g_independent=true),
        julia_version=string(VERSION),element_type="Float64",radius_squared=nm,c2_density_phase=.5,
        exchange_parity="unprojected; no exchange-to-spacetime parity inference")
end

function checked_source_payload(path)
    data=joinpath(path,"payload.jls")
    sha(data)==strip(read(joinpath(path,"sha256.txt"),String)) ||
        error("source checkpoint SHA mismatch $path")
    open(deserialize,data)
end

function write_checkpoint(path,payload;index=nothing)
    ispath(path) && error("refusing to overwrite checkpoint $path")
    mkpath(dirname(path))
    tmp=mktempdir(dirname(path);prefix=".pending-")
    try
        data=joinpath(tmp,"payload.jls")
        open(data,"w") do io
            serialize(io,payload); flush(io)
        end
        write(joinpath(tmp,"sha256.txt"),sha(data)*"\n")
        if index !== nothing
            idx=joinpath(tmp,"index.jls")
            open(idx,"w") do io
                serialize(io,index); flush(io)
            end
            write(joinpath(tmp,"index.sha256.txt"),sha(idx)*"\n")
        end
        mv(tmp,path;force=false)
    finally
        ispath(tmp) && rm(tmp;recursive=true,force=true)
    end
end

function checked_checkpoint(path,meta,stage;ell=nothing,expected_dim=nothing)
    isdir(path) || error("checkpoint missing $path")
    data=joinpath(path,"payload.jls")
    sha(data)==strip(read(joinpath(path,"sha256.txt"),String)) ||
        error("checkpoint SHA mismatch $path")
    payload=open(deserialize,data)
    payload.meta==meta && payload.stage==stage || error("checkpoint identity mismatch $path")
    if ell !== nothing
        payload.ell==ell && payload.dim==expected_dim || error("eigen dimension/L mismatch $path")
        idx=joinpath(path,"index.jls")
        sha(idx)==strip(read(joinpath(path,"index.sha256.txt"),String)) ||
            error("eigen index SHA mismatch $path")
        index=open(deserialize,idx)
        index.meta==meta && index.ell==ell && index.dim==expected_dim ||
            error("eigen index identity mismatch $path")
        payload.energy==index.energy && size(payload.vectors)==index.vector_shape ||
            error("eigen index/payload disagreement $path")
        length(payload.rows)==length(payload.energy)&&length(payload.energy)>=payload.requested||error("Eigen row/count mismatch")
        payload.energy isa Vector{Float64}&&payload.vectors isa Matrix{Float64}&&all(isfinite,payload.energy)&&all(isfinite,payload.vectors)&&issorted(payload.energy)||error("Invalid eigensystem type/order/values")
        payload.boundary_gap>1e-6&&index.boundary_gap==payload.boundary_gap&&index.requested==payload.requested||error("Unclosed or inconsistent eigenwindow")
        norm(payload.vectors'*payload.vectors-I)<=1e-6||error("Saved orthogonality failure")
        for (j,r) in enumerate(payload.rows)
            r.index==j&&r.energy==payload.energy[j]&&isfinite(r.c2)&&r.h_residual<=1e-6&&r.c2_residual<=1e-6&&abs(r.state_norm-1)<=1e-6||error("Saved residual/identity failure")
        end
        wanted=ell==0 ? (2.,5.) : (3.,)
        all(any(j->abs(payload.rows[j].c2-c)<1e-4&&(j<length(payload.rows)||length(payload.rows)==payload.dim),eachindex(payload.rows)) for c in wanted)||error("Saved target lacks upper guard")
    end
    payload
end

function logstage(root,stage,phase;ell=-1,detail="")
    mkpath(root)
    path=joinpath(root,"stages.tsv")
    open(path,"a") do io
        @printf(io,"%.3f\t%s\t%s\t%d\t%s\n",time(),stage,phase,ell,
            replace(detail,r"[\t\r\n]"=>" "))
        flush(io)
    end
end

function segment_stage(root,meta)
    build_policy()
    path=joinpath(LEGACY_BASIS_ROOT[],"segment.ckpt")
    sha(joinpath(path,"payload.jls"))==meta.basis_origin.payload_sha||error("Legacy half basis digest differs")
    p=checked_source_payload(path)
    p.meta==meta.basis_origin.original_segment_meta&&p.stage=="segment"&&p.dims==DIMS[meta.nm]||error("Legacy basis producer/stage/dimensions differ")
    # Only basis is reused. No legacy eigen checkpoint is ever read.
    p.segment
end

function solve_block(root,meta,ell,space,hterms,c2terms,sg_h,sg_c2)
    path=joinpath(root,"blocks","L$(ell)","eig.ckpt")
    if isdir(path)
        saved=checked_checkpoint(path,meta,"eig";ell,expected_dim=space.dim)
        println("EIG_RESUME L=$ell D=$(space.dim) k=$(length(saved.energy))")
        return nothing
    end
    logstage(root,"operator_assembly","begin";ell,detail="D=$(space.dim)")
    started=time()
    H=BuildCompOperator(space,hterms,sg_h)
    C=BuildCompOperator(space,c2terms,sg_c2)
    logstage(root,"operator_assembly","done";ell,detail="seconds=$(time()-started)")
    local energy, vectors, gap, requested, have_targets
    for nev in (min(6,space.dim-2),min(10,space.dim-2))
        requested=nev
        logstage(root,"eigsolve","begin";ell,detail="nev=$nev")
        begun=time()
        action_policy()
        en, vec=GetEigensystem(H,nev;issymmetric=true,tol=1e-9,num_th=ACTION_THREADS[])
        order=sortperm(real.(en))
        energy=Float64.(real.(en[order]))
        vectors=Matrix{Float64}(vec[:,order])
        length(energy)>=nev&&size(vectors)==(space.dim,length(energy))||error("Solver count/shape gate")
        gap=length(energy)>1 ? energy[end]-energy[end-1] : Inf
        logstage(root,"eigsolve","done";ell,
            detail="seconds=$(time()-begun) requested=$nev returned=$(length(energy)) gap=$gap")
        # Ensure the target SO(5) multiplets are present before closing the window.
        wanted=ell==0 ? (2.0,5.0) : (3.0,)
        cs=[dot(view(vectors,:,i),C*vectors[:,i]) for i in eachindex(energy)]
        have_targets=all(any(j->abs(cs[j]-target)<1e-4&&(j<length(cs)||length(cs)==space.dim),eachindex(cs)) for target in wanted)
        gap>1e-6 && have_targets && break
        println("BOUNDARY_CLUSTER_OPEN L=$ell requested=$nev gap=$gap")
    end
    gap>1e-6 && have_targets || error("half-sector eigen-window incomplete: boundary cluster or target missing at k10")
    norm(vectors'*vectors-I)<=1e-6||error("Half eigenvector orthogonality gate")
    rows=NamedTuple[]
    logstage(root,"physics_residuals","begin";ell)
    for i in eachindex(energy)
        v=vectors[:,i]
        cv=C*v
        c2=dot(v,cv)
        rh=norm(H*v-energy[i]*v)
        rc=norm(cv-c2*v)
        state_norm=norm(v)
        rh<=1e-6 && rc<=1e-6 && abs(state_norm-1)<=1e-6 ||
            error("fixedg half-sector H/C2/norm gate failed L=$ell i=$i H=$rh C=$rc norm=$state_norm")
        push!(rows,(index=i,energy=energy[i],c2=c2,h_residual=rh,
                    c2_residual=rc,state_norm=state_norm))
    end
    logstage(root,"physics_residuals","done";ell,
        detail="max_H=$(maximum(r.h_residual for r in rows)) max_C2=$(maximum(r.c2_residual for r in rows))")
    payload=(meta=meta,stage="eig",ell=ell,dim=space.dim,requested=requested,
             boundary_gap=gap,energy=energy,vectors=vectors,rows=rows)
    index=(meta=meta,ell=ell,dim=space.dim,energy=copy(energy),
           vector_shape=size(vectors),vector_type="Float64",requested=requested,
           boundary_gap=gap)
    write_checkpoint(path,payload;index)
    spectrum=joinpath(dirname(path),"spectrum.csv")
    ispath(spectrum) && error("refusing to overwrite spectrum")
    open(spectrum,"w") do io
        println(io,"N,g,L,index,energy,c2,h_residual,c2_residual,state_norm")
        for r in rows
            println(io,join((meta.nm,meta.g,ell,r.index,r.energy,r.c2,r.h_residual,r.c2_residual,r.state_norm),','))
        end
    end
    println("EIG_SAVED L=$ell D=$(space.dim) k=$(length(energy)) gap=$gap maxH=$(maximum(r.h_residual for r in rows)) maxC2=$(maximum(r.c2_residual for r in rows)) bytes=$(filesize(joinpath(path,"payload.jls")))")
    nothing
end

function block_stage(root,meta,ell)
    seg=segment_stage(root,meta)
    space=BuildCompSpace([seg,seg],[2meta.nm,0,2],2ell)
    space.dim==DIMS[meta.nm][ell+1] || error("half-sector dimension mismatch L=$ell")
    hterms,c2terms=build_half_terms(meta.nm,meta.g)
    path=joinpath(root,"blocks","L$(ell)","eig.ckpt")
    if isdir(path)
        checked_checkpoint(path,meta,"eig";ell,expected_dim=space.dim)
        println("BLOCK_ALREADY_COMPLETE L=$ell")
        return
    end
    logstage(root,"segment_operators","begin";ell)
    started=time()
    sg_h=BuildSegOperators([seg,seg],hterms)
    sg_c2=BuildSegOperators([seg,seg],c2terms)
    logstage(root,"segment_operators","done";ell,detail="seconds=$(time()-started)")
    solve_block(root,meta,ell,space,hterms,c2terms,sg_h,sg_c2)
    println("BLOCK_COMPLETE L=$ell")
end

function blocks_stage(root,meta)
    pending=Int[]
    for ell in 0:1
        path=joinpath(root,"blocks","L$(ell)","eig.ckpt")
        if isdir(path);checked_checkpoint(path,meta,"eig";ell,expected_dim=DIMS[meta.nm][ell+1]);else;push!(pending,ell);end
    end
    isempty(pending)&&return
    seg=segment_stage(root,meta);build_policy();ht,ct=build_half_terms(meta.nm,meta.g)
    logstage(root,"shared_segment_operators","begin")
    sh=BuildSegOperators([seg,seg],ht);sc=BuildSegOperators([seg,seg],ct)
    logstage(root,"shared_segment_operators","done")
    for ell in pending
        build_policy();space=BuildCompSpace([seg,seg],[2meta.nm,0,2],2ell)
        space.dim==DIMS[meta.nm][ell+1]||error("Half basis dimension mismatch")
        solve_block(root,meta,ell,space,ht,ct,sh,sc);GC.gc()
    end
end

function pick_state(saved,casimir,label)
    candidates=filter(r->abs(r.c2-casimir)<1e-4,saved.rows)
    isempty(candidates) && error("missing $label C2=$casimir in saved window")
    selected=first(candidates)
    return (row=selected,state=saved.vectors[:,selected.index])
end

function measure_stage(root,meta,normalization_path)
    receipt=TOML.parsefile(normalization_path)
    normalization=receipt["density_normalization"]
    receipt["N"]==meta.nm&&receipt["g"]==meta.g&&receipt["radius_squared"]==meta.nm||error("Fresh normalization N/g/radius mismatch")
    receipt["source_run_sha"]==meta.frozen_run_sha||error("Normalization is not from this new integer run")
    all(haskey(receipt,k) for k in ("phi_energy","tensor_energy","current_energy"))||error("New integer anchors required")
    out=joinpath(root,"paper_phi_phi_J.csv")
    ispath(out) && error("refusing to overwrite measured OPE $out")
    seg=segment_stage(root,meta)
    spaces=build_half_spaces(meta.nm,seg)
    l0=checked_checkpoint(joinpath(root,"blocks","L0","eig.ckpt"),meta,"eig";
        ell=0,expected_dim=spaces[1].dim)
    l1=checked_checkpoint(joinpath(root,"blocks","L1","eig.ckpt"),meta,"eig";
        ell=1,expected_dim=spaces[2].dim)
    phi=pick_state(l0,2,"phi11")
    tensor=pick_state(l0,5,"SO5 14 tensor11")
    current=pick_state(l1,3,"SO5 current11")
    abs(phi.row.energy-receipt["phi_energy"])<1e-6&&abs(tensor.row.energy-receipt["tensor_energy"])<1e-6&&abs(current.row.energy-receipt["current_energy"])<1e-6||error("New half/integer multiplet energies disagree")
    build_policy()
    obs=AngModes(GetDensityObs(meta.nm,2,Matrix{Int}(I,2,2);norm_r2=Float64(meta.nm)))
    q=[0,0,0]
    cpd0=SingleSegCouple(2,1,FilterL2(obs,0),0,q)-
         SingleSegCouple(2,2,FilterL2(obs,0),0,q)
    cpd1=SingleSegCouple(2,1,FilterL2(obs,1),2,q)-
         SingleSegCouple(2,2,FilterL2(obs,1),2,q)
    op0=BuildCompOperator(spaces[1],cpd0)
    op1=BuildCompOperator(spaces[1],spaces[2],cpd1,2)
    op1back=BuildCompOperator(spaces[2],spaces[1],cpd1,2)
    action_policy()
    amp_t=dot(phi.state,op0*tensor.state)
    amp_t_back=dot(tensor.state,op0*phi.state)
    amp_j=dot(current.state,op1*phi.state)
    amp_j_back=dot(phi.state,op1back*current.state)/sqrt(3)
    conjugacy=max(abs(abs(amp_t)-abs(amp_t_back)),abs(abs(amp_j)-abs(amp_j_back)))
    signed_conjugacy=max(abs(amp_t-amp_t_back),abs(amp_j+amp_j_back))
    signed_conjugacy<=1e-7||error("Signed rank0/rank1 conjugacy gate")
    conjugacy<=1e-7 || error("half-sector OPE conjugacy gate failed: $conjugacy")
    normalization>1e-12 || error("invalid vacuum-phi density normalization")
    f_j=sqrt(3)*abs(amp_j)/normalization
    f_t=sqrt(2)*abs(amp_t)/normalization
    if meta.nm in (4,6)&&meta.g==.9437
        abs(f_j-REF_J[meta.nm])<=1e-7 && abs(f_t-REF_T[meta.nm])<=1e-7 || error("lowN OPE reference mismatch")
    end
    mkpath(dirname(out))
    temp=out*".pending.$(getpid())"
    open(temp,"w") do io
        println(io,"N,g,source_sector,phi_L0_index,phi_energy,phi_C2,current_L1_index,current_energy,current_C2,tensor_L0_index,tensor_energy,tensor_C2,dim_L0,dim_L1,amp_phi_to_J_rank1,amp_J_to_phi_rank1_m0,amp_T_to_phi_rank0,density_normalization_R2_N,f_phi_phi_J,f_phi_phi_T,conjugacy_error,maximum_H_residual,maximum_C2_residual,L0_payload_sha256,L1_payload_sha256,status")
        vals=(meta.nm,meta.g,"half_half_weight11",phi.row.index,phi.row.energy,phi.row.c2,
              current.row.index,current.row.energy,current.row.c2,tensor.row.index,
              tensor.row.energy,tensor.row.c2,spaces[1].dim,spaces[2].dim,
              amp_j,amp_j_back,amp_t,normalization,f_j,f_t,conjugacy,
              maximum(r.h_residual for saved in (l0,l1) for r in saved.rows),
              maximum(r.c2_residual for saved in (l0,l1) for r in saved.rows),
              sha(joinpath(root,"blocks","L0","eig.ckpt","payload.jls")),
              sha(joinpath(root,"blocks","L1","eig.ckpt","payload.jls")),
              "validated_raw_finite_N_OPE_estimate")
        println(io,join(vals,','))
    end
    mv(temp,out;force=false)
    report=Dict("N"=>meta.nm,"g"=>meta.g,"radius_squared"=>meta.nm,
        "density_normalization"=>normalization,"normalization_receipt_sha256"=>sha(normalization_path),"signed_conjugacy_error"=>signed_conjugacy,"basis_origin_sha256"=>meta.basis_origin.payload_sha,"old_eigenstates_imported"=>false,
        "f_phi_phi_J"=>f_j,"f_phi_phi_T"=>f_t,"Gamma2_rank1_phi_to_J"=>amp_j,
        "J_factor"=>"sqrt(3)*abs(Gamma2_rank1)/abs(vacuum_phi_Gamma0)",
        "T_factor"=>"sqrt(2)*abs(Gamma2_rank0)/abs(vacuum_phi_Gamma0)",
        "c2_density_phase"=>phase_coefficient(meta.nm),"exchange_parity"=>meta.exchange_parity,
        "interpretation"=>"raw finite-N estimate; no continuum extrapolation", "conjugacy_error"=>conjugacy,
        "source_run_sha256"=>meta.frozen_run_sha,"package_sha256"=>meta.package_sha,
        "runner_sha256"=>meta.production_sha,"model_sha256"=>meta.half_model_sha,
        "csv_sha256"=>sha(out))
    report_path=joinpath(root,"paper_phi_phi_J.toml")
    ispath(report_path) && error("refusing to overwrite report")
    open(report_path,"w") do io; TOML.print(io,report); end
    println("OPE_VALIDATED fJ=$f_j fT=$f_t conjugacy=$conjugacy output=$out")
end

function main_half(args=ARGS)
    length(args) in (8,9)||error("usage: half_tuned.jl segments|block|measure N g OUTPUT LEGACY_BASIS_ROOT INTEGER_ROOT THREADS RUN_PROFILE [L|NORMALIZATION]")
    stage=args[1];nm=parse(Int,args[2]);g=parse(Float64,args[3]);root=abspath(args[4]);source=abspath(args[5]);integer=abspath(args[6]);nth=parse(Int,args[7]);profile=args[8]
    profile==(nm==12 ? "production" : "lowN-test")||error("Wrong explicit profile")
    nth==Threads.nthreads()||error("Julia pool mismatch")
    BUILD_NATIVE[]=parse(Int,get(ENV,"TUNED_BUILD_NATIVE",string(min(nth,nm<=6 ? 2 : 8))))
    BUILD_BLAS[]=parse(Int,get(ENV,"TUNED_BUILD_BLAS",nm<=6 ? "2" : "24"))
    ACTION_THREADS[]=parse(Int,get(ENV,"TUNED_ACTION_THREADS",string(min(nth,nm<=6 ? 2 : 32))))
    1<=BUILD_NATIVE[]<=nth&&1<=ACTION_THREADS[]<=nth||error("Thread policy outside pool")
    root!=source&&root!=integer||error("New half output must be separate")
    LEGACY_BASIS_ROOT[]=source;meta=metadata(source,nm,g,integer);mkpath(root)
    runpath=joinpath(root,"run.ckpt")
    isdir(runpath) ? checked_checkpoint(runpath,meta,"run") : write_checkpoint(runpath,(meta=meta,stage="run"))
    if stage=="segments";segment_stage(root,meta)
    elseif stage=="blocks";blocks_stage(root,meta)
    elseif stage=="block"
        length(args)==9||error("Need L");ell=parse(Int,args[9]);ell in (0,1)||error("Only L0/L1");block_stage(root,meta,ell)
    elseif stage=="measure"
        length(args)==9||error("Need fresh normalization TOML");measure_stage(root,meta,abspath(args[9]))
    else;error("Unknown stage");end
end
abspath(PROGRAM_FILE)==abspath(@__FILE__)&&main_half()
