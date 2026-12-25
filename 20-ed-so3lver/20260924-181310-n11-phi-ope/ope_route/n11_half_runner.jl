#!/usr/bin/env julia
# Restartable N11 SO5 (sA,sB)=(1/2,1/2), weight(1,1) phi/J/T calculation.
# Stages: segments | block 0 | block 1 | measure. Frozen checkpoints are read-only.

using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
using Printf

include(joinpath(@__DIR__, "n11_half_model.jl"))

const COMP_SHA = "192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
const FROZEN_RUNNER_SHA = "83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf"
const GSTAR = 0.9753477137817606
const REF_ENERGY = (phi=14.843172891728013, current=17.094447525264314,
                    tensor=16.23878498341567)
const FORMAT = "zhou-so5-n11-half-weight11-ope-v1"

sha(path) = bytes2hex(open(sha256, path))

function metadata(source)
    comp = joinpath(dirname(pathof(FuzzifiED)), "so3lver", "core", "comp_operator.jl")
    sha(comp) == COMP_SHA || error("loaded SO3lver CompOperator differs from freeze")
    sha(joinpath(source,"scripts","run_so5_resume.jl")) == FROZEN_RUNNER_SHA ||
        error("frozen runner checksum mismatch")
    runroot=joinpath(source,"checkpoints","n11_gstar_k40")
    run=checked_source_payload(joinpath(runroot,"run.ckpt"))
    run.meta.nm==11 && run.meta.g==GSTAR && run.meta.runner_sha==FROZEN_RUNNER_SHA ||
        error("frozen N11 run identity mismatch")
    return (format=FORMAT,nm=11,g=GSTAR,segment_spin2=(1,1),
            segment_weight2=(1,1),total_sector=(22,0,2),
            target_L=(0,1),source_comp_sha=COMP_SHA,
            frozen_runner_sha=FROZEN_RUNNER_SHA,
            half_model_sha=sha(joinpath(@__DIR__,"n11_half_model.jl")),
            production_sha=sha(@__FILE__),frozen_run_sha=sha(joinpath(runroot,"run.ckpt","payload.jls")),
            julia_version=string(VERSION),element_type="Float64")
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
        length(payload.rows)==length(payload.energy) || error("eigen row count mismatch")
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
    path=joinpath(root,"segment.ckpt")
    if isdir(path)
        payload=checked_checkpoint(path,meta,"segment")
        println("SEGMENT_RESUME bytes=$(filesize(joinpath(path,"payload.jls")))")
        return payload.segment
    end
    logstage(root,"segment","begin")
    started=time()
    seg=build_half_segment(11)
    dims=ntuple(i->begin
        space=BuildCompSpace([seg,seg],[22,0,2],2(i-1))
        d=space.dim
        space=nothing
        GC.gc()
        d
    end,2)
    dims==DIMS[11] || error("N11 half-sector dimension mismatch $dims")
    write_checkpoint(path,(meta=meta,stage="segment",segment=seg,dims=dims))
    logstage(root,"segment","done";detail="seconds=$(time()-started) dims=$dims bytes=$(filesize(joinpath(path,"payload.jls")))")
    println("SEGMENT_SAVED dims=$dims bytes=$(filesize(joinpath(path,"payload.jls"))) seconds=$(time()-started)")
    return seg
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
    local energy, vectors, gap, requested
    for nev in (16,24,32)
        requested=nev
        logstage(root,"eigsolve","begin";ell,detail="nev=$nev")
        begun=time()
        en, vec=GetEigensystem(H,nev;issymmetric=true,tol=1e-9)
        order=sortperm(real.(en))
        energy=Float64.(real.(en[order]))
        vectors=Matrix{Float64}(vec[:,order])
        gap=length(energy)>1 ? energy[end]-energy[end-1] : Inf
        logstage(root,"eigsolve","done";ell,
            detail="seconds=$(time()-begun) requested=$nev returned=$(length(energy)) gap=$gap")
        gap>1e-6 && break
        println("BOUNDARY_CLUSTER_OPEN L=$ell requested=$nev gap=$gap")
    end
    gap>1e-6 || error("N11 half-sector eigen-window boundary cluster remains open")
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
            error("N11 half-sector H/C2/norm gate failed L=$ell i=$i H=$rh C=$rc norm=$state_norm")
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
    println("EIG_SAVED L=$ell D=$(space.dim) k=$(length(energy)) gap=$gap maxH=$(maximum(r.h_residual for r in rows)) maxC2=$(maximum(r.c2_residual for r in rows)) bytes=$(filesize(joinpath(path,"payload.jls")))")
    nothing
end

function block_stage(root,meta,ell)
    seg=segment_stage(root,meta)
    space=BuildCompSpace([seg,seg],[22,0,2],2ell)
    space.dim==DIMS[11][ell+1] || error("half-sector dimension mismatch L=$ell")
    hterms,c2terms=build_half_terms(11,GSTAR)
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

function pick_state(saved,casimir,label)
    candidates=filter(r->abs(r.c2-casimir)<1e-4,saved.rows)
    isempty(candidates) && error("missing $label C2=$casimir in saved window")
    selected=first(candidates)
    return (row=selected,state=saved.vectors[:,selected.index])
end

function measure_stage(root,meta,normalization)
    out=joinpath(root,"paper_phi_phi_J.csv")
    ispath(out) && error("refusing to overwrite measured OPE $out")
    seg=segment_stage(root,meta)
    spaces=build_half_spaces(11,seg)
    l0=checked_checkpoint(joinpath(root,"blocks","L0","eig.ckpt"),meta,"eig";
        ell=0,expected_dim=spaces[1].dim)
    l1=checked_checkpoint(joinpath(root,"blocks","L1","eig.ckpt"),meta,"eig";
        ell=1,expected_dim=spaces[2].dim)
    phi=pick_state(l0,2,"phi11")
    tensor=pick_state(l0,5,"SO5 14 tensor11")
    current=pick_state(l1,3,"SO5 current11")
    abs(phi.row.energy-REF_ENERGY.phi)<1e-6 &&
    abs(tensor.row.energy-REF_ENERGY.tensor)<1e-6 &&
    abs(current.row.energy-REF_ENERGY.current)<1e-6 ||
        error("N11 target energy identity mismatch")
    obs=AngModes(GetDensityObs(11,2,Matrix{Int}(I,2,2);norm_r2=11.0))
    q=[0,0,0]
    cpd0=SingleSegCouple(2,1,FilterL2(obs,0),0,q)-
         SingleSegCouple(2,2,FilterL2(obs,0),0,q)
    cpd1=SingleSegCouple(2,1,FilterL2(obs,1),2,q)-
         SingleSegCouple(2,2,FilterL2(obs,1),2,q)
    op0=BuildCompOperator(spaces[1],cpd0)
    op1=BuildCompOperator(spaces[1],spaces[2],cpd1,2)
    op1back=BuildCompOperator(spaces[2],spaces[1],cpd1,2)
    amp_t=dot(phi.state,op0*tensor.state)
    amp_t_back=dot(tensor.state,op0*phi.state)
    amp_j=dot(current.state,op1*phi.state)
    amp_j_back=dot(phi.state,op1back*current.state)/sqrt(3)
    conjugacy=max(abs(abs(amp_t)-abs(amp_t_back)),abs(abs(amp_j)-abs(amp_j_back)))
    conjugacy<=1e-7 || error("half-sector OPE conjugacy gate failed: $conjugacy")
    normalization>1e-12 || error("invalid vacuum-phi density normalization")
    f_j=sqrt(3)*abs(amp_j)/normalization
    f_t=sqrt(2)*abs(amp_t)/normalization
    mkpath(dirname(out))
    temp=out*".pending.$(getpid())"
    open(temp,"w") do io
        println(io,"N,g,source_sector,phi_L0_index,phi_energy,phi_C2,current_L1_index,current_energy,current_C2,tensor_L0_index,tensor_energy,tensor_C2,dim_L0,dim_L1,amp_phi_to_J_rank1,amp_J_to_phi_rank1_m0,amp_T_to_phi_rank0,density_normalization_R2_11,f_phi_phi_J,f_phi_phi_T,conjugacy_error,maximum_H_residual,maximum_C2_residual,L0_payload_sha256,L1_payload_sha256,status")
        vals=(11,GSTAR,"half_half_weight11",phi.row.index,phi.row.energy,phi.row.c2,
              current.row.index,current.row.energy,current.row.c2,tensor.row.index,
              tensor.row.energy,tensor.row.c2,spaces[1].dim,spaces[2].dim,
              amp_j,amp_j_back,amp_t,normalization,f_j,f_t,conjugacy,
              maximum(r.h_residual for saved in (l0,l1) for r in saved.rows),
              maximum(r.c2_residual for saved in (l0,l1) for r in saved.rows),
              sha(joinpath(root,"blocks","L0","eig.ckpt","payload.jls")),
              sha(joinpath(root,"blocks","L1","eig.ckpt","payload.jls")),
              "validated_finite_size_paper_normalized_OPE_estimate")
        println(io,join(vals,','))
    end
    mv(temp,out;force=false)
    println("OPE_VALIDATED fJ=$f_j fT=$f_t conjugacy=$conjugacy output=$out")
end

function main_n11(args)
    length(args) in (4,5) || error("usage: n11_half_runner.jl segments|block|measure checkpoint-root frozen-root threads [L|normalization]")
    stage=args[1]; root=abspath(args[2]); source=abspath(args[3])
    nth=parse(Int,args[4]); nth>=1 || error("positive threads required")
    FuzzifiED.NumThreads=nth
    meta=metadata(source)
    if stage=="segments"
        segment_stage(root,meta)
    elseif stage=="block"
        length(args)==5 || error("block stage needs L")
        ell=parse(Int,args[5]); ell in (0,1) || error("L must be 0 or 1")
        block_stage(root,meta,ell)
    elseif stage=="measure"
        length(args)==5 || error("measure stage needs vacuum-phi normalization")
        measure_stage(root,meta,parse(Float64,args[5]))
    else
        error("unknown stage $stage")
    end
end

main_n11(ARGS)
