#!/usr/bin/env julia
# N11 T_F/T_G diagonal continuation from an immutable singlet core receipt.
# Reuses saved integer and half-integer eigensystems; no H/eigensolver calls.

using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
using Printf
include(joinpath(@__DIR__,"ZhouGenerator.jl"))
using .ZhouGenerator
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true

const NM=11
const GSTAR=0.9753477137817606
const COMP_SHA="192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
const GENERATOR_SHA="e3a4b3fcd83e8e42038dd813a55c413852d9d3b84ad71168a81b265951c1fd3a"
const INTEGER_SEG_SHA="1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5"
const INTEGER_L0_SHA="137ccad101e3e483dec8ee1f509b879e3699e3575d61364e49df887910cdeed1"
const TG_ENERGY=16.23878498341567
const HALF_PARITY_SHA="11e3c3b29843a64209ae8a89001b90938ae1d4b374154e26e8601d3b5195b546"
const N5_EXCHANGE_SHA="c88a1b33de1157f333dcd31a3adf8ee95c5de03cdfc74e617f7d245240df7f2a"

sha(path)=bytes2hex(open(sha256,path))
function checked(path;expected=nothing)
    data=joinpath(path,"payload.jls")
    digest=sha(data)
    digest==strip(read(joinpath(path,"sha256.txt"),String)) || error("payload SHA mismatch $path")
    expected===nothing || digest==expected || error("payload identity mismatch $path")
    open(deserialize,data),digest
end
function check_index(path,payload)
    idx=joinpath(path,"index.jls")
    sha(idx)==strip(read(joinpath(path,"index.sha256.txt"),String)) || error("index SHA mismatch $path")
    saved=open(deserialize,idx)
    saved.energy==payload.energy && saved.vector_shape==size(payload.vectors) ||
        error("eigen index mismatch $path")
end
function csv_rows(path)
    lines=readlines(path)
    length(lines)>=2 || error("empty CSV $path")
    names=Symbol.(split(lines[1],','))
    [Dict(names .=> split(line,',';keepempty=true)) for line in lines[2:end]]
end
function atomic_write(path,body)
    ispath(path)&&error("refuse overwrite $path")
    temp=path*".pending.$(getpid())"
    try
        write(temp,body);mv(temp,path;force=false)
    finally
        isfile(temp)&&rm(temp;force=true)
    end
end
csv_line(items)=join(string.(items),",")*"\n"
function parity(leg,space,expected)
    image=PermFirstSecondSegs(space,leg.state)
    p=dot(leg.state,image)
    residual=norm(image-p*leg.state)
    abs(p-expected)<1e-6 && residual<1e-6 || error("tensor raw exchange parity gate failed $(leg.label)")
    p,residual
end
function select_integer(saved,result)
    hits=[i for i in eachindex(saved.energy) if
          abs(result.rows[i].c2-5)<1e-4 && abs(saved.energy[i]-TG_ENERGY)<1e-6]
    length(hits)==1 || error("T_G identity not unique")
    i=only(hits); row=result.rows[i]
    row.rh<1e-6 && row.rc<1e-6 || error("T_G H/C2 residual failed")
    (label="T_G",index=i,energy=saved.energy[i],c2=row.c2,
     rh=row.rh,rc=row.rc,state=Vector{Float64}(saved.vectors[:,i]))
end
function select_half(saved,expected_energy)
    hits=[r for r in saved.rows if abs(r.c2-5)<1e-4 &&
          abs(r.energy-expected_energy)<1e-6]
    length(hits)==1 || error("T_F identity not unique")
    row=only(hits)
    row.h_residual<1e-6 && row.c2_residual<1e-6 || error("T_F H/C2 residual failed")
    (label="T_F",index=row.index,energy=row.energy,c2=row.c2,
     rh=row.h_residual,rc=row.c2_residual,
     state=Vector{Float64}(saved.vectors[:,row.index]))
end

function main(args)
    length(args)==8 || error("usage: run_n11_singlet_tensor.jl FROZEN_ROOT HALF_ROOT CORE_ROOT NEW_OUTPUT_ROOT HALF_SEG_SHA HALF_L0_SHA T_F_ENERGY HALF_PARITY_CSV")
    FuzzifiED.NumThreads=Threads.nthreads()
    frozen,half,core,out=abspath.(args[1:4])
    half_seg_sha,half_l0_sha=args[5:6];tf_energy=parse(Float64,args[7])
    parity_csv=abspath(args[8])
    !ispath(out) || error("tensor output root must be new")
    sha(joinpath(dirname(pathof(FuzzifiED)),"so3lver","core","comp_operator.jl"))==COMP_SHA ||
        error("loaded CompOperator source mismatch")
    sha(joinpath(@__DIR__,"ZhouGenerator.jl"))==GENERATOR_SHA || error("candidate module mismatch")
    sha(parity_csv)==HALF_PARITY_SHA || error("half role parity receipt SHA mismatch")
    core_manifest=readlines(joinpath(core,"SHA256SUMS"))
    length(core_manifest)==2 || error("core manifest incomplete")
    for line in core_manifest
        digest,name=split(strip(line);limit=2)
        sha(joinpath(core,strip(name)))==digest || error("core receipt SHA mismatch $name")
    end
    core_rows=csv_rows(joinpath(core,"core_raw_candidate_responses.csv"))
    calrows=csv_rows(joinpath(core,"core_singlet_calibration.csv"))
    length(core_rows)==2 && length(calrows)==1 || error("core response count mismatch")
    cal=only(calrows)
    cal[:status]=="finite_N11_singlet_core_tensor_pending_not_CFT_OPE" ||
        error("core physics status is not accepted for tensor continuation")
    parse(Int,cal[:N])==NM && abs(parse(Float64,cal[:g])-GSTAR)<1e-14 ||
        error("wrong core model point")
    core_rows[1][:candidate]=="density_squared" &&
    core_rows[2][:candidate]=="symplectic_pair_squared" || error("core candidate order mismatch")
    beta=[parse(Float64,cal[:beta_rho]),parse(Float64,cal[:beta_pair])]
    v0=[parse(Float64,r[:vacuum_expectation]) for r in core_rows]
    Zraw=parse(Float64,cal[:Z_S_raw]);Zaligned=parse(Float64,cal[:Z_S_aligned])
    abs(abs(Zraw)-1)<1e-8 && abs(Zaligned-1)<1e-8 || error("core signed normalization mismatch")

    segments,intsegsha=checked(joinpath(frozen,"segment_spaces.ckpt");expected=INTEGER_SEG_SHA)
    seg=segments.spaces[1]
    intspace=BuildCompSpace([seg,seg],[22,0,0],0)
    intspace.dim==1280172 || error("integer T_G space dimension mismatch")
    intpath=joinpath(frozen,"blocks","s0_s0_L0","eig.ckpt")
    integ,intsha=checked(intpath;expected=INTEGER_L0_SHA)
    check_index(intpath,integ)
    intresult,_=checked(joinpath(frozen,"blocks","s0_s0_L0","result_h.ckpt"))
    TG=select_integer(integ,intresult)
    pG,rG=parity(TG,intspace,1.0)
    halfseg,hsegsha=checked(joinpath(half,"segment.ckpt");expected=half_seg_sha)
    halfseg.meta.nm==NM && abs(halfseg.meta.g-GSTAR)<1e-14 || error("wrong half segment model point")
    halfspace=BuildCompSpace([halfseg.segment,halfseg.segment],[22,0,2],0)
    halfspace.dim==3274744 || error("half T_F space dimension mismatch")
    halfpath=joinpath(half,"blocks","L0","eig.ckpt")
    halfeig,halfsha=checked(halfpath;expected=half_l0_sha)
    check_index(halfpath,halfeig)
    TF=select_half(halfeig,tf_energy)
    pF,rF=parity(TF,halfspace,-1.0)
    role_rows=[r for r in csv_rows(parity_csv) if parse(Int,r[:N])==NM &&
               parse(Int,r[:L])==0 && parse(Int,r[:index])==TF.index]
    length(role_rows)==1 || error("half T_F role receipt not unique")
    role=only(role_rows)
    abs(parse(Float64,role[:energy])-TF.energy)<1e-7 &&
    abs(parse(Float64,role[:C2])-TF.c2)<1e-6 &&
    abs(parse(Float64,role[:raw_segment_exchange])-pF)<1e-6 &&
    abs(parse(Float64,role[:four_flavor_Fock_exchange])-1.0)<1e-6 &&
    parse(Float64,role[:parity_residual])<1e-6 ||
        error("accepted N11 half T_F raw/physical exchange role mismatch")
    FuzzifiED.ObsNormRadSq=Float64(NM)
    cand=generator_candidates(NM;rank=0)
    dg=zeros(Float64,2);df=zeros(Float64,2)
    started=time()
    for i in 1:2
        term=getproperty(cand,i==1 ? :density_squared : :symplectic_pair_squared)
        opG=BuildCompOperator(intspace,term)
        dg[i]=dot(TG.state,opG*TG.state)
        opG=nothing;GC.gc()
        opF=BuildCompOperator(halfspace,term)
        df[i]=dot(TF.state,opF*TF.state)
        opF=nothing;GC.gc()
        println("N11_TENSOR_CANDIDATE i=$i TF=$(df[i]) TG=$(dg[i])")
        flush(stdout)
    end
    mkpath(out)
    raw=csv_line(("N","g","candidate","T_F_diagonal","T_G_diagonal","core_vacuum_expectation","core_beta","T_F_energy","T_G_energy","T_F_C2","T_G_C2","T_F_raw_segment_exchange","T_F_four_flavor_X","T_G_raw_segment_exchange","T_F_H_residual","T_G_H_residual","T_F_C2_residual","T_G_C2_residual","integer_L0_sha","half_L0_sha","half_segment_sha","half_role_parity_sha","N5_exchange_evidence_sha","operator_source_sha","status"))
    for i in 1:2
        raw*=csv_line((NM,GSTAR,core_rows[i][:candidate],df[i],dg[i],v0[i],beta[i],
            TF.energy,TG.energy,TF.c2,TG.c2,pF,
            parse(Float64,role[:four_flavor_Fock_exchange]),pG,
            TF.rh,TG.rh,TF.rc,TG.rc,intsha,halfsha,hsegsha,
            HALF_PARITY_SHA,N5_EXCHANGE_SHA,GENERATOR_SHA,
            "raw_finite_N_matrix_element_not_CFT_OPE"))
    end
    rawpath=joinpath(out,"tensor_raw_candidate_diagonals.csv")
    atomic_write(rawpath,raw)
    vacuum_center=dot(beta,v0)
    centeredF=dot(beta,df)-vacuum_center
    centeredG=dot(beta,dg)-vacuum_center
    fg_split=abs(centeredF-centeredG)
    status=fg_split<1e-7 ? "finite_N11_STT_FG_diagonal_consistent_not_CFT_OPE" :
                        "BLOCKED_FG_COMPONENT_SPLIT"
    fields=("N","g","beta_rho","beta_pair","vacuum_expectation_Os","T_F_diagonal_centered","T_G_diagonal_centered","FG_split","Z_S_raw","Z_S_aligned","signed_STT_TF_raw","signed_STT_TG_raw","signed_STT_TF_aligned","signed_STT_TG_aligned","T_F_raw_segment_exchange","T_F_four_flavor_X","T_G_raw_segment_exchange","core_calibration_sha","tensor_raw_sha","integer_L0_sha","half_L0_sha","half_segment_sha","half_role_parity_sha","elapsed_seconds","status")
    vals=(NM,GSTAR,beta[1],beta[2],vacuum_center,centeredF,centeredG,fg_split,
          Zraw,Zaligned,centeredF/Zraw,centeredG/Zraw,
          centeredF/Zaligned,centeredG/Zaligned,pF,
          parse(Float64,role[:four_flavor_Fock_exchange]),pG,
          sha(joinpath(core,"core_singlet_calibration.csv")),sha(rawpath),
          intsha,halfsha,hsegsha,HALF_PARITY_SHA,time()-started,status)
    calpath=joinpath(out,"tensor_STT_calibration.csv")
    atomic_write(calpath,csv_line(fields)*csv_line(vals))
    atomic_write(joinpath(out,"STATUS"),status*"\n")
    atomic_write(joinpath(out,"SHA256SUMS"),
        sha(rawpath)*"  tensor_raw_candidate_diagonals.csv\n"*
        sha(calpath)*"  tensor_STT_calibration.csv\n")
    println("N11_TENSOR status=$status centeredF=$centeredF centeredG=$centeredG split=$fg_split Zraw=$Zraw elapsed=$(time()-started)")
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main(ARGS)
