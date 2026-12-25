#!/usr/bin/env julia
# Minimal read-only N10 Zhou response for B_rho and B_Delta at l=0,2.
# It does not reconstruct H or solve any eigensystem. Always saves raw actions
# before any primary-isolation or historical comparison gate is evaluated.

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
const COMP_SHA="192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
const GENERATOR_SHA="e3a4b3fcd83e8e42038dd813a55c413852d9d3b84ad71168a81b265951c1fd3a"
const ATLAS_SHA="9a5e0682fa271a28a21ec95ba3eeeceec53e2bb1526510ba037740cb61b7331e"
const INPUT_HASHES=(integer_L0="09b96524a33ca7d8dc97e833995d41289ef4cb2732981a23dfc5bd44d452a023",
    integer_L2="232c0ce1989dc853e81e7e67dd48c00b9d5c19bdbad6d0bf20f8eb98b801af00",
    half_segment="caf52bbd0c4b9de58977a5a8b3d3c7e2705687ddf67b96402709b308554e9c47",
    half_L0="1f861c590b26cb9ec8251bef546fde5a372375f284c29e3f5ea6d7fd43f88c65")
const OLD=(beta_rho=1833.6660142061571,beta_pair=-712.2060113573116,
           sss=4.950466272919158,stt=1.8844512213315738,
           condition=10.748634698365509)

sha(path)=bytes2hex(open(sha256,path))
function checked(path;expected=nothing)
    data=joinpath(path,"payload.jls")
    actual=sha(data)
    actual==strip(read(joinpath(path,"sha256.txt"),String)) || error("SHA receipt failed $path")
    expected===nothing || actual==expected || error("input identity mismatch $path")
    open(deserialize,data),actual
end
function atomic_text(path,text)
    mkpath(dirname(path));ispath(path)&&error("refusing overwrite $path")
    temp=path*".pending.$(getpid())"
    try
        write(temp,text)
        mv(temp,path;force=false)
    finally
        isfile(temp)&&rm(temp;force=true)
    end
end
function check_index(path,payload)
    idx=joinpath(path,"index.jls")
    sha(idx)==strip(read(joinpath(path,"index.sha256.txt"),String)) || error("index SHA mismatch $path")
    index=open(deserialize,idx)
    index.energy==payload.energy && index.vector_shape==size(payload.vectors) ||
        error("index/eigensystem disagreement $path")
end
function load_frozen_block(root,key,expected)
    path=joinpath(root,"blocks",key,"eig.ckpt")
    eig,digest=checked(path;expected)
    check_index(path,eig)
    result,_=checked(joinpath(root,"blocks",key,"result_h.ckpt"))
    length(result.rows)==length(eig.energy) || error("result/eig count mismatch $key")
    rows=NamedTuple[]
    for (i,row) in enumerate(result.rows)
        row.energy==eig.energy[i] || error("result/eig energy mismatch $key/$i")
        push!(rows,(index=i,energy=row.energy,c2=row.c2,
                    h_residual=row.rh,c2_residual=row.rc,state_norm=row.norm))
    end
    merge(eig,(rows=rows,)),digest
end
function select_state(saved,ell,c2,energy,label)
    matches=filter(r->abs(r.c2-c2)<1e-4 && abs(r.energy-energy)<1e-6,saved.rows)
    length(matches)==1 || error("target $label not unique")
    row=only(matches)
    v=Vector{Float64}(saved.vectors[:,row.index])
    abs(norm(v)-1)<1e-6 && row.h_residual<1e-6 && row.c2_residual<1e-6 ||
        error("state quality gate failed $label")
    (label=label,row=row,state=v,ell=ell)
end
function state_with_phase(leg,phase)
    abs(abs(phase)-1)<1e-10 || error("phase is not unit")
    merge(leg,(state=phase*leg.state,))
end
function csv_value(value)
    string(value)
end
function csv_line(values)
    join(csv_value.(values),",")*"\n"
end
function stable_real(value,label;tol=1e-8)
    abs(imag(value))<=tol*max(abs(value),1.0) || error("imaginary leakage $label=$value")
    real(value)
end

function main(args)
    length(args)==5 || error("usage: run_n10_singlet_response.jl frozen-checkpoint half-checkpoint atlas-summary output-root threads")
    frozen=abspath(args[1]);halfroot=abspath(args[2]);atlas=abspath(args[3]);out=abspath(args[4]);nth=parse(Int,args[5])
    nth>=1 || error("positive threads required")
    FuzzifiED.NumThreads=nth
    comp=joinpath(dirname(pathof(FuzzifiED)),"so3lver","core","comp_operator.jl")
    sha(comp)==COMP_SHA || error("loaded CompOperator differs from frozen source")
    sha(joinpath(@__DIR__,"ZhouGenerator.jl"))==GENERATOR_SHA || error("candidate adapter SHA mismatch")
    sha(atlas)==ATLAS_SHA || error("immutable density normalization receipt mismatch")
    !ispath(out) || error("output-root must be new")
    mkpath(out)
    segments,_=checked(joinpath(frozen,"segment_spaces.ckpt"))
    run,_=checked(joinpath(frozen,"run.ckpt"))
    run.meta.nm==10 && run.meta.g==0.9437 || error("wrong frozen model point")
    segs=segments.spaces
    sp0=BuildCompSpace([segs[1],segs[1]],[20,0,0],0)
    sp2=BuildCompSpace([segs[1],segs[1]],[20,0,0],4)
    eig0,h0=load_frozen_block(frozen,"s0_s0_L0",INPUT_HASHES.integer_L0)
    eig2,h2=load_frozen_block(frozen,"s0_s0_L2",INPUT_HASHES.integer_L2)
    eig0.dim==sp0.dim && eig2.dim==sp2.dim || error("integer CompSpace dimension mismatch")
    halfsegment,hseg=checked(joinpath(halfroot,"segment.ckpt");expected=INPUT_HASHES.half_segment)
    halfspace=BuildCompSpace([halfsegment.segment,halfsegment.segment],[20,0,2],0)
    half0,hhalf=checked(joinpath(halfroot,"blocks","L0","eig.ckpt");expected=INPUT_HASHES.half_L0)
    check_index(joinpath(halfroot,"blocks","L0","eig.ckpt"),half0)
    halfspace.dim==half0.dim || error("half CompSpace dimension mismatch")
    vacuum=select_state(eig0,0,0,13.317396353877918,"vacuum")
    singlet=select_state(eig0,0,0,17.915367585776522,"S")
    phi=select_state(eig0,0,2,14.267767806626628,"phi00")
    stress=select_state(eig2,2,0,18.189263577009903,"stress")
    tg=select_state(eig0,0,5,15.684566128909607,"T_G")
    tf=select_state(half0,0,5,15.68456612890957,"T_F")
    for leg in (vacuum,singlet,phi,stress,tg,tf)
        space=leg.label=="stress" ? sp2 : leg.label=="T_F" ? halfspace : sp0
        pv=PermFirstSecondSegs(space,leg.state)
        p=dot(leg.state,pv)
        required=leg.label=="phi00" ? -1.0 : 1.0
        abs(p-required)<1e-6 && norm(pv-p*leg.state)<1e-6 ||
            error("exchange-parity gate failed $(leg.label) P=$p")
    end

    # Same microscopic gauge as the September adapter: VVS and vacuum-to-V positive.
    FuzzifiED.ObsNormRadSq=10.0
    density=AngModes(GetDensityObs(10,2,Matrix{Int}(I,2,2);norm_r2=10.0))
    q=[0,0,0]
    phi_cpd=SingleSegCouple(2,1,FilterL2(density,0),0,q)-
            SingleSegCouple(2,2,FilterL2(density,0),0,q)
    phi_op=BuildCompOperator(sp0,phi_cpd)
    a=dot(phi.state,phi_op*vacuum.state);abs(a)>1e-12 || error("vacuum-to-V phase anchor vanished")
    phi=state_with_phase(phi,sign(a))
    a=dot(phi.state,phi_op*singlet.state);abs(a)>1e-12 || error("VVS phase anchor vanished")
    singlet=state_with_phase(singlet,sign(a))
    vacuum_to_phi=dot(phi.state,phi_op*vacuum.state)
    vvs=dot(phi.state,phi_op*singlet.state)
    abs(vacuum_to_phi-0.26132676975245217)<1e-8 || error("vector normalization mismatch")
    vvs>0 || error("VVS sign anchor failed")
    phi_op=nothing;GC.gc()

    names=("density_squared","symplectic_pair_squared")
    b0=zeros(Float64,2);bs=zeros(Float64,2);stress_response=zeros(Float64,2)
    v0=zeros(Float64,2);ss=zeros(Float64,2);tgdiag=zeros(Float64,2);tfdiag=zeros(Float64,2)
    action_norm=zeros(Float64,2);hermiticity=zeros(Float64,2)
    candidates0=generator_candidates(10;rank=0)
    candidates2=generator_candidates(10;rank=2)
    for i in 1:2
        term0=getproperty(candidates0,i==1 ? :density_squared : :symplectic_pair_squared)
        op0=BuildCompOperator(sp0,term0)
        image0=op0*vacuum.state
        b0[i]=norm(image0)
        bs[i]=stable_real(dot(singlet.state,image0),"B$(i) S response")
        v0[i]=stable_real(dot(vacuum.state,image0),"B$i vacuum")
        ss[i]=stable_real(dot(singlet.state,op0*singlet.state),"B$i S diagonal")
        tgdiag[i]=stable_real(dot(tg.state,op0*tg.state),"B$i T_G diagonal")
        hermiticity[i]=abs(dot(vacuum.state,op0*singlet.state)-bs[i])
        op0=nothing;term0=nothing;GC.gc()

        term2=getproperty(candidates2,i==1 ? :density_squared : :symplectic_pair_squared)
        op2=BuildCompOperator(sp0,sp2,term2,4)
        image2=op2*vacuum.state
        stress_response[i]=stable_real(dot(stress.state,image2),"B$i stress response")
        action_norm[i]=hypot(b0[i],norm(image2))
        op2=nothing;term2=nothing;GC.gc()

        termhalf=getproperty(candidates0,i==1 ? :density_squared : :symplectic_pair_squared)
        ophalf=BuildCompOperator(halfspace,termhalf)
        tfdiag[i]=stable_real(dot(tf.state,ophalf*tf.state),"B$i T_F diagonal")
        ophalf=nothing;termhalf=nothing;GC.gc()
        println("CANDIDATE_DONE $i $(names[i]) stress=$(stress_response[i]) S=$(bs[i]) norm=$(action_norm[i])")
        flush(stdout)
    end
    raw=csv_line(("candidate","stress_raw","singlet_raw","action_norm","vacuum_expectation","S_diagonal","T_F_diagonal","T_G_diagonal","scalar_image_norm","hermiticity_error","frozen_L0_sha","frozen_L2_sha","half_L0_sha","candidate_source_sha","status"))
    for i in 1:2
        raw*=csv_line((names[i],stress_response[i],bs[i],action_norm[i],v0[i],ss[i],tfdiag[i],tgdiag[i],b0[i],hermiticity[i],h0,h2,hhalf,GENERATOR_SHA,"validated_raw_matrix_elements_not_CFT_OPE"))
    end
    atomic_text(joinpath(out,"raw_candidate_responses.csv"),raw)

    # Independent common-phase alignment as in the external blind protocol.
    stress_phase=sign(first(filter(x->abs(x)>1e-14,stress_response)))
    singlet_phase=sign(first(filter(x->abs(x)>1e-14,bs)))
    rs=stress_phase.*stress_response
    rS=singlet_phase.*bs
    R=[rs[1] rs[2];rS[1] rS[2]]
    scaled=R*Diagonal(1.0./action_norm)
    rownorm=[norm(scaled[i,:]) for i in 1:2]
    condition=cond(Diagonal(1.0./rownorm)*scaled)
    beta=R\[0.0,1.0]
    stress_null=abs(dot(rs,beta))/max(norm(rs)*norm(beta),eps())
    unit_S=dot(rS,beta)
    scales=[0.7,1.3]
    beta_replay=(R*Diagonal(scales))\[0.0,1.0]
    replay=norm(beta-Diagonal(scales)*beta_replay)/max(norm(beta),eps())
    vacuum_center=dot(beta,v0)
    sss=dot(beta,ss)-vacuum_center
    stt_f=dot(beta,tfdiag)-vacuum_center
    stt_g=dot(beta,tgdiag)-vacuum_center
    stt_split=abs(stt_f-stt_g)
    beta_error=max(abs(beta[1]-OLD.beta_rho),abs(beta[2]-OLD.beta_pair))
    sss_error=abs(sss-OLD.sss)
    stt_error=max(abs(stt_f-OLD.stt),abs(stt_g-OLD.stt))
    gates=(maximum(hermiticity)<1e-7,condition<1e5,stress_null<1e-8,abs(unit_S-1)<1e-8,replay<1e-8,
           stt_split<1e-8,beta_error<1e-6,sss_error<1e-7,stt_error<1e-7)
    status=all(gates) ? "validated_finite_size_candidate_historical_match_cross_STT_pending" : "BLOCKED_RAW_ONLY"
    fields=("N","g","beta_rho","beta_pair","R_stress_rho","R_stress_pair","R_S_rho","R_S_pair",
            "response_stress_phase","response_S_phase","normalized_condition","stress_null_residual","unit_S_overlap",
            "candidate_rescaling_replay_error","vacuum_expectation_Os","SSS_centered","STT_TF_centered","STT_TG_centered",
            "STT_FG_split","old_beta_rho","old_beta_pair","old_SSS","old_STT","beta_abs_error","SSS_abs_error","STT_max_abs_error",
            "vacuum_to_phi","VVS_signed","raw_sha256","status")
    vals=(10,0.9437,beta[1],beta[2],rs[1],rs[2],rS[1],rS[2],stress_phase,singlet_phase,
          condition,stress_null,unit_S,replay,vacuum_center,sss,stt_f,stt_g,stt_split,
          OLD.beta_rho,OLD.beta_pair,OLD.sss,OLD.stt,beta_error,sss_error,stt_error,
          vacuum_to_phi,vvs,sha(joinpath(out,"raw_candidate_responses.csv")),status)
    atomic_text(joinpath(out,"singlet_response.csv"),csv_line(fields)*csv_line(vals))
    atomic_text(joinpath(out,"STATUS"),status*"\n")
    println("SINGLET_RESPONSE status=$status beta=$beta condition=$condition null=$stress_null SSS=$sss STT_F=$stt_f STT_G=$stt_g")
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main(ARGS)
