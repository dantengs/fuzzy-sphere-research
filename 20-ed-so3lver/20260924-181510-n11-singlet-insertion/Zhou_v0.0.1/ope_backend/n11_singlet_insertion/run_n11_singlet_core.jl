#!/usr/bin/env julia
# Read-only N11 stress/S singlet response. No H construction or eigensolve.
# Saves raw B_rho/B_Delta actions before β/isolation gates. T_F/T_G is a later
# independent stage after its half-integer checkpoint is complete.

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
const RUNNER_SHA="83f127cd2994b7520a73acecdac11b3f17cac979a48c84df9e3e57e492747aaf"
const GENERATOR_SHA="e3a4b3fcd83e8e42038dd813a55c413852d9d3b84ad71168a81b265951c1fd3a"
const INPUT_SHA=(segment="1c502da9c71827746a4a3783976461554b0010bfabdd373b5dc812e5cecd8cb5",
    L0="137ccad101e3e483dec8ee1f509b879e3699e3575d61364e49df887910cdeed1",
    L2="f8f9506b7a5cb7ba5311e3de2412ea68b8254b8e5db328f87c78efd6f3f98294",
    spectrum="11a66591e78fd557a48d4892784ce1afb02f7019ab753449226328dab5b8f70b")
const ENERGY=(vac=13.907015245143073,phi=14.843172891728013,
    tg=16.23878498341567,S=18.404368219571314,
    stress=18.688167513632916)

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
    index=open(deserialize,idx)
    index.energy==payload.energy && index.vector_shape==size(payload.vectors) ||
        error("index/vector/energy disagreement $path")
end
function load_block(root,key,expected)
    eigpath=joinpath(root,"blocks",key,"eig.ckpt")
    eig,digest=checked(eigpath;expected)
    check_index(eigpath,eig)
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
    hits=filter(r->abs(r.c2-c2)<1e-4 && abs(r.energy-energy)<1e-6,saved.rows)
    length(hits)==1 || error("target $label not unique; hits=$(length(hits))")
    row=only(hits)
    v=Vector{Float64}(saved.vectors[:,row.index])
    abs(norm(v)-1)<1e-6 && row.h_residual<1e-6 && row.c2_residual<1e-6 ||
        error("state H/C2/norm gate failed $label")
    (label=label,row=row,state=v,ell=ell)
end
function parity_gate(leg,space,expected)
    image=PermFirstSecondSegs(space,leg.state)
    p=dot(leg.state,image)
    residual=norm(image-p*leg.state)
    abs(p-expected)<1e-6 && residual<1e-6 ||
        error("exchange parity gate failed $(leg.label): P=$p residual=$residual")
    (value=p,residual=residual)
end
function atomic_write(path,body)
    ispath(path) && error("refusing overwrite $path")
    temp=path*".pending.$(getpid())"
    try
        write(temp,body)
        mv(temp,path;force=false)
    finally
        isfile(temp)&&rm(temp;force=true)
    end
end
csv_line(values)=join(string.(values),",")*"\n"

function main(args)
    length(args)==3 || error("usage: run_n11_singlet_core.jl N11_CHECKPOINT_ROOT NEW_OUTPUT_ROOT THREADS")
    root=abspath(args[1]);out=abspath(args[2]);nth=parse(Int,args[3])
    nth>=1 || error("positive threads required")
    FuzzifiED.NumThreads=nth
    !ispath(out) || error("output root must be new")
    sha(joinpath(dirname(pathof(FuzzifiED)),"so3lver","core","comp_operator.jl"))==COMP_SHA ||
        error("loaded CompOperator source mismatch")
    sha(joinpath(@__DIR__,"ZhouGenerator.jl"))==GENERATOR_SHA || error("candidate source mismatch")
    source=normpath(joinpath(root,"..",".."))
    sha(joinpath(source,"scripts","run_so5_resume.jl"))==RUNNER_SHA || error("runner mismatch")
    sha(joinpath(root,"raw_spectrum_h.tsv"))==INPUT_SHA.spectrum || error("N11 spectrum index mismatch")
    run,_=checked(joinpath(root,"run.ckpt"))
    run.meta.nm==NM && abs(run.meta.g-GSTAR)<1e-14 || error("wrong N11 tuned coupling")
    segments,segment_sha=checked(joinpath(root,"segment_spaces.ckpt");expected=INPUT_SHA.segment)
    seg=segments.spaces[1]
    sp0=BuildCompSpace([seg,seg],[2NM,0,0],0)
    sp2=BuildCompSpace([seg,seg],[2NM,0,0],4)
    sp0.dim==1280172 && sp2.dim==6235308 || error("N11 target CompSpace dimension mismatch")
    eig0,h0=load_block(root,"s0_s0_L0",INPUT_SHA.L0)
    eig2,h2=load_block(root,"s0_s0_L2",INPUT_SHA.L2)
    eig0.dim==sp0.dim && eig2.dim==sp2.dim || error("N11 eigenvector dimension mismatch")
    vac=select_state(eig0,0,0,ENERGY.vac,"vacuum")
    phi=select_state(eig0,0,2,ENERGY.phi,"phi00")
    S=select_state(eig0,0,0,ENERGY.S,"S")
    stress=select_state(eig2,2,0,ENERGY.stress,"stress")
    par=(vac=parity_gate(vac,sp0,1.0),phi=parity_gate(phi,sp0,-1.0),
         S=parity_gate(S,sp0,1.0),stress=parity_gate(stress,sp2,1.0))

    FuzzifiED.ObsNormRadSq=Float64(NM)
    density=AngModes(GetDensityObs(NM,2,Matrix{Int}(I,2,2);norm_r2=Float64(NM)))
    q=[0,0,0]
    phi_cpd=SingleSegCouple(2,1,FilterL2(density,0),0,q)-
            SingleSegCouple(2,2,FilterL2(density,0),0,q)
    phi_op=BuildCompOperator(sp0,phi_cpd)
    a=dot(phi.state,phi_op*vac.state);abs(a)>1e-12 || error("vacuum-to-phi phase pivot vanished")
    phi=merge(phi,(state=sign(a)*phi.state,))
    b=dot(phi.state,phi_op*S.state);abs(b)>1e-12 || error("phi-to-S phase pivot vanished")
    S=merge(S,(state=sign(b)*S.state,))
    vac_phi=dot(phi.state,phi_op*vac.state)
    vvs=dot(phi.state,phi_op*S.state)
    vac_phi>0 && vvs>0 || error("Γ² phase alignment failed")
    phi_op=nothing;GC.gc()

    cand0=generator_candidates(NM;rank=0)
    cand2=generator_candidates(NM;rank=2)
    names=("density_squared","symplectic_pair_squared")
    stress_raw=zeros(Float64,2);S_raw=zeros(Float64,2)
    action_norm=zeros(Float64,2);vacuum_diag=zeros(Float64,2);S_diag=zeros(Float64,2)
    image0_norm=zeros(Float64,2);hermiticity=zeros(Float64,2)
    started=time()
    for i in 1:2
        term0=getproperty(cand0,i==1 ? :density_squared : :symplectic_pair_squared)
        op0=BuildCompOperator(sp0,term0)
        img0=op0*vac.state
        image0_norm[i]=norm(img0)
        S_raw[i]=dot(S.state,img0)
        vacuum_diag[i]=dot(vac.state,img0)
        S_diag[i]=dot(S.state,op0*S.state)
        hermiticity[i]=abs(dot(vac.state,op0*S.state)-S_raw[i])
        op0=nothing;GC.gc()
        term2=getproperty(cand2,i==1 ? :density_squared : :symplectic_pair_squared)
        op2=BuildCompOperator(sp0,sp2,term2,4)
        img2=op2*vac.state
        stress_raw[i]=dot(stress.state,img2)
        action_norm[i]=hypot(image0_norm[i],norm(img2))
        op2=nothing;GC.gc()
        println("CANDIDATE_DONE N=11 i=$i $(names[i]) stress=$(stress_raw[i]) S=$(S_raw[i]) norm=$(action_norm[i])")
        flush(stdout)
    end
    mkpath(out)
    raw=csv_line(("N","g","candidate","stress_raw","S_raw","action_norm","vacuum_expectation","S_diagonal","scalar_image_norm","hermiticity_error","integer_L0_sha","integer_L2_sha","segment_sha","operator_source_sha","status"))
    for i in 1:2
        raw*=csv_line((NM,GSTAR,names[i],stress_raw[i],S_raw[i],action_norm[i],
            vacuum_diag[i],S_diag[i],image0_norm[i],hermiticity[i],h0,h2,
            segment_sha,GENERATOR_SHA,"raw_finite_N_matrix_element_not_CFT_OPE"))
    end
    rawpath=joinpath(out,"core_raw_candidate_responses.csv")
    atomic_write(rawpath,raw)
    p_stress=sign(stress_raw[1]);p_S=sign(S_raw[1])
    rs=p_stress.*stress_raw;rS=p_S.*S_raw
    R=[rs[1] rs[2];rS[1] rS[2]]
    scaled=R*Diagonal(1.0./action_norm)
    rownorm=[norm(scaled[i,:]) for i in 1:2]
    condition=cond(Diagonal(1.0./rownorm)*scaled)
    beta=R\[0.0,1.0]
    null=abs(dot(rs,beta))/max(norm(rs)*norm(beta),eps())
    z_aligned=dot(rS,beta);z_raw=dot(S_raw,beta)
    scales=[0.7,1.3];rescaled=(R*Diagonal(scales))\[0.0,1.0]
    replay=norm(beta-Diagonal(scales)*rescaled)/max(norm(beta),eps())
    v0=dot(beta,vacuum_diag)
    centered_S=dot(beta,S_diag)-v0
    quality=(maximum(hermiticity)<1e-7,condition<1e5,null<1e-8,
             abs(z_aligned-1)<1e-8,abs(abs(z_raw)-1)<1e-8,replay<1e-8)
    status=all(quality) ? "finite_N11_singlet_core_tensor_pending_not_CFT_OPE" : "BLOCKED_RAW_ONLY"
    fields=("N","g","vacuum_index","vacuum_energy","S_index","S_energy","phi_index","phi_energy","stress_index","stress_energy","vacuum_parity","S_parity","phi_parity","stress_parity","max_target_H_residual","max_target_C2_residual","R_stress_raw_rho","R_stress_raw_pair","R_S_raw_rho","R_S_raw_pair","stress_response_phase","S_response_phase","R_stress_aligned_rho","R_stress_aligned_pair","R_S_aligned_rho","R_S_aligned_pair","beta_rho","beta_pair","normalized_condition","stress_null_relative_residual","Z_S_raw","Z_S_aligned","candidate_rescaling_replay_error","vacuum_to_phi_Gamma2","phi_to_S_Gamma2","signed_phi_phi_S_raw","vacuum_expectation_Os","S_diagonal_centered","signed_SSS_raw","signed_SSS_aligned","integer_L0_payload_sha","integer_L2_payload_sha","segment_payload_sha","raw_candidate_sha","operator_source_sha","compute_seconds","status")
    values=(NM,GSTAR,vac.row.index,vac.row.energy,S.row.index,S.row.energy,
        phi.row.index,phi.row.energy,stress.row.index,stress.row.energy,
        par.vac.value,par.S.value,par.phi.value,par.stress.value,
        maximum(r.row.h_residual for r in (vac,S,phi,stress)),
        maximum(r.row.c2_residual for r in (vac,S,phi,stress)),
        stress_raw[1],stress_raw[2],S_raw[1],S_raw[2],p_stress,p_S,
        rs[1],rs[2],rS[1],rS[2],beta[1],beta[2],condition,null,z_raw,z_aligned,
        replay,vac_phi,vvs,vvs/vac_phi,v0,centered_S,centered_S/z_raw,
        centered_S/z_aligned,h0,h2,segment_sha,sha(rawpath),GENERATOR_SHA,
        time()-started,status)
    corepath=joinpath(out,"core_singlet_calibration.csv")
    atomic_write(corepath,csv_line(fields)*csv_line(values))
    atomic_write(joinpath(out,"STATUS"),status*"\n")
    atomic_write(joinpath(out,"SHA256SUMS"),
        sha(rawpath)*"  core_raw_candidate_responses.csv\n"*
        sha(corepath)*"  core_singlet_calibration.csv\n")
    println("N11_CORE status=$status beta=$beta condition=$condition stress_null=$null Zraw=$z_raw Zaligned=$z_aligned centered_S=$centered_S elapsed=$(time()-started)")
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main(ARGS)
