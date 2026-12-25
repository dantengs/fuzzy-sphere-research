#!/usr/bin/env julia
# Matrix-free local-tensor pilot using only frozen N10 integer and saved half-sector states.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
using Printf

FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
include(get(ENV,"ZHOU_TENSOR_TERMS",joinpath(@__DIR__,"tensor_local_terms.jl")))
using .ZhouTensorLocalTerms

const INT_SHA="09b96524a33ca7d8dc97e833995d41289ef4cb2732981a23dfc5bd44d452a023"
const HALF_SHA="1f861c590b26cb9ec8251bef546fde5a372375f284c29e3f5ea6d7fd43f88c65"
const HALF_SEG_SHA="caf52bbd0c4b9de58977a5a8b3d3c7e2705687ddf67b96402709b308554e9c47"
const COMP_SHA="192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
const NM=10
const R2=10.0
sha(path)=bytes2hex(open(sha256,path))

function read_checked(dir)
    data=joinpath(dir,"payload.jls")
    isfile(data) || error("missing checkpoint: $dir")
    sha(data)==strip(read(joinpath(dir,"sha256.txt"),String)) || error("SHA mismatch: $dir")
    open(deserialize,data)
end

function stage(calculate,root,name,meta)
    dir=joinpath(root,"stages",name*".ckpt")
    if isdir(dir)
        payload=read_checked(dir)
        payload.meta==meta && payload.name==name || error("stage identity mismatch: $name")
        println("STAGE_RESUME $name value=$(payload.value)")
        return payload.value
    end
    started=time(); value=calculate()
    mkpath(dirname(dir))
    temp=mktempdir(dirname(dir);prefix=".pending-")
    try
        data=joinpath(temp,"payload.jls")
        open(data,"w") do io
            serialize(io,(meta=meta,name=name,value=value))
            flush(io)
        end
        write(joinpath(temp,"sha256.txt"),sha(data)*"\n")
        mv(temp,dir;force=false)
    finally
        isdir(temp) && rm(temp;recursive=true,force=true)
    end
    println("STAGE_SAVED $name seconds=$(time()-started) value=$value")
    flush(stdout)
    value
end

phase_bra(v,z)=(abs(z)>1e-12 || error("zero bra phase"); (z/abs(z)).*v)
phase_ket(v,z)=(abs(z)>1e-12 || error("zero ket phase"); (conj(z)/abs(z)).*v)

function states(frozen,half)
    run=read_checked(joinpath(frozen,"run.ckpt"))
    run.meta.nm==NM && run.meta.g==0.9437 || error("frozen model mismatch")
    sg=read_checked(joinpath(frozen,"segment_spaces.ckpt")).spaces[1]
    si=BuildCompSpace([sg,sg],[2NM,0,0],0)
    introot=joinpath(frozen,"blocks","s0_s0_L0")
    xi=read_checked(joinpath(introot,"eig.ckpt"))
    sha(joinpath(introot,"eig.ckpt","payload.jls"))==INT_SHA || error("integer eigen SHA mismatch")
    ri=read_checked(joinpath(introot,"result_h.ckpt"))
    size(xi.vectors,1)==si.dim && length(ri.rows)==size(xi.vectors,2) ||
        error("integer eigen shape/row mismatch")
    idx=joinpath(introot,"eig.ckpt","index.jls")
    sha(idx)==strip(read(joinpath(introot,"eig.ckpt","index.sha256.txt"),String)) ||
        error("integer index hash mismatch")
    hi=read_checked(joinpath(half,"segment.ckpt"))
    sha(joinpath(half,"segment.ckpt","payload.jls"))==HALF_SEG_SHA ||
        error("half segment SHA mismatch")
    sh=BuildCompSpace([hi.segment,hi.segment],[2NM,0,2],0)
    hroot=joinpath(half,"blocks","L0","eig.ckpt")
    xh=read_checked(hroot)
    sha(joinpath(hroot,"payload.jls"))==HALF_SHA || error("half eigen SHA mismatch")
    sha(joinpath(hroot,"index.jls"))==strip(read(joinpath(hroot,"index.sha256.txt"),String)) ||
        error("half eigen index hash mismatch")
    size(xh.vectors,1)==sh.dim && xh.ell==0 || error("half eigen dimension mismatch")
    ivac,iphi,itg,ising=1,2,3,5
    itf=2
    for (label,row,c2) in (("vacuum",ri.rows[ivac],0),("phi00",ri.rows[iphi],2),
                           ("T_G",ri.rows[itg],5),("S",ri.rows[ising],0),
                           ("T_F",xh.rows[itf],5))
        value=hasproperty(row,:c2) ? row.c2 : error("missing C2 $label")
        abs(value-c2)<1e-5 || error("C2 label mismatch $label $value")
    end
    all(max(ri.rows[i].rh,ri.rows[i].rc)<1e-6 for i in (ivac,iphi,itg,ising)) ||
        error("integer H/C2 residual gate")
    max(xh.rows[itf].h_residual,xh.rows[itf].c2_residual)<1e-6 ||
        error("half H/C2 residual gate")
    abs(xh.energy[itf]-xi.energy[itg])<1e-7 || error("T F/G energy mismatch")
    tf=xh.vectors[:,itf];tg=xi.vectors[:,itg]
    pf=dot(tf,PermFirstSecondSegs(sh,tf))
    pg=dot(tg,PermFirstSecondSegs(si,tg))
    max(abs(pf-1),abs(pg-1))<1e-8 || error("T F/G parity mismatch")
    println("STATE_GATE integer_dim=$(si.dim) half_dim=$(sh.dim) E_TF=$(xh.energy[itf]) E_TG=$(xi.energy[itg]) C2_TF=$(xh.rows[itf].c2) C2_TG=$(ri.rows[itg].c2) parity_F=$pf parity_G=$pg")
    (si=si,sh=sh,vac=xi.vectors[:,ivac],phi=xi.vectors[:,iphi],
     sraw=xi.vectors[:,ising],tg=tg,tf=tf,
     energy_tf=xh.energy[itf],energy_tg=xi.energy[itg],parity_f=pf,parity_g=pg)
end

function write_final(path,vals)
    mkpath(dirname(path));isfile(path)&&error("refusing overwrite $path")
    temp,io=mktemp(dirname(path);cleanup=false)
    try
        println(io,join(keys(vals),','))
        println(io,join(values(vals),','))
        flush(io);close(io);mv(temp,path;force=false)
    finally
        isopen(io)&&close(io)
        isfile(temp)&&rm(temp;force=true)
    end
end

function main(args)
    length(args)==4 || error("usage tensor_n10_checkpointed.jl frozen-root half-root output-root threads")
    frozen,half,root=abspath.(args[1:3]);nth=parse(Int,args[4])
    FuzzifiED.NumThreads=nth
    comp=joinpath(dirname(pathof(FuzzifiED)),"so3lver","core","comp_operator.jl")
    sha(comp)==COMP_SHA || error("SO3lver source differs from frozen")
    st=states(frozen,half)
    meta=(format="zhou-tensor-n10-factorized-v1",nm=NM,g=0.9437,radius2=R2,
          integer_sha=INT_SHA,half_sha=HALF_SHA,half_segment_sha=HALF_SEG_SHA,
          operator_sha=sha(ENV["ZHOU_TENSOR_TERMS"]),runner_sha=sha(@__FILE__),
          comp_sha=COMP_SHA)
    println("INPUT_SHA $meta")

    # Canonical S orientation follows the same Γ² VVS>0 anchor as the four-flavour worker.
    anchor=stage(root,"s_phase_anchor",meta) do
        den=AngModes(GetDensityObs(NM,2,Matrix{Int}(I,2,2);norm_r2=R2))
        d0=FilterL2(den,0)
        ncp=SingleSegCouple(2,1,d0,0,[0,0,0])-
            SingleSegCouple(2,2,d0,0,[0,0,0])
        op=BuildCompOperator(st.si,ncp)
        a=dot(st.phi,op*st.vac)
        phia=phase_bra(st.phi,a)
        b=dot(phia,op*st.sraw)
        (vac_phi_raw=a,phi_s_raw=b)
    end
    phia=phase_bra(st.phi,anchor.vac_phi_raw)
    saligned=phase_ket(st.sraw,anchor.phi_s_raw)
    println("S_PHASE vac_phi_raw=$(anchor.vac_phi_raw) phi_s_raw=$(anchor.phi_s_raw) aligned_phi_S=$(abs(anchor.phi_s_raw))")

    qf=tensor_f_fierz_couplings(NM;radius2=R2)
    qfd=tensor_fdag_fierz_couplings(NM;radius2=R2)
    qg=tensor_g_fierz_couplings(NM;radius2=R2)
    for (q,cpd) in ((:F,qf),(:Fdag,qfd),(:G,qg))
        direct=direct_tensor_terms(NM,q;radius2=R2)
        err,nd,nr=term_error(direct,expanded_coupling_terms(NM,cpd))
        err<1e-11 && nd==nr || error("N10 factorized Terms gate $q: $err $nd/$nr")
        println("TERM_GATE q=$q channels=$(length(cpd)) terms=$nd error=$err")
    end

    f=stage(root,"qf_forward",meta) do
        op=BuildCompOperator(st.si,st.sh,qf)
        (z_raw=dot(st.tf,op*st.vac),)
    end
    tfa=phase_bra(st.tf,f.z_raw)
    zf=abs(f.z_raw)
    fb=stage(root,"qf_backward",meta) do
        op=BuildCompOperator(st.sh,st.si,qfd)
        (z_back_raw=dot(st.vac,op*st.tf),
         stt_raw_numerator=dot(st.sraw,op*tfa),
         stt_aligned_numerator=dot(saligned,op*tfa))
    end
    conjerr=abs(f.z_raw-conj(fb.z_back_raw))/max(abs(f.z_raw),abs(fb.z_back_raw),eps())
    conjerr<1e-8 || error("N10 Q_F forward/back conjugacy failed: $conjerr")

    gi=stage(root,"qg_integer",meta) do
        op=BuildCompOperator(st.si,qg)
        zgraw=dot(st.tg,op*st.vac)
        tga=phase_bra(st.tg,zgraw)
        (z_raw=zgraw,ggg=dot(tga,op*tga),
         stt_raw_numerator=dot(st.sraw,op*tga),
         stt_aligned_numerator=dot(saligned,op*tga),
         vacuum_forbidden=dot(st.vac,op*st.vac),
         sst_forbidden=dot(st.sraw,op*st.sraw))
    end
    zg=abs(gi.z_raw)
    tie=abs(zf-zg)/max(zf,zg,eps())
    tie<1e-8 || error("N10 T F/G normalizer tie failed: $tie zf=$zf zg=$zg")
    hf=stage(root,"qg_half",meta) do
        op=BuildCompOperator(st.sh,qg)
        (fgf=dot(tfa,op*tfa),)
    end
    cgf=3/(2sqrt(20));cgg=3/sqrt(20)
    tracef=hf.fgf/(zf*cgf);traceg=gi.ggg/(zg*cgg)
    spread=abs(tracef-traceg)/max(abs(tracef),abs(traceg),eps())
    spread<1e-8 || error("N10 TTT F/G component gate failed: $spread")
    sttf_raw=fb.stt_raw_numerator/zf
    sttg_raw=gi.stt_raw_numerator/zg
    sttf_aligned=fb.stt_aligned_numerator/zf
    sttg_aligned=gi.stt_aligned_numerator/zg
    sttspread=abs(sttf_raw-sttg_raw)
    sttspread<1e-8 || error("N10 STT Q_T F/G component gate failed: $sttspread")
    vals=(N=NM,g=0.9437,radius_squared=R2,
          integer_state_sha=INT_SHA,half_state_sha=HALF_SHA,
          qf_operator_sha=meta.operator_sha,Z_TF_raw=f.z_raw,Z_TFback_raw=fb.z_back_raw,
          Z_TG_raw=gi.z_raw,Z_TF=zf,Z_TG=zg,forward_backward_error=conjerr,
          FG_norm_tie=tie,FGF=hf.fgf,GGG=gi.ggg,CG_trace_F=cgf,CG_trace_G=cgg,
          TTT_trace_F=tracef,TTT_trace_G=traceg,TTT_trace_spread=spread,
          TTT_isometric_F=sqrt(27/20)*tracef,TTT_isometric_G=sqrt(27/20)*traceg,
          phi_S_raw_anchor=anchor.phi_s_raw,
          STT_cross_F_Sraw=sttf_raw,STT_cross_G_Sraw=sttg_raw,
          STT_cross_F_Saligned=sttf_aligned,STT_cross_G_Saligned=sttg_aligned,
          STT_cross_FG_spread=sttspread,
          vacuum_QG_forbidden=gi.vacuum_forbidden,S_QG_S_forbidden=gi.sst_forbidden,
          interpretation="finite_N_matrix_free_tensor_proxy_not_continuum_CFT")
    out=joinpath(root,"n10_tensor_pilot.csv")
    write_final(out,vals)
    println("FINAL_SAVED $out SHA=$(sha(out))")
    println("N10_TTT traceF=$tracef traceG=$traceg isoF=$(sqrt(27/20)*tracef) isoG=$(sqrt(27/20)*traceg)")
    println("N10_STT Sraw_F=$sttf_raw Sraw_G=$sttg_raw Saligned_F=$sttf_aligned Saligned_G=$sttg_aligned")
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main(ARGS)
