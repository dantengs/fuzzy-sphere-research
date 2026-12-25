#!/usr/bin/env julia
# Complete N11 tensor proxy from immutable integer and newly saved half L0 states.
include(joinpath(@__DIR__,"tensor_n11_integer.jl"))

const ODD_N5_ORACLE_SHA="6bd56cb9f9a74beac2e9ecb132fbce56707db3abf8d3b050e288624224c8d0d6"
const HALF_PARITY_CSV_SHA="11e3c3b29843a64209ae8a89001b90938ae1d4b374154e26e8601d3b5195b546"

function read_integer_csv(path)
    lines=readlines(path)
    length(lines)==2 || error("integer pilot CSV must contain exactly one row")
    keys=split(lines[1],',');values=split(lines[2],',')
    length(keys)==length(values) || error("integer pilot CSV shape")
    row=Dict(zip(keys,values))
    parse(Int,row["N"])==N && parse(Float64,row["g"])==G ||
        error("integer pilot N/g mismatch")
    row["int_eig_sha"]==INT_EIG_SHA && row["operator_sha"]==sha(ENV["ZHOU_TENSOR_TERMS"]) ||
        error("integer pilot state/operator source mismatch")
    row
end

function half_state(root,expected_segment_sha,expected_eig_sha)
    seg=checked(joinpath(root,"segment.ckpt"),expected_segment_sha)
    hasproperty(seg,:segment) || error("half segment payload lacks segment")
    space=BuildCompSpace([seg.segment,seg.segment],[2N,0,2],0)
    eigroot=joinpath(root,"blocks","L0","eig.ckpt")
    eig=checked(eigroot,expected_eig_sha)
    idx=joinpath(eigroot,"index.jls")
    sha(idx)==strip(read(joinpath(eigroot,"index.sha256.txt"),String)) ||
        error("half index SHA mismatch")
    index=open(deserialize,idx)
    size(eig.vectors)==index.vector_shape && size(eig.vectors,1)==space.dim ||
        error("half state vector shape mismatch")
    candidates=[i for i in eachindex(eig.rows) if abs(eig.rows[i].c2-5)<1e-5]
    isempty(candidates) && error("half T_F C2=5 absent")
    ix=first(sort(candidates;by=i->abs(eig.energy[i]-16.23878498341567)))
    abs(eig.energy[ix]-16.23878498341567)<1e-7 || error("half T_F energy mismatch")
    row=eig.rows[ix]
    rh=hasproperty(row,:h_residual) ? row.h_residual : row.rh
    rc=hasproperty(row,:c2_residual) ? row.c2_residual : row.rc
    max(rh,rc)<1e-6 || error("half T_F H/C2 residual gate")
    tf=eig.vectors[:,ix]
    pf=dot(tf,PermFirstSecondSegs(space,tf))
    # Odd-N actual-state N5 oracle proves the bare segment-swap sign is the
    # opposite of the four-flavour Fock P label in the half sector.
    abs(pf+1)<1e-8 || error("N11 half T_F bare segment parity must be -")
    phis=[i for i in eachindex(eig.rows) if abs(eig.rows[i].c2-2)<1e-5]
    isempty(phis) && error("half phi11 C2=2 absent")
    ip=first(sort(phis;by=i->abs(eig.energy[i]-14.843172891728013)))
    abs(eig.energy[ip]-14.843172891728013)<1e-7 || error("half phi11 energy mismatch")
    phirow=eig.rows[ip]
    phirh=hasproperty(phirow,:h_residual) ? phirow.h_residual : phirow.rh
    phirc=hasproperty(phirow,:c2_residual) ? phirow.c2_residual : phirow.rc
    max(phirh,phirc)<1e-6 || error("half phi11 H/C2 residual gate")
    pphi=dot(eig.vectors[:,ip],PermFirstSecondSegs(space,eig.vectors[:,ip]))
    abs(pphi-1)<1e-8 || error("N11 half phi11 bare segment parity must be +")
    println("HALF_STATE_GATE dim=$(space.dim) TF_index=$ix E=$(eig.energy[ix]) C2=$(row.c2) Pseg_TF=$pf Pphysical_TF=$(-pf) phi_index=$ip Pseg_phi=$pphi Pphysical_phi=$(-pphi) H=$rh C2res=$rc")
    (space=space,tf=tf,index=ix,energy=eig.energy[ix],c2=row.c2,
     parity_segment=pf,parity_physical=-pf,
     phi_index=ip,phi_parity_segment=pphi,phi_parity_physical=-pphi)
end

function half_main(args)
    length(args)==6 || error("usage tensor_n11_half_complete.jl integer-root half-root integer-csv output-root half-segment-sha half-eig-sha")
    frozen,half,csv,out=abspath.(args[1:4])
    halfsegsha,halfeigsha=args[5:6]
    FuzzifiED.NumThreads=parse(Int,get(ENV,"TENSOR_N11_THREADS","64"))
    source=read_integer_csv(csv)
    oracle=ENV["ODD_N5_RECEIPT"]
    sha(oracle)==ODD_N5_ORACLE_SHA || error("odd N5 actual-state parity oracle SHA mismatch")
    parity=ENV["HALF_PARITY_RECEIPT"]
    sha(parity)==HALF_PARITY_CSV_SHA || error("N11 half corrected parity audit SHA mismatch")
    integer=selected_states(frozen)
    h=half_state(half,halfsegsha,halfeigsha)
    meta=(format="zhou-tensor-n11-complete-v1",n=N,g=G,radius2=R2,
          integer_eig_sha=INT_EIG_SHA,half_segment_sha=halfsegsha,
          half_eig_sha=halfeigsha,integer_csv_sha=sha(csv),
          odd_n5_oracle_sha=ODD_N5_ORACLE_SHA,
          half_parity_audit_sha=HALF_PARITY_CSV_SHA,
          operator_sha=sha(ENV["ZHOU_TENSOR_TERMS"]),runner_sha=sha(@__FILE__),
          comp_sha=COMP_SHA)
    println("INPUT_SHA $meta")
    phi_s_raw=parse(Float64,source["phi_S_raw"])
    saligned=phase_ket(integer.sraw,phi_s_raw)
    qf=tensor_f_fierz_couplings(N;radius2=R2)
    qfd=tensor_fdag_fierz_couplings(N;radius2=R2)
    qg=tensor_g_fierz_couplings(N;radius2=R2)
    for (name,cp) in ((:F,qf),(:Fdag,qfd),(:G,qg))
        direct=direct_tensor_terms(N,name;radius2=R2)
        err,nd,nr=term_error(direct,expanded_coupling_terms(N,cp))
        err<1e-11 && nd==nr || error("N11 half Terms gate $name $err $nd/$nr")
        println("TERM_GATE $name terms=$nd channels=$(length(cp)) error=$err")
    end
    f=atomic_stage(out,"qf_forward",meta) do
        op=BuildCompOperator(integer.space,h.space,qf)
        (z_raw=dot(h.tf,op*integer.vac),)
    end
    tfa=phase_bra(h.tf,f.z_raw)
    zf=abs(f.z_raw)
    fb=atomic_stage(out,"qf_backward",meta) do
        op=BuildCompOperator(h.space,integer.space,qfd)
        (z_back_raw=dot(integer.vac,op*h.tf),
         stt_raw_numerator=dot(integer.sraw,op*tfa),
         stt_aligned_numerator=dot(saligned,op*tfa))
    end
    conjugacy=abs(f.z_raw-conj(fb.z_back_raw))/
        max(abs(f.z_raw),abs(fb.z_back_raw),eps())
    conjugacy<1e-8 || error("N11 Q_F adjoint failure: $conjugacy")
    zg=parse(Float64,source["Z_TG"])
    normtie=abs(zf-zg)/max(zf,zg,eps())
    normtie<1e-8 || error("N11 F/G normalization failure: $normtie zf=$zf zg=$zg")
    qgh=atomic_stage(out,"qg_half",meta) do
        op=BuildCompOperator(h.space,qg)
        (fgf=dot(tfa,op*tfa),)
    end
    cgf=3/(2sqrt(20)); cgg=3/sqrt(20)
    tracef=qgh.fgf/(zf*cgf)
    traceg=parse(Float64,source["TTT_trace_G"])
    spread=abs(tracef-traceg)/max(abs(tracef),abs(traceg),eps())
    spread<1e-8 || error("N11 TTT F/G component failure: $spread")
    sttf_raw=fb.stt_raw_numerator/zf
    sttf_aligned=fb.stt_aligned_numerator/zf
    sttg_raw=parse(Float64,source["STT_cross_G_Sraw"])
    sttg_aligned=parse(Float64,source["STT_cross_G_Saligned"])
    crossspread=max(abs(sttf_raw-sttg_raw),abs(sttf_aligned-sttg_aligned))
    crossspread<1e-8 || error("N11 STT_QT F/G component failure: $crossspread")
    vals=(N=N,g=G,radius_squared=R2,int_eig_sha=INT_EIG_SHA,
          half_segment_sha=halfsegsha,half_eig_sha=halfeigsha,
          integer_csv_sha=sha(csv),odd_n5_oracle_sha=ODD_N5_ORACLE_SHA,
          half_parity_audit_sha=HALF_PARITY_CSV_SHA,
          operator_sha=meta.operator_sha,
          TF_index=h.index,E_TF=h.energy,C2_TF=h.c2,
          P_TF_segment=h.parity_segment,P_TF_physical=h.parity_physical,
          phi_half_index=h.phi_index,P_phi_segment=h.phi_parity_segment,
          P_phi_physical=h.phi_parity_physical,
          Z_TF_raw=f.z_raw,Z_TFback_raw=fb.z_back_raw,Z_TF=zf,Z_TG=zg,
          forward_backward_error=conjugacy,FG_norm_tie=normtie,
          FGF=qgh.fgf,GGG=parse(Float64,source["GGG"]),
          CG_trace_F=cgf,CG_trace_G=cgg,
          TTT_trace_F=tracef,TTT_trace_G=traceg,TTT_trace_spread=spread,
          TTT_isometric_F=sqrt(27/20)*tracef,
          TTT_isometric_G=sqrt(27/20)*traceg,
          phi_S_raw_anchor=phi_s_raw,
          STT_cross_F_Sraw=sttf_raw,STT_cross_G_Sraw=sttg_raw,
          STT_cross_F_Saligned=sttf_aligned,
          STT_cross_G_Saligned=sttg_aligned,
          STT_cross_FG_spread=crossspread,
          interpretation="finite_N11_tensor_proxy_no_continuum_CFT_claim")
    output=joinpath(out,"n11_tensor_complete.csv")
    save_csv(output,vals)
    println("FINAL_SAVED $output SHA=$(sha(output))")
    println("N11_TTT traceF=$tracef traceG=$traceg isoF=$(sqrt(27/20)*tracef) isoG=$(sqrt(27/20)*traceg)")
    println("N11_STT SrawF=$sttf_raw SrawG=$sttg_raw SalignedF=$sttf_aligned SalignedG=$sttg_aligned")
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && half_main(ARGS)
