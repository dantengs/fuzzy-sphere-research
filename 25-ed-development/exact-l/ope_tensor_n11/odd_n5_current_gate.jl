#!/usr/bin/env julia
# Independent odd-N small-state check of segment exchange versus Fock P labels.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Printf
using SHA

FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
include(ENV["ZHOU_HALF_PROBE"])
include(ENV["DQCP_K_SOURCE"])
include(ENV["ZHOU_TENSOR_TERMS"])
using .ZhouTensorLocalTerms

const NM5=5
const R25=5.0

function integer_segment(nm)
    ne=2nm
    qnd=[GetNeQNDiag(2nm),GetLz2QNDiag(nm,2),
         GetFlavQNDiag(nm,2,[1,-1])]
    sec=stack([[k,((nm+1)*k)%2,0] for k in 0:ne])
    BuildSegSpaces(2nm,sec,qnd,GetLzLpTerms(nm,2),
        GetC2Terms(nm,2,:SU),[Float64[0.0]])[1]
end

function diagonalize(comp,hterms,c2terms;nev=16)
    H=BuildCompOperator(comp,hterms)
    C=BuildCompOperator(comp,c2terms)
    en,vec=GetEigensystem(H,min(nev,comp.dim-2);issymmetric=true,tol=1e-10)
    order=sortperm(real.(en));en=real.(en[order]);vec=vec[:,order]
    c2=[dot(vec[:,i],C*vec[:,i]) for i in eachindex(en)]
    all(max(norm(H*vec[:,i]-en[i]*vec[:,i]),
            norm(C*vec[:,i]-c2[i]*vec[:,i]))<1e-7 for i in eachindex(en)) ||
        error("segment H/C2 residual gate")
    (energy=en,vectors=vec,c2=c2)
end

function pickseg(states,c2)
    i=first(i for i in eachindex(states.energy) if abs(states.c2[i]-c2)<1e-5)
    (index=i,energy=states.energy[i],state=states.vectors[:,i],c2=states.c2[i])
end

function main(args)
    length(args)==1 || error("usage odd_n5_parity_matrix_gate.jl output.csv")
    FuzzifiED.NumThreads=parse(Int,get(ENV,"N5_THREADS","16"))
    nm=NM5
    si=integer_segment(nm)
    sh=build_half_segment(nm)
    int=BuildCompSpace([si,si],[2nm,0,0],0)
    half=BuildCompSpace([sh,sh],[2nm,0,2],0)
    half1=BuildCompSpace([sh,sh],[2nm,0,2],2)
    h,c=build_half_terms(nm)
    ei=diagonalize(int,h,c)
    eh=diagonalize(half,h,c)
    ej=diagonalize(half1,h,c)
    vac=pickseg(ei,0);tg=pickseg(ei,5)
    phi=pickseg(eh,2);tf=pickseg(eh,5)
    current=pickseg(ej,3)
    pphi=dot(phi.state,PermFirstSecondSegs(half,phi.state))
    ptf=dot(tf.state,PermFirstSecondSegs(half,tf.state))
    ptg=dot(tg.state,PermFirstSecondSegs(int,tg.state))
    pj=dot(current.state,PermFirstSecondSegs(half1,current.state))
    println("SEG_STATES dimI=$(int.dim) dimH0=$(half.dim) dimH1=$(half1.dim) Ev=$(vac.energy) Ephi=$(phi.energy) ETF=$(tf.energy) ETG=$(tg.energy) EJ=$(current.energy) Pphi=$pphi PTF=$ptf PTG=$ptg PJ=$pj")
    all(abs(p)-1<1e-8 for p in (pphi,ptf,ptg,pj)) || error("segment parity not pure")

    spec=dqcp_model_spec(nm,1.0,-0.9437)
    work=build_workspace(spec)
    ss=work.sectors.singlet_source;ps=work.sectors.phi_source
    ts=work.sectors.tensor_source; jt=work.sectors.tensor_target
    sl,_=diagonalize_sector(ss,work.h_terms,work.l2_terms,work.c2_terms,24;
        eig_tol=1e-10,num_th=FuzzifiED.NumThreads)
    pl,_=diagonalize_sector(ps,work.h_terms,work.l2_terms,work.c2_terms,24;
        eig_tol=1e-10,num_th=FuzzifiED.NumThreads)
    tl,_=diagonalize_sector(ts,work.h_terms,work.l2_terms,work.c2_terms,24;
        eig_tol=1e-10,num_th=FuzzifiED.NumThreads)
    jl,_=diagonalize_sector(jt,work.h_terms,work.l2_terms,work.c2_terms,24;
        eig_tol=1e-10,num_th=FuzzifiED.NumThreads)
    fv=pick(sl,0,0;index=1,label="vacuum")
    fg=pick(sl,0,5;index=1,label="T_G")
    fp=pick(pl,0,2;index=1,label="phi11")
    ff=pick(tl,0,5;index=1,label="T_F")
    fj=pick(jl,1,3;index=1,label="J11")
    for (label,a,b) in (("vac",vac.energy,fv.energy),
                         ("phi11",phi.energy,fp.energy),
                         ("TF",tf.energy,ff.energy),
                         ("TG",tg.energy,fg.energy),
                         ("J",current.energy,fj.energy))
        abs(a-b)<1e-7 || error("segment/Fock state energy mismatch $label $a/$b")
    end
    println("FOCK_STATES Pphi_tag=$(ps.tag) PTF_tag=$(ts.tag) J_Fock_perm_tag=$(jt.tag) Ephi=$(fp.energy) ETF=$(ff.energy) ETG=$(fg.energy) EJ=$(fj.energy)")

    qf=tensor_f_fierz_couplings(nm;radius2=R25)
    qfd=tensor_fdag_fierz_couplings(nm;radius2=R25)
    qg=tensor_g_fierz_couplings(nm;radius2=R25)
    for (name,cp) in ((:F,qf),(:Fdag,qfd),(:G,qg))
        d=direct_tensor_terms(nm,name;radius2=R25)
        err,nd,nr=term_error(d,expanded_coupling_terms(nm,cp))
        err<1e-11 && nd==nr || error("N5 Terms gate $name $err $nd/$nr")
        println("TERM_GATE q=$name terms=$nd error=$err")
    end
    F=BuildCompOperator(int,half,qf)
    Fd=BuildCompOperator(half,int,qfd)
    Gi=BuildCompOperator(int,qg)
    Gh=BuildCompOperator(half,qg)
    zf=dot(tf.state,F*vac.state);zfb=dot(vac.state,Fd*tf.state)
    zg=dot(tg.state,Gi*vac.state)
    fdiag=dot(tf.state,Gh*tf.state);gdiag=dot(tg.state,Gi*tg.state)
    fd=direct_tensor_terms(nm,:F;radius2=R25)
    fdd=direct_tensor_terms(nm,:Fdag;radius2=R25)
    gd=direct_tensor_terms(nm,:G;radius2=R25)
    of=Operator(ss.basis,ts.basis,fd;red_q=0)
    ofd=Operator(ts.basis,ss.basis,fdd;red_q=0)
    ogs=Operator(ss.basis,ss.basis,gd;red_q=0,sym_q=0)
    ogt=Operator(ts.basis,ts.basis,gd;red_q=0,sym_q=0)
    fzf=dot(ff.state,of*fv.state)
    fzfb=dot(fv.state,ofd*ff.state)
    fzg=dot(fg.state,ogs*fv.state)
    ffdiag=dot(ff.state,ogt*ff.state)
    fgdiag=dot(fg.state,ogs*fg.state)
    errors=(zf=abs(abs(zf)-abs(fzf)),zg=abs(abs(zg)-abs(fzg)),
            fdiag=abs(fdiag-ffdiag),gdiag=abs(gdiag-fgdiag),
            adj=abs(zf-conj(zfb)),fockadj=abs(fzf-conj(fzfb)))
    println("N5_MATRIX segZF=$zf segZG=$zg fockZF=$fzf fockZG=$fzg segFGF=$fdiag fockFGF=$ffdiag segGGG=$gdiag fockGGG=$fgdiag errors=$errors")
    maximum(values(errors))<1e-8 || error("odd N5 Fock/SO3 matrix gate failed")
    abs(abs(zf)-abs(zg))/max(abs(zf),abs(zg),eps())<1e-8 ||
        error("odd N5 F/G normalizer tie failed")
    trf=fdiag/(abs(zf)*3/(2sqrt(20)))
    trg=gdiag/(abs(zg)*3/sqrt(20))
    abs(trf-trg)/max(abs(trf),abs(trg),eps())<1e-8 ||
        error("odd N5 F/G TTT component gate failed")
    out=abspath(args[1]);mkpath(dirname(out));isfile(out)&&error("refuse overwrite")
    temp,io=mktemp(dirname(out);cleanup=false)
    try
        println(io,"N,g,dim_integer,dim_half_L0,dim_half_L1,phi_E,TF_E,TG_E,J_E,segment_P_phi,segment_P_TF,segment_P_TG,segment_P_J,Fock_phi_sector,Fock_TF_sector,Fock_J_target_sector,ZF_segment,ZG_segment,ZF_Fock,ZG_Fock,FGF_segment,FGF_Fock,GGG_segment,GGG_Fock,max_matrix_error,TTT_trace_F,TTT_trace_G,status")
        println(io,join((nm,0.9437,int.dim,half.dim,half1.dim,phi.energy,tf.energy,tg.energy,current.energy,
            pphi,ptf,ptg,pj,ps.tag,ts.tag,jt.tag,zf,zg,fzf,fzg,fdiag,ffdiag,gdiag,fgdiag,
            maximum(values(errors)),trf,trg,"odd_N5_current_actual_state_gate_pass"),','))
        flush(io);close(io);mv(temp,out;force=false)
    finally
        isopen(io)&&close(io)
        isfile(temp)&&rm(temp;force=true)
    end
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main(ARGS)
