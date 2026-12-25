#!/usr/bin/env julia
using FuzzifiED
using LinearAlgebra
using Printf
using SHA

FuzzifiED.ElementType = Float64
FuzzifiED.SilentStd = true
include(ENV["DQCP_K_SOURCE"])
include(get(ENV,"ZHOU_TENSOR_TERMS",joinpath(@__DIR__,"tensor_local_terms.jl")))
using .ZhouTensorLocalTerms

function main(args)
    length(args)==3 || error("usage: four_flavor_n4_oracle.jl N output.csv threads")
    nm=parse(Int,args[1]); nm in (4,6) || error("N4/N6 oracle only")
    out=abspath(args[2]); nth=parse(Int,args[3])
    FuzzifiED.NumThreads=nth
    spec=dqcp_model_spec(nm,1.0,-0.9437)
    work=build_workspace(spec)
    ss=work.sectors.singlet_source
    ts=work.sectors.tensor_source
    println("FOUR_FLAVOR_DIMS singlet=$(ss.basis.dim) tensor=$(ts.basis.dim)")
    sl,_=diagonalize_sector(ss,work.h_terms,work.l2_terms,work.c2_terms,24;
        eig_tol=1e-10,num_th=nth)
    tl,_=diagonalize_sector(ts,work.h_terms,work.l2_terms,work.c2_terms,24;
        eig_tol=1e-10,num_th=nth)
    vac=pick(sl,0,0;index=1,label="vacuum")
    tg=pick(sl,0,5;index=1,label="T_G")
    tf=pick(tl,0,5;index=1,label="T_F")
    println("FOUR_FLAVOR_STATES Evac=$(vac.energy) ETF=$(tf.energy) ETG=$(tg.energy) C2F=$(tf.c2) C2G=$(tg.c2)")
    abs(tf.energy-tg.energy)<1e-8 || error("old four-flavor T component energy mismatch")
    abs(tf.energy-(nm == 4 ? 7.87708029920847 : 10.26858518560234))<1e-7 ||
        error("old four-flavor T does not match frozen Zhou state")
    f=direct_tensor_terms(nm,:F;radius2=Float64(nm))
    fd=direct_tensor_terms(nm,:Fdag;radius2=Float64(nm))
    g=direct_tensor_terms(nm,:G;radius2=Float64(nm))
    F=Operator(ss.basis,ts.basis,f;red_q=0)
    Fd=Operator(ts.basis,ss.basis,fd;red_q=0)
    Gi=Operator(ss.basis,ss.basis,g;red_q=0,sym_q=0)
    Gh=Operator(ts.basis,ts.basis,g;red_q=0,sym_q=0)
    Gi_default=Operator(ss.basis,g)
    Gh_default=Operator(ts.basis,g)
    zf=tf.state' * F * vac.state
    zfb=vac.state' * Fd * tf.state
    zg=tg.state' * Gi * vac.state
    fdiag=tf.state' * Gh * tf.state
    gdiag=tg.state' * Gi * tg.state
    fdiag_default=tf.state' * Gh_default * tf.state
    gdiag_default=tg.state' * Gi_default * tg.state
    cgf=3/(2sqrt(20)); cgg=3/sqrt(20)
    trf=fdiag/(abs(zf)*cgf)
    trg=gdiag/(abs(zg)*cgg)
    tie=abs(abs(zf)-abs(zg))/max(abs(zf),abs(zg),eps())
    adj=abs(zf-conj(zfb))/max(abs(zf),abs(zfb),eps())
    spread=abs(trf-trg)/max(abs(trf),abs(trg),eps())
    println("FOUR_FLAVOR_N4 ZF=$zf ZFb=$zfb ZG=$zg FGF_safe=$fdiag GGG_safe=$gdiag FGF_default=$fdiag_default GGG_default=$gdiag_default traceF=$trf traceG=$trg tie=$tie adj=$adj spread=$spread")
    mkpath(dirname(out)); isfile(out) && error("refuse overwrite")
    temp,io=mktemp(dirname(out);cleanup=false)
    try
        println(io,"N,g,singlet_dim,tensor_dim,E_vac,E_TF,E_TG,C2_TF,C2_TG,Z_TF,Z_TFback,Z_TG,FGF_safe,GGG_safe,FGF_default,GGG_default,cg_F,cg_G,trace_F,trace_G,ZT_abs_tie,adjoint_error,trace_spread")
        println(io,join((nm,0.9437,ss.basis.dim,ts.basis.dim,vac.energy,tf.energy,tg.energy,
            tf.c2,tg.c2,zf,zfb,zg,fdiag,gdiag,fdiag_default,gdiag_default,cgf,cgg,trf,trg,tie,adj,spread),','))
        flush(io);close(io);mv(temp,out;force=false)
    finally
        isopen(io) && close(io)
        isfile(temp) && rm(temp;force=true)
    end
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && main(ARGS)
