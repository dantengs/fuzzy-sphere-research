#!/usr/bin/env julia
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
using Printf

FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
include(ENV["DQCP_K_SOURCE"])
include(ENV["ZHOU_TENSOR_TERMS"])
using .ZhouTensorLocalTerms
include(ENV["ZHOU_HALF_PROBE"])

function direct_class(t)
    segs = Int[]
    dne = 0
    for k in 1:2:length(t.cstr)
        p,o=t.cstr[k],t.cstr[k+1]
        o == -1 && continue
        oldf=(o-1)%4+1
        seg = oldf in (1,3) ? 1 : 2
        push!(segs,seg)
        seg == 1 && (dne += p == 1 ? 1 : -1)
    end
    support = all(==(1),segs) ? :A : all(==(2),segs) ? :B : :cross
    dne,support
end

function component_main(args)
    length(args)==3 || error("usage N frozen-root out.csv")
    nm=parse(Int,args[1]);nm==4 || error("N4 only")
    FuzzifiED.NumThreads=16
    old=build_workspace(dqcp_model_spec(nm,1.0,-0.9437))
    ts=old.sectors.tensor_source
    levels,_=diagonalize_sector(ts,old.h_terms,old.l2_terms,old.c2_terms,24;
        eig_tol=1e-10,num_th=16)
    tf_old=pick(levels,0,5;index=1,label="T_F")
    hseg=build_half_segment(nm)
    hspace=BuildCompSpace([hseg,hseg],[2nm,0,2],0)
    hterms,c2terms=build_half_terms(nm)
    H=BuildCompOperator(hspace,hterms); C=BuildCompOperator(hspace,c2terms)
    ev,vec=GetEigensystem(H,min(8,hspace.dim-2);issymmetric=true,tol=1e-10)
    order=sortperm(real.(ev)); ev=real.(ev[order]);vec=vec[:,order]
    c2=[dot(vec[:,i],C*vec[:,i]) for i in eachindex(ev)]
    ix=first(i for i in eachindex(ev) if abs(c2[i]-5)<1e-5)
    tf=vec[:,ix]
    println("STATE_GATE oldE=$(tf_old.energy) halfE=$(ev[ix]) oldC2=$(tf_old.c2) halfC2=$(c2[ix]) oldP=$(ts.tag)")
    abs(tf_old.energy-ev[ix])<1e-8 || error("state mismatch")
    rows=String[]
    for j in 1:5
        q=Symbol("G$j")
        cp=tensor_couplings(nm,q;radius2=Float64(nm))
        dt=direct_tensor_terms(nm,q;radius2=Float64(nm))
        er,nd,nr=term_error(dt,expanded_coupling_terms(nm,cp))
        er<1e-12 && nd==nr || error("component Terms failed q=$q err=$er $nd/$nr")
        for flow in (-2,0,2), supp in (:A,:B,:cross)
            c=filter(x -> x.sec[1,1]==flow &&
                (x.amd[1]===:Identity ? :B : x.amd[2]===:Identity ? :A : :cross)==supp,cp)
            d=filter(t -> direct_class(t)==(flow,supp),dt)
            isempty(c) && isempty(d) && continue
            zo=isempty(d) ? 0.0 : dot(tf_old.state,
                Operator(ts.basis,ts.basis,d;red_q=0,sym_q=0)*tf_old.state)
            zn=isempty(c) ? 0.0 : dot(tf,BuildCompOperator(hspace,c)*tf)
            println("COMPONENT q=$q flow=$flow support=$supp four=$zo zhou=$zn diff=$(zn-zo) oldTerms=$(length(d)) channels=$(length(c))")
            push!(rows,join((nm,q,flow,supp,zo,zn,zn-zo,length(d),length(c),er),','))
        end
    end
    out=abspath(args[3]);mkpath(dirname(out));isfile(out)&&error("refuse overwrite")
    tmp,io=mktemp(dirname(out);cleanup=false)
    try
        println(io,"N,component,dNeA,support,four_flavor,zhou_segment,difference,direct_term_count,coupling_channel_count,all_terms_error")
        foreach(r->println(io,r),rows)
        flush(io);close(io);mv(tmp,out;force=false)
    finally
        isopen(io)&&close(io)
        isfile(tmp)&&rm(tmp;force=true)
    end
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && component_main(ARGS)
