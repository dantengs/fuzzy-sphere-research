#!/usr/bin/env julia
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA

FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
include(ENV["DQCP_K_SOURCE"])
include(ENV["ZHOU_HALF_PROBE"])

function density_main(args)
    nm=4;FuzzifiED.NumThreads=16
    old=build_workspace(dqcp_model_spec(nm,1.0,-0.9437))
    ts=old.sectors.tensor_source
    levels,_=diagonalize_sector(ts,old.h_terms,old.l2_terms,old.c2_terms,24;
        eig_tol=1e-10,num_th=16)
    tf_old=pick(levels,0,5;index=1,label="T_F")
    seg=build_half_segment(nm)
    space=BuildCompSpace([seg,seg],[2nm,0,2],0)
    ht,ct=build_half_terms(nm)
    H=BuildCompOperator(space,ht);C=BuildCompOperator(space,ct)
    ev,vec=GetEigensystem(H,8;issymmetric=true,tol=1e-10)
    order=sortperm(real.(ev));vec=vec[:,order];ev=real.(ev[order])
    it=first(i for i in eachindex(ev) if abs(dot(vec[:,i],C*vec[:,i])-5)<1e-5)
    tf=vec[:,it]
    abs(tf_old.energy-ev[it])<1e-8 || error("state mismatch")

    ma=Diagonal(Float64[1,0,1,0]) |> Matrix
    mb=Diagonal(Float64[0,1,0,1]) |> Matrix
    fa=GetDensityObs(nm,4,ma;norm_r2=Float64(nm))
    fb=GetDensityObs(nm,4,mb;norm_r2=Float64(nm))
    a=GetDensityObs(nm,2,Matrix{Float64}(I,2,2);norm_r2=1.0)
    terms=(GetComponent(fa*fa,0,0),GetComponent(fb*fb,0,0),
           GetComponent(fa*fb,0,0))
    cpds=(SingleSegCouple(2,1,SimplifyTerms(GetComponent(a*a,0,0)),[0,0,0])/nm^2,
          SingleSegCouple(2,2,SimplifyTerms(GetComponent(a*a,0,0)),[0,0,0])/nm^2,
          ContactCouple([a,a],zeros(Int,3,2),0)/(sqrt(4π)*nm^2))
    values=Float64[]
    for (label,d,c) in zip(("AA","BB","AB"),terms,cpds)
        zo=dot(tf_old.state,Operator(ts.basis,ts.basis,SimplifyTerms(d);red_q=0,sym_q=0)*tf_old.state)
        zn=dot(tf,BuildCompOperator(space,c)*tf)
        println("DENSITY_FACTOR $label four=$zo zhou=$zn diff=$(zn-zo)")
        append!(values,(zo,zn))
    end
    println("GAMMA2_SQUARED four=$(values[1]+values[3]-2values[5]) zhou=$(values[2]+values[4]-2values[6])")
end

abspath(PROGRAM_FILE)==abspath(@__FILE__) && density_main(ARGS)
