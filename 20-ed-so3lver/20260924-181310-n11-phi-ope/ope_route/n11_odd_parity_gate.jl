#!/usr/bin/env julia
# Odd-N raw two-segment swap eigenvalues for comparison with four-flavor X.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Printf
include(joinpath(@__DIR__,"n11_half_model.jl"))

length(ARGS)==2 || error("usage: n11_odd_parity_gate.jl N output.csv")
nm=parse(Int,ARGS[1]); nm in (5,7) || error("N must be 5 or 7")
out=abspath(ARGS[2])
FuzzifiED.NumThreads=8
seg=build_half_segment(nm)
space=BuildCompSpace([seg,seg],[2nm,0,2],0)
hterms,c2terms=build_half_terms(nm,0.9437)
H=BuildCompOperator(space,hterms)
C=BuildCompOperator(space,c2terms)
nev=min(20,space.dim-2)
energies,vectors=GetEigensystem(H,nev;issymmetric=true,tol=1e-10)
order=sortperm(real.(energies))
energies=real.(energies[order]); vectors=vectors[:,order]
mkpath(dirname(out)); ispath(out) && error("refuse overwrite $out")
temp=out*".pending.$(getpid())"
open(temp,"w") do io
    println(io,"N,g,L,index,energy,C2,raw_segment_exchange,parity_residual,H_residual,C2_residual,dim")
    for i in eachindex(energies)
        v=vectors[:,i]
        cv=C*v; c2=dot(v,cv)
        rh=norm(H*v-energies[i]*v); rc=norm(cv-c2*v)
        pv=PermFirstSecondSegs(space,v)
        p=dot(v,pv); rp=norm(pv-p*v)
        @printf(io,"%d,%.17g,0,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d\n",
            nm,0.9437,i,energies[i],c2,p,rp,rh,rc,space.dim)
        if abs(c2-2)<1e-4 || abs(c2-5)<1e-4
            println("TARGET_N$nm i=$i E=$(energies[i]) C2=$c2 P_raw=$p residual=$rp")
        end
    end
end
mv(temp,out;force=false)
println("ODD_PARITY_SAVED N=$nm D=$(space.dim) output=$out")
