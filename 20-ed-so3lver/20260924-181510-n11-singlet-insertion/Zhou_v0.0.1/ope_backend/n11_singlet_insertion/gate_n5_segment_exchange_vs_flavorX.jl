#!/usr/bin/env julia
# Odd-N low-dimensional empirical map from bare SO3lver segment exchange to
# the historical four-flavor X=GetFlavPermQNOffd([2,1,4,3]) and P operators.
# Reports vacuum, phi11 and T_F without assuming any N-dependent sign.
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Printf
include(joinpath(@__DIR__,"half_sector_probe_n5.jl"))
include(joinpath(@__DIR__,"four_flavor_reference.jl"))
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true

const NODD=5
const GTEST=0.9437
function best(rows,ell,c2,label)
    hits=filter(r->r.ell==ell && abs(r.c2-c2)<1e-4,rows)
    isempty(hits)&&error("missing $label")
    sort!(hits;by=r->r.energy)
    first(hits)
end
function segment_parity(space,level)
    image=PermFirstSecondSegs(space,level.state)
    p=dot(level.state,image)
    residual=norm(image-p*level.state)
    abs(abs(p)-1)<1e-6 && residual<1e-6 ||
        error("segment exchange not pure E=$(level.energy) p=$p residual=$residual")
    p,residual
end
function fock_parity(basis,level,qnf)
    op=Transf(basis,qnf)
    image=op*level.state
    p=dot(level.state,image)
    residual=norm(image-p*level.state)
    abs(abs(p)-1)<1e-6 && residual<1e-6 ||
        error("four-flavor transform not pure E=$(level.energy) p=$p residual=$residual")
    p,residual
end
function four_flavor()
    N=NODD;ne=2N;no=4N
    qnd=[GetNeQNDiag(no),GetLz2QNDiag(N,4),
         GetFlavQNDiag(N,4,Dict(1=>1,3=>-1)),
         GetFlavQNDiag(N,4,Dict(2=>1,4=>-1),2)]
    qnf=[GetParityQNOffd(N,4,[3,4,1,2],Dict(1=>-1,2=>-1)),
         GetFlavPermQNOffd(N,4,[[1,3]],Dict(1=>-1)),
         GetFlavPermQNOffd(N,4,[[2,4]],Dict(2=>-1)),
         GetFlavPermQNOffd(N,4,[2,1,4,3]),GetRotyQNOffd(N,4)]
    bvac=Basis(Confs(no,[ne,0,0,0],qnd),[1,1,1,1,1],qnf)
    c11=Confs(no,[ne,0,1,1],qnd)
    bphi=Basis(c11,[-1,-1,1],qnf[[1,4,5]])
    bt=Basis(c11,[1,1,1],qnf[[1,4,5]])
    bj=Basis(c11,[1,1,-1],qnf[[1,4,5]])
    h=hamiltonian_terms(N,1.0,-GTEST)
    l2=GetL2Terms(N,4);c2=GetC2Terms(N,4,:Sp)
    vac=best(label_states(bvac,h,l2,c2,24),0,0,"vacuum")
    phi=best(label_states(bphi,h,l2,c2,24),0,2,"phi11")
    t=best(label_states(bt,h,l2,c2,24),0,5,"T_F")
    j=best(label_states(bj,h,l2,c2,24),1,3,"J11")
    ((vacuum=(basis=bvac,level=vac),phi11=(basis=bphi,level=phi),
      T_F=(basis=bt,level=t),J11=(basis=bj,level=j)),qnf)
end
function zhou()
    N=NODD
    halfseg,halfspaces,hterms,c2terms=model(N)
    halfstates=states(N,halfspaces,halfseg,hterms,c2terms,24)
    phi=first(filter(r->abs(r.c2-2)<1e-4,halfstates[0]))
    t=first(filter(r->abs(r.c2-5)<1e-4,halfstates[0]))
    j=first(filter(r->abs(r.c2-3)<1e-4,halfstates[1]))
    qnd=[GetNeQNDiag(2N),GetLz2QNDiag(N,2),GetFlavQNDiag(N,2,[1,-1])]
    sec=stack([[ne,((N+1)*ne)%2,0] for ne in 0:2N])
    seg0=BuildSegSpaces(2N,sec,qnd,GetLzLpTerms(N,2),GetC2Terms(N,2,:SU),
                        [Float64[0.0]])[1]
    space0=BuildCompSpace([seg0,seg0],[2N,0,0],0)
    H=BuildCompOperator(space0,hterms)
    C=BuildCompOperator(space0,c2terms)
    energy,vectors=GetEigensystem(H,min(12,space0.dim-2);issymmetric=true,tol=1e-10)
    order=sortperm(real.(energy));energy=energy[order];vectors=vectors[:,order]
    cvals=[dot(vectors[:,i],C*Vector{Float64}(vectors[:,i])) for i in eachindex(energy)]
    ix=findfirst(i->abs(cvals[i])<1e-4,eachindex(energy))
    ix===nothing && error("missing Zhou vacuum")
    vac=(energy=real(energy[ix]),state=Vector{Float64}(vectors[:,ix]),c2=cvals[ix],h_residual=norm(H*Vector{Float64}(vectors[:,ix])-energy[ix]*vectors[:,ix]))
    (vacuum=(space=space0,level=vac),phi11=(space=halfspaces[1],level=phi),
     T_F=(space=halfspaces[1],level=t),J11=(space=halfspaces[2],level=j))
end
function main(args)
    length(args)==1 || error("usage: gate_n5_segment_exchange_vs_flavorX.jl NEW_OUTPUT.csv")
    out=abspath(args[1]);mkpath(dirname(out));ispath(out)&&error("refusing overwrite $out")
    f,qnf=four_flavor(); z=zhou()
    temp=out*".pending.$(getpid())"
    open(temp,"w") do io
        println(io,"N,g,role,E_four_flavor,E_two_segment,energy_difference,C2_four_flavor,C2_two_segment,old_P_eigen,old_X_eigen,bare_segment_exchange_eigen,old_X_over_bare_exchange,old_P_residual,old_X_residual,segment_exchange_residual")
        for role in (:vacuum,:phi11,:T_F,:J11)
            fr=getproperty(f,role);zr=getproperty(z,role)
            pfp,pres=fock_parity(fr.basis,fr.level,qnf[1])
            pfx,xres=fock_parity(fr.basis,fr.level,qnf[4])
            pseg,sres=segment_parity(zr.space,zr.level)
            err=abs(fr.level.energy-zr.level.energy)
            err<1e-8 || error("four-flavor/two-segment energy mismatch $role $err")
            @printf(io,"%d,%.17g,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                NODD,GTEST,string(role),fr.level.energy,zr.level.energy,err,
                fr.level.c2,zr.level.c2,pfp,pfx,pseg,pfx/pseg,pres,xres,sres)
            println("ODD_PARITY role=$role E_fock=$(fr.level.energy) E_zhou=$(zr.level.energy) P_old=$pfp X_old=$pfx P_segment=$pseg X_over_segment=$(pfx/pseg)")
        end
    end
    mv(temp,out;force=false)
    println("N5_PARITY_MAPPING_SAVED $out")
end
abspath(PROGRAM_FILE)==abspath(@__FILE__) && main(ARGS)
