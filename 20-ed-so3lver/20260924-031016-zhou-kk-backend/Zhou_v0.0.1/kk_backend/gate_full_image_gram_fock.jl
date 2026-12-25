#!/usr/bin/env julia
using FuzzifiED
using LinearAlgebra
include(joinpath(@__DIR__,"legacy_dqcp_k_projection_20260905.jl"))
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
for (N,v0) in ((4,-0.86429),(6,-0.8617))
    spec=dqcp_model_spec(N,1.0,v0)
    ws=build_workspace(spec)
    levels,_=diagonalize_sector(ws.sectors.singlet_source,
        ws.h_terms,ws.l2_terms,ws.c2_terms,30;num_th=16)
    stress=pick(levels,2,0;index=1)
    FuzzifiED.ObsNormRadSq=Float64(N)
    density=StoreComps(GetDensityObs(N,4;norm_r2=Float64(N)))
    pairing=StoreComps(GetPairingObs(N,4,spec.omega;
                                          norm_r2=Float64(N),mom_incr=false))
    density2=StoreComps(density'*density)
    pairing2=StoreComps(pairing'*pairing)
    G=zeros(ComplexF64,2,2)
    for q in -1:1
        cfs=Confs(4N,[2N,2q,0,0],ws.qnd)
        target=Basis(cfs)
        terms=(GetComponent(density2,1,q),
               (isodd(q) ? -1 : 1)*GetComponent(pairing2,1,-q))
        images=[Operator(ws.sectors.singlet_source.basis,target,t;red_q=0)*stress.state
                for t in terms]
        for i in 1:2,j in 1:2
            G[i,j]+=dot(images[i],images[j])
        end
        println("N=$N Fock q=$q full_target_dim=$(target.dim)",
                " candidate_image_norm2=",real.([dot(im,im) for im in images]))
    end
    println("N=$N Fock L2 stress_E=$(stress.energy) C2=$(stress.c2)",
            " all_q_full_image_Gram=",real.(G))
end
