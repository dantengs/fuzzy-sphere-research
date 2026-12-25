#!/usr/bin/env julia
# Compare the historical cross-sector acceleration flag with the full path.
using FuzzifiED
using LinearAlgebra
include(joinpath(@__DIR__,"legacy_dqcp_k_projection_20260905.jl"))

for N in (4,6)
    out=joinpath(ARGS[1],"fock_n$(N)")
    v0=N==4 ? -0.86429 : -0.8617
    opt=parse_cli(["--nm=$(N)","--states=24","--target-states=36",
                   "--num-th=16","--v0=$v0","--outdir=$out"])
    context=run(opt;return_context=true)
    ws=context.workspace
    s=ws.sectors.singlet_source
    t=ws.sectors.singlet_target
    v=context.anchors.vacuum.state
    scalar=context.anchors.singlet.state
    alpha=context.summary.alpha_current
    delta_s=context.summary.delta_s
    descendant,_=pick_nearest_dimension(context.levels.singlet_target,1,0,
                                        context.anchors.vacuum.energy,alpha,delta_s+1)
    candidates=dqcp_local_generator_candidates(ws.spec;include_gradient=false)
    for red_q in (0,1)
        images=[Operator(s.basis,t.basis,terms;red_q)*v for terms in candidates.components]
        amplitudes=[dot(descendant.state,
                        Operator(s.basis,t.basis,terms;red_q)*scalar)
                    for terms in candidates.components]
        gram=real.([dot(images[i],images[j]) for i in 1:2,j in 1:2])
        println("N=$N red_q=$red_q vacuum_gram=$gram calibration_amplitudes=$amplitudes")
        println("N=$N red_q=$red_q energies=(E0=$(context.anchors.vacuum.energy),",
                " S=$(context.anchors.singlet.energy),dS=$(descendant.energy))")
    end
    for (label,values,operators) in
        (("qnd_only",Int[],QNOffd[]),
         ("PH_plus",[1],ws.qnf00[1:1]),
         ("PH_Cartan_exchange_plus",[1,1,1,1],ws.qnf00[1:4]),
         ("full_old_target",[1,1,1,1,-1],ws.qnf00))
        target_basis=isempty(values) ? Basis(ws.cfs00) :
            Basis(ws.cfs00,values,operators)
        images=[Operator(s.basis,target_basis,terms;red_q=0)*v
                for terms in candidates.components]
        gram=real.([dot(images[i],images[j]) for i in 1:2,j in 1:2])
        println("N=$N target_projection=$label dimension=$(target_basis.dim) vacuum_gram=$gram")
    end
    omegaA=zeros(Int,4,4);omegaA[3,1]=1
    omegaB=zeros(Int,4,4);omegaB[4,2]=1
    PA=StoreComps(GetPairingObs(N,4,omegaA;norm_r2=Float64(N),mom_incr=false))
    PB=StoreComps(GetPairingObs(N,4,omegaB;norm_r2=Float64(N),mom_incr=false))
    pair_local=GetComponent(StoreComps(PA'*PA+PB'*PB),1,0)
    pair_cross=GetComponent(StoreComps(PA'*PB+PB'*PA),1,0)
    fullbasis=Basis(ws.cfs00)
    parts=(pair_local,pair_cross)
    full_images=[Operator(s.basis,fullbasis,terms;red_q=0)*v for terms in parts]
    partgram=real.([dot(full_images[i],full_images[j]) for i in 1:2,j in 1:2])
    partamps=[dot(descendant.state,
                  Operator(s.basis,t.basis,terms;red_q=0)*scalar)
              for terms in parts]
    println("N=$N Fock pair_parts vacuum_gram=$partgram calibration_amplitudes=$partamps")
end
