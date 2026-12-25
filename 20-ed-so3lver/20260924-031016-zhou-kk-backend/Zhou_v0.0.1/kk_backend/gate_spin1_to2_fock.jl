#!/usr/bin/env julia
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
include(joinpath(@__DIR__,"legacy_dqcp_k_projection_20260905.jl"))
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true

cg=FuzzifiED.SO3lver.clebschgordan(1,0,1,0,2,0)
isapprox(cg,sqrt(2/3);atol=1e-14) || error("Wrong L1→L2 CG")
for (N,v0) in ((4,-0.86429),(6,-0.8617))
    spec=dqcp_model_spec(N,1.0,v0)
    ws=build_workspace(spec)
    source,diag_s=diagonalize_sector(ws.sectors.singlet_source,
        ws.h_terms,ws.l2_terms,ws.c2_terms,30;num_th=16)
    target,diag_t=diagonalize_sector(ws.sectors.singlet_target,
        ws.h_terms,ws.l2_terms,ws.c2_terms,36;num_th=16)
    vacuum=pick(source,0,0;index=1)
    singlet=pick(source,0,0;index=2)
    stress=pick(source,2,0;index=1)
    dS=pick(target,1,0;index=1)
    c=dqcp_local_generator_candidates(spec;include_gradient=false)
    amps=ComplexF64[]
    for terms in c.components
        op=Operator(ws.sectors.singlet_target.basis,
                    ws.sectors.singlet_source.basis,terms;red_q=0)
        push!(amps,dot(stress.state,op*dS.state))
    end
    println("N=$N Fock L1→L2 E_dS=$(dS.energy) E_stress=$(stress.energy)",
            " C2_dS=$(dS.c2) C2_stress=$(stress.c2)",
            " CG=$cg m0_amplitudes=$amps reduced_amplitudes=$(amps./cg)")
end
