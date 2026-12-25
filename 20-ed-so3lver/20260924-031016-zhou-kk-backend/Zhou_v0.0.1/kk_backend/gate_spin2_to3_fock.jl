#!/usr/bin/env julia
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
include(joinpath(@__DIR__,"legacy_dqcp_k_projection_20260905.jl"))
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
cg=Float64(FuzzifiED.SO3lver.clebschgordan(2,0,1,0,3,0))
isapprox(abs(cg),sqrt(3/5);atol=1e-14) || error("Wrong L2→L3 CG")
for (N,v0) in ((4,-0.86429),(6,-0.8617))
    spec=dqcp_model_spec(N,1.0,v0)
    ws=build_workspace(spec)
    source,_=diagonalize_sector(ws.sectors.singlet_source,
        ws.h_terms,ws.l2_terms,ws.c2_terms,30;num_th=16)
    target,_=diagonalize_sector(ws.sectors.singlet_target,
        ws.h_terms,ws.l2_terms,ws.c2_terms,36;num_th=16)
    c=dqcp_local_generator_candidates(spec;include_gradient=false)
    pairs=Tuple{Any,Any}[(s,t) for s in source for t in target
        if s.ell==2 && t.ell==3 && near(s.c2,t.c2)]
    isempty(pairs) && error("N=$N no matched L2/L3 representation in old Fock window")
    sort!(pairs;by=st->(abs(st[1].c2),st[1].energy,st[2].energy))
    for (stress,tertiary) in Iterators.take(pairs,4)
        amps=[dot(tertiary.state,
                  Operator(ws.sectors.singlet_source.basis,
                           ws.sectors.singlet_target.basis,terms;red_q=0)*stress.state)
              for terms in c.components]
        println("N=$N Fock L2→L3 E_source=$(stress.energy) E_target=$(tertiary.energy)",
                " C2_source=$(stress.c2) C2_target=$(tertiary.c2)",
                " CG=$cg m0_amplitudes=$amps reduced_amplitudes=$(amps./cg)")
    end
end
