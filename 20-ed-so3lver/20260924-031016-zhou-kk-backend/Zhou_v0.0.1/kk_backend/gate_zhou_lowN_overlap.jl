#!/usr/bin/env julia
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
include(joinpath(@__DIR__,"gate_n4_n6.jl"))
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true

function solved(H,space)
    op=BuildCompOperator(space,H)
    count=min(30,space.dim-1)
    count>=2 || error("Small-N block has insufficient states")
    E,V=GetEigensystem(op,count;issymmetric=true,tol=1e-10)
    order=sortperm(E)
    Float64.(E[order]),Matrix{Float64}(V[:,order])
end

for (N,g,old_e) in ((4,0.86429,(5.017241228297686,11.952348034532537,14.083553000000007)),
                    (6,0.8617,(8.519223127468432,14.118846323478296,16.154074455461434)))
    spaces,Hden,Hpair=model(N)
    source=spaces[(0,0,0)];target=spaces[(0,0,1)]
    H=Hden-g*Hpair
    Es,Vs=solved(H,source)
    Et,Vt=solved(H,target)
    find_e(E,x)=begin
        i=argmin(abs.(E.-x))
        abs(E[i]-x)<1e-6 || error("Missing matched historical energy $x; nearest $(E[i])")
        i
    end
    vi=find_e(Es,old_e[1]);si=find_e(Es,old_e[2]);di=find_e(Et,old_e[3])
    candidates=generator_candidates(N)
    ops=(BuildCompOperator(source,target,candidates.density_squared,2),
         BuildCompOperator(source,target,candidates.symplectic_pair_squared,2))
    images=[op*Vs[:,vi] for op in ops]
    G=[dot(images[i],images[j]) for i in 1:2,j in 1:2]
    amplitudes=[dot(Vt[:,di],op*Vs[:,si]) for op in ops]
    projected=[Vt'*im for im in images]
    println("N=$N Zhou exact-L energies=(E0=$(Es[vi]),S=$(Es[si]),dS=$(Et[di]))")
    println("N=$N Zhou vacuum_gram=$G calibration_amplitudes=$amplitudes")
    println("N=$N Zhou candidate_target_energies=$Et")
    println("N=$N Zhou vacuum_target_overlaps=$projected")
    FuzzifiED.ObsNormRadSq=Float64(N)
    pair=StoreComps(GetPairingObs(N,2,[0 1;0 0];
                                   norm_r2=Float64(N),mom_incr=false))
    up=StoreComps(SphereObs(pair.s2,pair.l2m,
                            (l2,m2)->pair.get_comp(l2,-m2)))
    mode=FuzzifiED.SO3lver.AngModes(StoreComps(up'*up))
    local_parts=-(SingleSegCouple(2,1,mode,2,[0,0,0])+
                  SingleSegCouple(2,2,mode,2,[0,0,0]))
    cross_scale=inv(N*sqrt(4π))
    cross_parts=-cross_scale*(
        ContactCouple([up',up],[2 -2;0 0;0 0],2)+
        ContactCouple([up,up'],[-2 2;0 0;0 0],2))
    partops=(BuildCompOperator(source,target,local_parts,2),
             BuildCompOperator(source,target,cross_parts,2))
    partimages=[op*Vs[:,vi] for op in partops]
    partgram=[dot(partimages[i],partimages[j]) for i in 1:2,j in 1:2]
    partamps=[dot(Vt[:,di],op*Vs[:,si]) for op in partops]
    println("N=$N Zhou pair_parts vacuum_gram=$partgram calibration_amplitudes=$partamps")
    # `GetElectronObs(...;mom_incr=false)` and the SO3lver electron mode differ
    # by i^(2m); for integer pair m this is (-1)^m. Test this source-derived
    # phase without changing the production candidate definition.
    up_phased=StoreComps(SphereObs(pair.s2,pair.l2m,
                     (l2,m2)->(isodd(m2÷2) ? -1 : 1)*pair.get_comp(l2,-m2)))
    phased_mode=FuzzifiED.SO3lver.AngModes(StoreComps(up_phased'*up_phased))
    phased_local=-(SingleSegCouple(2,1,phased_mode,2,[0,0,0])+
                   SingleSegCouple(2,2,phased_mode,2,[0,0,0]))
    phased_cross=-cross_scale*(
        ContactCouple([up_phased',up_phased],[2 -2;0 0;0 0],2)+
        ContactCouple([up_phased,up_phased'],[-2 2;0 0;0 0],2))
    phased_ops=(BuildCompOperator(source,target,phased_local,2),
                BuildCompOperator(source,target,phased_cross,2))
    phased_images=[op*Vs[:,vi] for op in phased_ops]
    phased_gram=[dot(phased_images[i],phased_images[j]) for i in 1:2,j in 1:2]
    phased_amps=[dot(Vt[:,di],op*Vs[:,si]) for op in phased_ops]
    println("N=$N Zhou pair_parts_phase_corrected vacuum_gram=$phased_gram calibration_amplitudes=$phased_amps")
    fock_gram=N==4 ?
        [2.737239653897354e-6 -2.3098271880807886e-6;
         -2.3098271880807886e-6 2.751832528915396e-6] :
        [2.949486985433254e-6 -2.2271163321216176e-6;
         -2.2271163321216176e-6 2.981246165065346e-6]
    fock_amps=N==4 ? [0.0024270767631966008,0.0043962842498977105] :
                     [0.0019386120763104735,0.0033437969661844007]
    maximum(abs,phased_gram-fock_gram)<1e-12 || error("N=$N pair image Gram differs from Fock")
    isapprox(abs.(phased_amps),abs.(fock_amps);atol=1e-10,rtol=1e-8) ||
        error("N=$N pair calibration pieces differ from Fock")
    production_image=ops[2]*Vs[:,vi]
    norm(production_image-sum(phased_images))<1e-10 ||
        error("N=$N production pair candidate differs from phase-corrected pieces")
    nmod=GetDensityMod(N,2,[1 0;0 1])
    pairmod=GetPairingMod(N,2,[0 1;0 0])
    spin=(N-1)/2
    c2seg=GetC2Terms(N,2,:SU)+0.5*GetPolTerms(N,2)
    cpd_c2=SingleSegCouple(2,1,c2seg,[0,0,0])+
           SingleSegCouple(2,2,c2seg,[0,0,0])+
           CoupleDecomps([nmod,nmod],
               ConvPsPot(Dict([2spin-l=>0.5 for l in 0:2spin]))...,
               [0 0;0 0;0 0])+
           CoupleDecomps([pairmod',pairmod],
               ConvPsPot(Dict([2spin-l=>-1 for l in 0:2:2spin]))...,
               [2 -2;0 0;0 0])+
           CoupleDecomps([pairmod,pairmod'],
               ConvPsPot(Dict([2spin-l=>-1 for l in 0:2:2spin]))...,
               [-2 2;0 0;0 0])
    C0=BuildCompOperator(source,cpd_c2)
    C1=BuildCompOperator(target,cpd_c2)
    labels=(dot(Vs[:,vi],C0*Vs[:,vi]),
            dot(Vs[:,si],C0*Vs[:,si]),
            dot(Vt[:,di],C1*Vt[:,di]))
    println("N=$N Zhou anchor_C2=",labels)
    maximum(abs,labels)<1e-8 || error("N=$N anchor Casimir label mismatch")
    space2=spaces[(0,0,2)]
    E2,V2=solved(H,space2)
    old_stress_energy=N==4 ? 11.79787057361985 : 14.23965276848976
    stress_id=find_e(E2,old_stress_energy)
    C2stress=BuildCompOperator(space2,cpd_c2)
    stress_c2=dot(V2[:,stress_id],C2stress*V2[:,stress_id])
    abs(stress_c2)<1e-8 || error("N=$N stress Casimir mismatch")
    ops12=(BuildCompOperator(target,space2,candidates.density_squared,2),
           BuildCompOperator(target,space2,candidates.symplectic_pair_squared,2))
    cg12=Float64(FuzzifiED.SO3lver.clebschgordan(1,0,1,0,2,0))
    physical_amplitudes=[dot(V2[:,stress_id],op*Vt[:,di])*cg12 for op in ops12]
    old_amplitudes=N==4 ? [0.0006633766514417635,0.0009539455539599003] :
                          [0.0005690972299797062,0.0005823525254569258]
    println("N=$N Zhou L1→L2 CG=$cg12 m0_amplitudes=$physical_amplitudes",
            " reduced_amplitudes=$(physical_amplitudes./cg12) stress_C2=$stress_c2")
    isapprox(abs.(physical_amplitudes),old_amplitudes;atol=1e-10,rtol=1e-8) ||
        error("N=$N L1→L2 old-Fock matrix elements disagree")
    ops10=(BuildCompOperator(target,source,candidates.density_squared,2),
           BuildCompOperator(target,source,candidates.symplectic_pair_squared,2))
    forward=[dot(Vt[:,di],op*Vs[:,si]) for op in ops]
    reverse=[dot(Vs[:,si],op*Vt[:,di]) for op in ops10]
    conjugacy_error=maximum(abs.(reverse .+ sqrt(3).*conj.(forward)))
    println("N=$N L1→L0 reduced_forward=$forward reduced_reverse=$reverse",
            " Hermitian_CG_error=$conjugacy_error")
    conjugacy_error<1e-10 || error("N=$N L1→L0 reduced Hermiticity failed")
    ops21=(BuildCompOperator(space2,target,candidates.density_squared,2),
           BuildCompOperator(space2,target,candidates.symplectic_pair_squared,2))
    reverse21=[dot(Vt[:,di],op*V2[:,stress_id]) for op in ops21]
    forward12=[dot(V2[:,stress_id],op*Vt[:,di]) for op in ops12]
    l2_conjugacy_error=maximum(abs.(reverse21 .+ sqrt(5/3).*conj.(forward12)))
    println("N=$N L2→L1 reduced_forward=$forward12 reduced_reverse=$reverse21",
            " Hermitian_CG_error=$l2_conjugacy_error")
    l2_conjugacy_error<1e-10 || error("N=$N L2→L1 reduced Hermiticity failed")
    for (name,terms) in pairs(candidates)
        self=BuildCompOperator(space2,space2,terms,2)
        x=V2[:,stress_id]
        y=V2[:,mod1(stress_id+1,size(V2,2))]
        herm_error=abs(dot(x,self*y)-dot(self*x,y))
        println("N=$N L2→L2 $name Hermitian_probe_error=$herm_error")
        herm_error<1e-10 || error("N=$N L2→L2 reduced Hermiticity failed")
    end
    space3=spaces[(0,0,3)]
    E3,V3=solved(H,space3)
    C2spin3=BuildCompOperator(space3,cpd_c2)
    cg23=Float64(FuzzifiED.SO3lver.clebschgordan(2,0,1,0,3,0))
    isapprox(cg23,sqrt(3/5);atol=1e-14) || error("Wrong L2→L3 CG")
    ops23=(BuildCompOperator(space2,space3,candidates.density_squared,2),
           BuildCompOperator(space2,space3,candidates.symplectic_pair_squared,2))
    references=N==4 ?
        [(11.797870573619873,13.358325890040579,
          [-0.006601450376339495,0.004465303896270274]),
         (14.718055365444537,13.358325890040579,
          [0.002651905658229374,-0.0013009733510174859])] :
        [(14.239652768489862,15.703169284789398,
          [-0.0033917895057290043,0.0036265590036014617]),
         (14.239652768489862,17.713924439848217,
          [0.0004676262008476704,0.0002541695198415045])]
    for (es,et,old) in references
        i=find_e(E2,es);j=find_e(E3,et)
        abs(dot(V2[:,i],C2stress*V2[:,i]))<1e-8 ||
            error("N=$N L2 Fock-matched source C2 mismatch")
        abs(dot(V3[:,j],C2spin3*V3[:,j]))<1e-8 ||
            error("N=$N L3 Fock-matched target C2 mismatch")
        measured=[dot(V3[:,j],op*V2[:,i])*cg23 for op in ops23]
        phase=sign(measured[1]/old[1])
        max_error=maximum(abs.(measured .- phase.*old))
        println("N=$N Zhou L2→L3 E_source=$(E2[i]) E_target=$(E3[j])",
                " CG=$cg23 m0_amplitudes=$measured old_amplitudes=$old",
                " phase=$phase max_error=$max_error")
        max_error<1e-9 || error("N=$N L2→L3 Fock/CG matrix-element mismatch")
    end
    weighted_gram=zeros(Float64,2,2)
    for (space,weight) in ((target,3/5),(space2,1.0),(space3,7/5))
        gram_ops=(BuildCompOperator(space2,space,candidates.density_squared,2),
                  BuildCompOperator(space2,space,candidates.symplectic_pair_squared,2))
        images=[op*V2[:,stress_id] for op in gram_ops]
        weighted_gram .+= weight.*[dot(images[i],images[j]) for i in 1:2,j in 1:2]
    end
    fock_full_gram=N==4 ?
        [0.0015982214506914164 8.548708312695858e-5;
         8.548708312695858e-5 8.840311764172657e-5] :
        [0.00036853793538957883 6.175256132111444e-6;
         6.175256132111444e-6 5.0642865442461626e-5]
    gram_error=maximum(abs.(weighted_gram-fock_full_gram))
    println("N=$N L2 all-q full-image Gram=$weighted_gram",
            " Fock_Gram=$fock_full_gram max_error=$gram_error")
    gram_error<1e-10 || error("N=$N full angular image Gram does not match Fock")
end
