#!/usr/bin/env julia
# Same-(E,L,C2,P) N4/N6 rank-two Fock-vs-SO3lver matrix-element gate.
# Compares B_rho/B_Delta local and cross parts on actual vacuum/stress states,
# with phi-density phase anchors. Writes all raw values before status gating.

using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
using Printf
include(joinpath(@__DIR__,"four_flavor_reference.jl"))
include(joinpath(@__DIR__,"ZhouGenerator.jl"))
using .ZhouGenerator
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
sha(path)=bytes2hex(open(sha256,path))

function checked(path)
    data=joinpath(path,"payload.jls")
    sha(data)==strip(read(joinpath(path,"sha256.txt"),String)) || error("bad SHA $path")
    open(deserialize,data)
end
function select(rows,ell,c2,energy,label)
    hits=filter(r->r.ell==ell && abs(r.c2-c2)<1e-4 && abs(r.energy-energy)<1e-7,rows)
    length(hits)==1 || error("missing/nonunique $label hits=$(length(hits))")
    only(hits)
end
function select_cached(saved,result,ell,c2,energy,label)
    hits=[i for i in eachindex(saved.energy) if abs(result.rows[i].c2-c2)<1e-4 &&
          abs(saved.energy[i]-energy)<1e-7]
    length(hits)==1 || error("missing/nonunique cached $label hits=$(length(hits))")
    i=only(hits)
    result.rows[i].rh<1e-6 && result.rows[i].rc<1e-6 || error("bad cached residual $label")
    (energy=saved.energy[i],ell=ell,c2=result.rows[i].c2,
     state=Vector{Float64}(saved.vectors[:,i]),index=i)
end
function align(vac,phi,stress,op0,op2)
    a=dot(phi.state,op0*vac.state)
    abs(a)>1e-12 || error("vacuum-to-phi phase pivot vanished")
    phi=merge(phi,(state=sign(a)*phi.state,))
    b=dot(stress.state,op2*phi.state)
    abs(b)>1e-12 || error("phi-to-stress phase pivot vanished")
    stress=merge(stress,(state=sign(b)*stress.state,))
    vac,phi,stress,abs(a),abs(b)
end
function four_flavor_spaces(N)
    nf=4;no=4N;ne=2N
    qnd=[GetNeQNDiag(no),GetLz2QNDiag(N,nf),
         GetFlavQNDiag(N,nf,Dict(1=>1,3=>-1)),
         GetFlavQNDiag(N,nf,Dict(2=>1,4=>-1),2)]
    qnf=[GetParityQNOffd(N,nf,[3,4,1,2],Dict(1=>-1,2=>-1)),
         GetFlavPermQNOffd(N,nf,[[1,3]],Dict(1=>-1)),
         GetFlavPermQNOffd(N,nf,[[2,4]],Dict(2=>-1)),
         GetFlavPermQNOffd(N,nf,[2,1,4,3]),GetRotyQNOffd(N,nf)]
    cfs=Confs(no,[ne,0,0,0],qnd)
    Basis(cfs,[1,1,1,1,1],qnf),Basis(cfs,[-1,1,1,-1,1],qnf)
end
function direct_parts(N)
    FuzzifiED.ObsNormRadSq=Float64(N)
    maskA=Diagonal([1,0,1,0]) |> Matrix
    maskB=Diagonal([0,1,0,1]) |> Matrix
    rhoA=StoreComps(GetDensityObs(N,4,maskA;norm_r2=Float64(N)))
    rhoB=StoreComps(GetDensityObs(N,4,maskB;norm_r2=Float64(N)))
    omegaA=zeros(Int,4,4);omegaA[1,3]=1
    omegaB=zeros(Int,4,4);omegaB[2,4]=1
    pairA=StoreComps(GetPairingObs(N,4,omegaA;norm_r2=Float64(N),mom_incr=false))
    pairB=StoreComps(GetPairingObs(N,4,omegaB;norm_r2=Float64(N),mom_incr=false))
    obs=(rho_A=rhoA'*rhoA,rho_B=rhoB'*rhoB,
         rho_cross=rhoA'*rhoB+rhoB'*rhoA,
         pair_A=pairA'*pairA,pair_B=pairB'*pairB,
         pair_AB=pairA'*pairB,pair_BA=pairB'*pairA)
    Dict(name=>SimplifyTerms(GetComponent(value,2,0)) for (name,value) in pairs(obs))
end
function zhou_parts(N)
    FuzzifiED.ObsNormRadSq=Float64(N)
    rho=StoreComps(GetDensityObs(N,2;norm_r2=Float64(N)))
    pair=StoreComps(GetPairingObs(N,2,[0 1;0 0];norm_r2=Float64(N),mom_incr=false))
    pair_up=StoreComps(SphereObs(pair.s2,pair.l2m,
        (l2,m2)->(isodd(m2÷2) ? -1 : 1)*pair.get_comp(l2,-m2)))
    rlocal=AngModes(StoreComps(rho'*rho))
    plocal=AngModes(StoreComps(pair_up'*pair_up))
    q=[0,0,0];scale=inv(N*sqrt(4π))
    Dict(:rho_A=>SingleSegCouple(2,1,rlocal,4,q),
         :rho_B=>SingleSegCouple(2,2,rlocal,4,q),
         :rho_cross=>2scale*ContactCouple([rho,rho],[0 0;0 0;0 0],4),
         :pair_A=>SingleSegCouple(2,1,plocal,4,q),
         :pair_B=>SingleSegCouple(2,2,plocal,4,q),
         :pair_AB=>scale*ContactCouple([pair_up',pair_up],[2 -2;0 0;0 0],4),
         :pair_BA=>scale*ContactCouple([pair_up,pair_up'],[-2 2;0 0;0 0],4))
end
function run_one(N,cache,io)
    targets=N==4 ? (vac=4.1765791859805326,phi=5.6547085807364237,
                    stress=(11.258669497628311,19.804987472478764)) :
                   (vac=7.1988078098872395,phi=8.427281788988168,
                    stress=(13.234334675487244,))
    be,bphi=four_flavor_spaces(N)
    h=hamiltonian_terms(N,1.0,-0.9437)
    l2=GetL2Terms(N,4);c2=GetC2Terms(N,4,:Sp)
    even=label_states(be,h,l2,c2,48)
    phis=label_states(bphi,h,l2,c2,32)
    fv=select(even,0,0,targets.vac,"fock vacuum")
    fp=select(phis,0,2,targets.phi,"fock phi")
    density=GetDensityObs(N,4,GAMMA2;norm_r2=Float64(N))
    n00=Operator(be,bphi,SimplifyTerms(GetComponent(density,0,0));red_q=1)
    n20=Operator(bphi,be,SimplifyTerms(GetComponent(density,2,0));red_q=1)

    seg=checked(joinpath(cache,"segment_spaces.ckpt")).spaces
    sp0=BuildCompSpace([seg[1],seg[1]],[2N,0,0],0)
    sp2=BuildCompSpace([seg[1],seg[1]],[2N,0,0],4)
    eig0=checked(joinpath(cache,"blocks","s0_s0_L0","eig.ckpt"))
    res0=checked(joinpath(cache,"blocks","s0_s0_L0","result_h.ckpt"))
    eig2=checked(joinpath(cache,"blocks","s0_s0_L2","eig.ckpt"))
    res2=checked(joinpath(cache,"blocks","s0_s0_L2","result_h.ckpt"))
    zv=select_cached(eig0,res0,0,0,targets.vac,"Zhou vacuum")
    zp=select_cached(eig0,res0,0,2,targets.phi,"Zhou phi")
    localdensity=AngModes(GetDensityObs(N,2,Matrix{Int}(I,2,2);norm_r2=Float64(N)))
    q=[0,0,0]
    cpd0=SingleSegCouple(2,1,FilterL2(localdensity,0),0,q)-
         SingleSegCouple(2,2,FilterL2(localdensity,0),0,q)
    cpd2=SingleSegCouple(2,1,FilterL2(localdensity,2),4,q)-
         SingleSegCouple(2,2,FilterL2(localdensity,2),4,q)
    z00=BuildCompOperator(sp0,cpd0)
    z20=BuildCompOperator(sp0,sp2,cpd2,4)
    fparts=direct_parts(N)
    zparts=zhou_parts(N)
    rho_full=StoreComps(GetDensityObs(N,4;norm_r2=Float64(N)))
    omega=zeros(Int,4,4);omega[1,3]=1;omega[2,4]=1
    pair_full=StoreComps(GetPairingObs(N,4,omega;norm_r2=Float64(N),mom_incr=false))
    fullterms=Dict(:rho=>SimplifyTerms(GetComponent(StoreComps(rho_full'*rho_full),2,0)),
                   :pair=>SimplifyTerms(GetComponent(StoreComps(pair_full'*pair_full),2,0)))
    fullzhou=generator_candidates(N;rank=2)
    for energy in targets.stress
        fs=select(even,2,0,energy,"fock stress")
        zs=select_cached(eig2,res2,2,0,energy,"Zhou stress")
        fa,fp2,fs2,fnorm,fstress=align(fv,fp,fs,n00,n20)
        za,zp2,zs2,znorm,zstress=align(zv,zp,zs,z00,z20)
        abs(fnorm-znorm)<1e-8 || error("vector normalization mismatch N=$N")
        abs(fstress-zstress)<1e-8 || error("stress phase anchor mismatch N=$N")
        fvals=Dict{Symbol,Float64}();zvals=Dict{Symbol,Float64}()
        for name in (:rho_A,:rho_B,:rho_cross,:pair_A,:pair_B,:pair_AB,:pair_BA)
            # The individual A/B and ordered-cross pieces do not separately
            # preserve the off-diagonal QN projectors of `be`. The one-basis
            # Operator constructor defaults to red_q=1 and is invalid here.
            fock=real(dot(fs2.state,Operator(be,be,fparts[name];red_q=0,sym_q=0)*fa.state))
            zhou=real(dot(zs2.state,BuildCompOperator(sp0,sp2,zparts[name],4)*za.state))
            fvals[name]=fock;zvals[name]=zhou
            @printf(io,"%d,%.17g,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                N,energy,string(name),fock,zhou,zhou-fock,fnorm,znorm,fstress,zstress)
            println("N=$N stressE=$energy part=$name Fock=$fock Zhou=$zhou diff=$(zhou-fock)")
            flush(stdout)
        end
        for kind in (:rho,:pair)
            terms=fullterms[kind]
            cpd=kind==:rho ? fullzhou.density_squared : fullzhou.symplectic_pair_squared
            fock_safe=real(dot(fs2.state,Operator(be,be,terms;red_q=0,sym_q=0)*fa.state))
            fock_default=real(dot(fs2.state,Operator(be,terms)*fa.state))
            zhou=real(dot(zs2.state,BuildCompOperator(sp0,sp2,cpd,4)*za.state))
            partnames=kind==:rho ? (:rho_A,:rho_B,:rho_cross) :
                                  (:pair_A,:pair_B,:pair_AB,:pair_BA)
            abs(sum(fvals[n] for n in partnames)-fock_safe)<1e-9 ||
                error("four-flavor part sum mismatch $kind N=$N E=$energy")
            abs(sum(zvals[n] for n in partnames)-zhou)<1e-9 ||
                error("Zhou part sum mismatch $kind N=$N E=$energy")
            for (label,value) in (("$(kind)_full_redq0",fock_safe),
                                  ("$(kind)_full_default_redq1",fock_default))
                @printf(io,"%d,%.17g,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                    N,energy,label,value,zhou,zhou-value,fnorm,znorm,fstress,zstress)
                println("N=$N stressE=$energy part=$label Fock=$value Zhou=$zhou diff=$(zhou-value)")
            end
        end
    end
end
function main(args)
    length(args)==3 || error("usage: gate_rank2_state_amplitudes.jl N4-cache N6-cache output.csv")
    out=abspath(args[3]);mkpath(dirname(out));ispath(out)&&error("refuse overwrite $out")
    temp=out*".pending.$(getpid())"
    open(temp,"w") do io
        println(io,"N,stress_energy,part,fock_amplitude,zhou_reduced_amplitude,difference,fock_density_norm,zhou_density_norm,fock_phi_stress_anchor,zhou_phi_stress_anchor")
        run_one(4,abspath(args[1]),io)
        run_one(6,abspath(args[2]),io)
    end
    mv(temp,out;force=false)
    println("RANK2_STATE_AMPLITUDES_SAVED $out")
end
abspath(PROGRAM_FILE)==abspath(@__FILE__) && main(ARGS)
