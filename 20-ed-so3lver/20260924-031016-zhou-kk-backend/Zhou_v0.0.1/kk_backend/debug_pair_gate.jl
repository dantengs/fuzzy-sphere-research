using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Random
include(joinpath(@__DIR__,"gate_n4_n6.jl"))
N=4
FuzzifiED.ObsNormRadSq=Float64(N)
spaces,Hden,Hpair=model(N)
pairmod=GetPairingMod(N,2,[0 1;0 0])
spin=(N-1)/2
ref_local=SingleSegCouple(2,1,GetPairIntTerms(N,2,[0 1;0 0]),[0,0,0])+
          SingleSegCouple(2,2,GetPairIntTerms(N,2,[0 1;0 0]),[0,0,0])
ref_cross=CoupleDecomps([pairmod',pairmod],ConvPsPot(spin,[1])...,[2 -2;0 0;0 0])+
          CoupleDecomps([pairmod,pairmod'],ConvPsPot(spin,[1])...,[-2 2;0 0;0 0])
pair=StoreComps(GetPairingObs(N,2,[0 1;0 0];norm_r2=Float64(N),mom_incr=false))
pair_reverse=StoreComps(SphereObs(pair.s2,pair.l2m,
                                  (l2,m2)->pair.get_comp(l2,-m2)))
for (name,obs) in (("cp",[pair',pair]),("pc",[pair,pair']))
    cc=ContactCouple(obs,[0 0;0 0;0 0],0)
    println("contact $name coeff=$(getproperty.(cc,:coeff))")
end
println("pseudopotential coeff=$(ConvPsPot((N-1)/2,[1])[2])")
localmode=FuzzifiED.SO3lver.AngModes(StoreComps(pair'*pair))
local_terms=SingleSegCouple(2,1,localmode,0,[0,0,0])+
            SingleSegCouple(2,2,localmode,0,[0,0,0])
cross=ContactCouple([pair',pair],[2 -2;0 0;0 0],0)+
      ContactCouple([pair,pair'],[-2 2;0 0;0 0],0)
cross_reverse=ContactCouple([pair_reverse',pair_reverse],[2 -2;0 0;0 0],0)+
              ContactCouple([pair_reverse,pair_reverse'],[-2 2;0 0;0 0],0)
for (a,b) in ((0,0),(0,1),(1,1))
    sp=spaces[(a,b,0)]
    R=BuildCompOperator(sp,Hpair)
    L=BuildCompOperator(sp,local_terms)
    C=BuildCompOperator(sp,cross)
    rng=MersenneTwister(10+a+b)
    X=hcat([normalize(randn(rng,sp.dim)) for _ in 1:5]...)
    Y=vec(hcat([R*X[:,j] for j in axes(X,2)]...))
    A=hcat(vec(hcat([L*X[:,j] for j in axes(X,2)]...)),
           vec(hcat([C*X[:,j] for j in axes(X,2)]...)),vec(X))
    coeff=A\Y
    println("block=($a,$b) coeff=$coeff residual=$(norm(A*coeff-Y)/norm(Y))")
    for (name,reference,candidate) in (("local",ref_local,local_terms),
                                       ("cross",ref_cross,cross),
                                       ("cross_reverse",ref_cross,cross_reverse))
        RR=BuildCompOperator(sp,reference)
        CC=BuildCompOperator(sp,candidate)
        cc,err=affine_probe(RR,CC,sp.dim;seed=102+a+b)
        println("block=($a,$b) $name coeff=$cc residual=$err")
    end
end
