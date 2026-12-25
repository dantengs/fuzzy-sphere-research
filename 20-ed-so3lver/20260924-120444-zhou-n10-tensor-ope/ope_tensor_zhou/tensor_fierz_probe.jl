#!/usr/bin/env julia
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
include(ENV["ZHOU_TENSOR_TERMS"])
using .ZhouTensorLocalTerms

function probe(nm)
    FuzzifiED.ElementType=Float64
    ma=Diagonal(Float64[1,0,1,0]) |> Matrix
    mb=Diagonal(Float64[0,1,0,1]) |> Matrix
    pa=zeros(Float64,4,4);pa[1,3]=1
    pb=zeros(Float64,4,4);pb[2,4]=1
    na=GetDensityObs(nm,4,ma;norm_r2=1.0)
    nb=GetDensityObs(nm,4,mb;norm_r2=1.0)
    da=GetPairingObs(nm,4,pa;norm_r2=1.0,mom_incr=false)
    db=GetPairingObs(nm,4,pb;norm_r2=1.0,mom_incr=false)
    k=nm/(4π)
    want=direct_tensor_terms(nm,:G)
    candidate=(4/sqrt(20))*(na*na+nb*nb-na*nb-k*(na+nb)-2*(da'*db+db'*da))
    got=SimplifyTerms(GetComponent(candidate,0,0))
    println("FIERZ N=$nm error_terms=$(term_error(want,got))")
    for (factor,obs) in (("AA",na*na),("BB",nb*nb),("AB",na*nb),
                         ("N",na+nb),("PAIR_AB",da'*db),("PAIR_BA",db'*da))
        println("FACTOR N=$nm label=$factor terms=$(length(SimplifyTerms(GetComponent(obs,0,0))))")
    end
end

for nm in (isempty(ARGS) ? (2,4) : Tuple(parse.(Int,ARGS)))
    probe(nm)
end
