#!/usr/bin/env julia
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true

function canonical(terms)
    out=Dict{String,ComplexF64}()
    for term in SimplifyTerms(terms;cutoff=1e-16)
        key=join(term.cstr,",")
        out[key]=get(out,key,0.0+0.0im)+term.coeff
    end
    out
end

for N in (4,6)
    FuzzifiED.ObsNormRadSq=Float64(N)
    omega=zeros(Int,4,4)
    omega[1,2]=1; omega[3,4]=1
    pair=StoreComps(GetPairingObs(N,4,omega;norm_r2=Float64(N),mom_incr=false))
    up=StoreComps(SphereObs(pair.s2,pair.l2m,
                            (l2,m2)->pair.get_comp(l2,-m2)))
    old=canonical(GetComponent(StoreComps(pair'*pair),1,0))
    corrected=canonical(-GetComponent(StoreComps(up'*up),1,0))
    keys_union=union(keys(old),keys(corrected))
    largest=max(maximum(abs,values(old)),maximum(abs,values(corrected)))
    relative=maximum(abs(get(old,k,0)-get(corrected,k,0)) for k in keys_union)/largest
    println("N=$N rank1 m=0 terms=$(length(keys_union)) max_coefficient_relative_error=$relative")
    relative<1e-12 || error("Rank-one old/corrected operator identity failed")
end
