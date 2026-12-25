#!/usr/bin/env julia
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
include(joinpath(@__DIR__,"ZhouGenerator.jl"))
using .ZhouGenerator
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

function mapped_component(amd, l2, m2, segment, N)
    amd===:Identity && return one(Terms)
    local_terms=GetComponent(amd,l2/2,m2/2)
    mapping=Dict(f+2k => f+4k+2(segment-1) for k in 0:N-1 for f in 1:2)
    RelabelOrbs(local_terms,mapping)
end

function expand_coupling(cpd,N,M)
    total=Term[]
    for d in cpd
        l1,l2,L=d.ch[1,1],d.ch[1,2],d.ch[2,2]
        for m1 in -l1:2:l1
            m2=2M-m1
            abs(m2)<=l2 || continue
            cg=FuzzifiED.SO3lver.clebschgordan(l1/2,m1/2,l2/2,m2/2,L/2,M)
            abs(cg)>1e-15 || continue
            a=mapped_component(d.amd[1],l1,m1,1,N)
            b=mapped_component(d.amd[2],l2,m2,2,N)
            append!(total,d.coeff*cg*(a*b))
        end
    end
    canonical(total)
end

for N in (4,6)
    FuzzifiED.ObsNormRadSq=Float64(N)
    omega=zeros(Int,4,4)
    omega[1,2]=1; omega[3,4]=1
    fullpair=StoreComps(GetPairingObs(N,4,omega;norm_r2=Float64(N),mom_incr=false))
    fulldensity=StoreComps(GetDensityObs(N,4;norm_r2=Float64(N)))
    candidates=generator_candidates(N)
    for M in -1:1
        phase=isodd(M) ? -1 : 1
        for (name,expected,cpd) in
            (("density",GetComponent(StoreComps(fulldensity'*fulldensity),1,M),
              candidates.density_squared),
             ("pair",phase*GetComponent(StoreComps(fullpair'*fullpair),1,-M),
              candidates.symplectic_pair_squared))
            left=canonical(expected)
            right=expand_coupling(cpd,N,M)
            allkeys=union(keys(left),keys(right))
            scale=max(maximum(abs,values(left)),maximum(abs,values(right)))
            relative=maximum(abs(get(left,k,0)-get(right,k,0)) for k in allkeys)/scale
            println("N=$N M=$M $name terms=$(length(allkeys)) relative_error=$relative")
            relative<1e-10 || error("Four-flavor/CoupleDecomps rank-one identity failed")
        end
    end
end
