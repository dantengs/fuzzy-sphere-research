#!/usr/bin/env julia
# Four-flavor Terms and independent occupation-state action gate for local
# B_rho=rho' rho and B_Delta=Delta' Delta at angular ranks 0 and 2.
using FuzzifiED
using FuzzifiED.SO3lver
using Random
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

function mapped_component(amd,l2,m2,segment,N)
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
    total
end

function one_term_action(term,state::UInt64)
    bits=state
    sign=1
    cstr=term.cstr
    for i in (length(cstr)-1):-2:1
        p,orb=cstr[i],cstr[i+1]
        p==-1 && continue
        1<=orb<=63 || error("invalid orbital index $orb")
        mask=UInt64(1)<<(orb-1)
        occupied=(bits & mask)!=0
        p==1 && occupied && return nothing
        p==0 && !occupied && return nothing
        maskbelow=mask-UInt64(1)
        isodd(count_ones(bits & maskbelow)) && (sign=-sign)
        bits=p==1 ? bits|mask : bits&~mask
    end
    bits,sign*term.coeff
end

function action(terms,state)
    out=Dict{UInt64,ComplexF64}()
    for term in terms
        hit=one_term_action(term,state)
        hit===nothing && continue
        bits,value=hit
        out[bits]=get(out,bits,0.0+0.0im)+value
    end
    out
end

function sample_state(rng,N)
    chosen=randperm(rng,4N)[1:2N]
    foldl((bits,orb)->bits|(UInt64(1)<<(orb-1)),chosen;init=UInt64(0))
end

function gate(N,rank,M,kind,full,candidate,io)
    old=canonical(full)
    expanded_terms=expand_coupling(candidate,N,M)
    new=canonical(expanded_terms)
    keysall=union(keys(old),keys(new))
    scale=max(maximum(abs,values(old);init=0.0),maximum(abs,values(new);init=0.0),eps())
    terms_err=maximum((abs(get(old,key,0)-get(new,key,0)) for key in keysall);init=0.0)/scale
    terms_err<1e-10 || error("Terms mismatch N=$N rank=$rank M=$M $kind: $terms_err")
    rng=MersenneTwister(20260924+100N+10rank+M+(kind=="pair" ? 1000 : 0))
    action_err=0.0
    for _ in 1:12
        state=sample_state(rng,N)
        lhs=action(full,state)
        rhs=action(expanded_terms,state)
        totalkeys=union(keys(lhs),keys(rhs))
        normlhs=sqrt(sum(abs2,values(lhs);init=0.0))
        delta=sqrt(sum((abs2(get(lhs,k,0)-get(rhs,k,0)) for k in totalkeys);init=0.0))
        action_err=max(action_err,delta/max(normlhs,1e-15))
    end
    action_err<1e-10 || error("occupation action mismatch N=$N rank=$rank M=$M $kind: $action_err")
    println(io,join((N,rank,M,kind,length(keysall),terms_err,action_err,"PASS"),','))
    println("GATE_PASS N=$N rank=$rank M=$M $kind terms=$terms_err action=$action_err")
end

function main(args)
    length(args)==1 || error("usage: gate_rank02_terms.jl output.csv")
    out=abspath(args[1]); mkpath(dirname(out)); ispath(out) && error("refusing to overwrite $out")
    temp=out*".pending.$(getpid())"
    open(temp,"w") do io
        println(io,"N,rank,M,candidate,term_strings,relative_terms_error,relative_action_error,status")
        for N in (4,6)
            FuzzifiED.ObsNormRadSq=Float64(N)
            omega=zeros(Int,4,4);omega[1,2]=1;omega[3,4]=1
            density=StoreComps(GetDensityObs(N,4;norm_r2=Float64(N)))
            pairing=StoreComps(GetPairingObs(N,4,omega;
                                                   norm_r2=Float64(N),mom_incr=false))
            fullrho=StoreComps(density'*density)
            fullpair=StoreComps(pairing'*pairing)
            for rank in (0,2)
                candidates=generator_candidates(N;rank)
                for M in -rank:rank
                    phase=isodd(M) ? -1 : 1
                    gate(N,rank,M,"density",GetComponent(fullrho,rank,M),
                         candidates.density_squared,io)
                    gate(N,rank,M,"pair",phase*GetComponent(fullpair,rank,-M),
                         candidates.symplectic_pair_squared,io)
                end
            end
        end
    end
    mv(temp,out;force=false)
    println("RANK02_TERMS_ACTION_VALIDATED $out")
end

main(ARGS)
