#!/usr/bin/env julia
using FuzzifiED
using FuzzifiED.SO3lver
using LinearAlgebra
using Serialization
using SHA
using Printf
FuzzifiED.ElementType = Float64
FuzzifiED.SilentStd = true
sha(path) = bytes2hex(open(sha256, path))
function load_checked(path)
    data = joinpath(path, "payload.jls")
    sha(data) == strip(read(joinpath(path, "sha256.txt"), String)) || error("SHA mismatch $path")
    open(deserialize, data)
end
length(ARGS) == 4 || error("usage: parity_probe.jl N checkpoint-root sA_sB output.csv")
nm = parse(Int, ARGS[1]); root = abspath(ARGS[2]); pair=ARGS[3]; out=abspath(ARGS[4])
m=match(r"^s([0-2])_s([0-2])$",pair); m === nothing && error("invalid pair")
sa=parse(Int,m[1]); sb=parse(Int,m[2]); sa==sb || error("exchange parity requires equal segment-spin sectors")
runmeta = load_checked(joinpath(root,"run.ckpt")).meta
runmeta.nm==nm || error("N mismatch")
segments=load_checked(joinpath(root,"segment_spaces.ckpt"))
sgsp=segments.spaces
mkpath(dirname(out))
open(out,"w") do io
    println(io,"N,pair,L,index,energy,C2,H_residual,C2_residual,exchange_expectation,exchange_residual")
    for ell in 0:2
        key="$(pair)_L$(ell)"
        path=joinpath(root,"blocks",key,"eig.ckpt")
        isdir(path) || continue
        space=BuildCompSpace([sgsp[sa+1],sgsp[sb+1]],[2nm,0,0],2ell)
        eig=load_checked(path)
        eig.meta==(run=runmeta,stage="eig",si=sa,sj=sb,l=ell,dim=space.dim) || error("meta mismatch $key")
        result=load_checked(joinpath(root,"blocks",key,"result_h.ckpt"))
        length(result.rows)==length(eig.energy) || error("row count mismatch $key")
        for i in eachindex(eig.energy)
            v=eig.vectors[:,i]
            pv=PermFirstSecondSegs(space,v)
            p=dot(v,pv)
            residual=norm(pv-p*v)
            row=result.rows[i]
            @printf(io,"%d,%s,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
                nm,pair,ell,i,eig.energy[i],row.c2,row.rh,row.rc,p,residual)
        end
    end
end
println("PARITY_SAVED $out")
