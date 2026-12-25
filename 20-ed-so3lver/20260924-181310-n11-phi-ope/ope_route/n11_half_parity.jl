#!/usr/bin/env julia
using FuzzifiED
using FuzzifiED.SO3lver
using Serialization
using SHA
using LinearAlgebra
using Printf

FuzzifiED.ElementType=Float64
FuzzifiED.SilentStd=true
sha(path)=bytes2hex(open(sha256,path))
function checked(path)
    data=joinpath(path,"payload.jls")
    sha(data)==strip(read(joinpath(path,"sha256.txt"),String)) || error("SHA mismatch $path")
    open(deserialize,data)
end
length(ARGS)==3 || error("usage: n11_half_parity.jl checkpoint-root L output.csv")
root=abspath(ARGS[1]); ell=parse(Int,ARGS[2]); out=abspath(ARGS[3])
ell in (0,1) || error("L must be 0 or 1")
segment=checked(joinpath(root,"segment.ckpt"))
seg=segment.segment
segment.meta.nm==11 && segment.meta.g==0.9753477137817606 &&
    segment.meta.segment_spin2==(1,1) || error("wrong half-sector checkpoint")
space=BuildCompSpace([seg,seg],[22,0,2],2ell)
saved=checked(joinpath(root,"blocks","L$(ell)","eig.ckpt"))
saved.meta==segment.meta && saved.ell==ell && saved.dim==space.dim ||
    error("L$ell checkpoint identity mismatch")
records=NamedTuple[]
for row in saved.rows
    v=saved.vectors[:,row.index]
    pv=PermFirstSecondSegs(space,v)
    parity=dot(v,pv)
    residual=norm(pv-parity*v)
    # The raw SO3lver segment swap differs by -1 from the four-flavor Fock
    # exchange X in the odd-N weight-(1,1) sector.  This was established by
    # an N=5 same-g four-flavor/two-segment state and matrix-element gate;
    # N=5,7,11 raw segment swaps independently show the same character.
    push!(records,(ell=ell,index=row.index,energy=row.energy,c2=row.c2,
                   raw_segment_exchange=parity,fock_exchange=-parity,
                   parity_residual=residual,
                   h_residual=row.h_residual,c2_residual=row.c2_residual))
end
for (label,c2,energy,raw_expected,fock_expected) in (ell==0 ?
        (("phi11",2,14.843172891728013,1,-1),("T11",5,16.23878498341567,-1,1)) :
        (("J11",3,17.094447525264314,-1,1),))
    hits=filter(r->abs(r.c2-c2)<1e-4 && abs(r.energy-energy)<1e-6,records)
    length(hits)==1 || error("target $label not unique")
    r=only(hits)
    abs(r.raw_segment_exchange-raw_expected)<1e-6 &&
    abs(r.fock_exchange-fock_expected)<1e-6 && r.parity_residual<1e-6 ||
        error("target $label parity mismatch raw=$(r.raw_segment_exchange) Fock=$(r.fock_exchange) residual=$(r.parity_residual)")
    println("PARITY_GATE $label L=$ell index=$(r.index) E=$(r.energy) C2=$(r.c2) Praw=$(r.raw_segment_exchange) Pfock=$(r.fock_exchange) residual=$(r.parity_residual)")
end
mkpath(dirname(out)); ispath(out) && error("refusing overwrite $out")
temp=out*".pending.$(getpid())"
open(temp,"w") do io
    println(io,"N,L,index,energy,C2,raw_segment_exchange,four_flavor_Fock_exchange,parity_residual,H_residual,C2_residual")
    for r in records
        @printf(io,"11,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
            r.ell,r.index,r.energy,r.c2,r.raw_segment_exchange,r.fock_exchange,r.parity_residual,
            r.h_residual,r.c2_residual)
    end
end
mv(temp,out;force=false)
println("PARITY_AUDIT_SAVED rows=$(length(records)) output=$out")
