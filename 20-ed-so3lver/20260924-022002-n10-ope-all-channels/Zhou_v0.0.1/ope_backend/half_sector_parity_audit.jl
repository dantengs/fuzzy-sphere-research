#!/usr/bin/env julia
# Independent read-only parity audit of the N10 half-integer checkpoints.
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
length(ARGS)==2 || error("usage: half_sector_parity_audit.jl checkpoint-root output.csv")
root=abspath(ARGS[1]); out=abspath(ARGS[2])
segment=checked(joinpath(root,"segment.ckpt"))
seg=segment.segment
segment.meta.nm==10 && segment.meta.segment_spin2==(1,1) || error("wrong half-sector checkpoint")
records=NamedTuple[]
for ell in 0:1
    space=BuildCompSpace([seg,seg],[20,0,2],2ell)
    saved=checked(joinpath(root,"blocks","L$(ell)","eig.ckpt"))
    saved.meta==segment.meta && saved.ell==ell && saved.dim==space.dim ||
        error("L$ell checkpoint identity mismatch")
    for row in saved.rows
        v=saved.vectors[:,row.index]
        pv=PermFirstSecondSegs(space,v)
        parity=dot(v,pv)
        residual=norm(pv-parity*v)
        push!(records,(ell=ell,index=row.index,energy=row.energy,c2=row.c2,
                       exchange_parity=parity,parity_residual=residual,
                       h_residual=row.h_residual,c2_residual=row.c2_residual))
    end
end
function target(label,ell,c2,energy,reference_parity)
    hits=filter(r->r.ell==ell && abs(r.c2-c2)<1e-4 &&
                   abs(r.energy-energy)<1e-6,records)
    length(hits)==1 || error("target $label not unique")
    row=only(hits)
    abs(row.exchange_parity-reference_parity)<1e-6 && row.parity_residual<1e-6 ||
        error("target $label parity mismatch $(row.exchange_parity), residual=$(row.parity_residual)")
    println("PARITY_GATE $label L=$ell index=$(row.index) E=$(row.energy) C2=$(row.c2) P=$(row.exchange_parity) residual=$(row.parity_residual)")
end
target("phi11",0,2,14.267767806626569,-1)
target("J11",1,3,16.565310379798575,1)
target("T11",0,5,15.684566128909573,1)
mkpath(dirname(out)); ispath(out) && error("refusing overwrite $out")
temp=out*".pending.$(getpid())"
open(temp,"w") do io
    println(io,"N,segment_spin_A,segment_spin_B,weight2_A,weight2_B,L,index,energy,C2,exchange_parity,parity_residual,H_residual,C2_residual")
    for r in records
        @printf(io,"10,0.5,0.5,1,1,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
            r.ell,r.index,r.energy,r.c2,r.exchange_parity,r.parity_residual,
            r.h_residual,r.c2_residual)
    end
end
mv(temp,out;force=false)
println("PARITY_AUDIT_SAVED rows=$(length(records)) output=$out")
