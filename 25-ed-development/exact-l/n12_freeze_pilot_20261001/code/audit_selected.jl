# Post-run acceptance for only the explicitly selected four-block pilot.
using FuzzifiED,Serialization,SHA,LinearAlgebra,TOML
sha_file(p)=open(io->bytes2hex(sha256(io)),p)
root=ARGS[1]
expected=[(0,0,0,10806640),(0,0,1,32155445),(0,0,2,53036905),(0,1,1,55612834)]
rows=Dict{String,Any}[]
for (a,b,l,dim) in expected
    key="s$(a)_s$(b)_L$(l)";dir=joinpath(root,"blocks",key)
    payloads=Any[]
    for stage in ("result_h.ckpt","eig.ckpt")
        folder=joinpath(dir,stage);file=joinpath(folder,"payload.jls")
        sha_file(file)==strip(read(joinpath(folder,"sha256.txt"),String)) || error("SHA mismatch $key $stage")
        push!(payloads,open(deserialize,file))
    end
    result,eig=payloads
    result.dim==eig.dim==dim || error("Wrong dimension $key")
    r=result.rows;k=length(r);k>=10 || error("Too few returned states $key")
    eig.meta.run==result.meta.run || error("Mismatched provenance")
    eig.meta.run.nm==12 && eig.meta.run.g==0.9753477137817606 || error("Wrong model")
    all(x.si==a && x.sj==b && x.l==l for x in r) || error("Wrong block labels")
    normerr=maximum(abs(x.norm-1) for x in r)
    hres=maximum(x.rh for x in r);cres=maximum(x.rc for x in r)
    all(isfinite,(normerr,hres,cres)) || error("Nonfinite result")
    normerr<1e-8 && hres<1e-6 && cres<1e-6 || error("Residual failure $key")
    orth=norm(eig.vectors'*eig.vectors-I)
    orth<1e-6 || error("Orthogonality failure $key")
    push!(rows,Dict("block"=>key,"dimension"=>dim,"states"=>k,"H_residual_max"=>hres,
        "C2_residual_max"=>cres,"norm_error_max"=>normerr,"orthogonality_frobenius"=>orth,
        "lowest_energy"=>minimum(eig.energy)))
    empty!(payloads);eig=nothing;result=nothing;GC.gc(true)
end
open(joinpath(root,"selected_pilot_audit.toml"),"w") do io
    TOML.print(io,Dict("status"=>"PASS_selected_four_blocks","N"=>12,
        "g_status"=>"provisional_same_as_N11_not_tuned_N12","blocks"=>rows);sorted=true)
end
println("PILOT_SELECTED_AUDIT_PASS")
