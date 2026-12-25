using FuzzifiED,FuzzifiED.SO3lver,Serialization,LinearAlgebra,TOML
BLAS.set_num_threads(1)
function verify_state_artifact(path)
    saved=deserialize(path)
    @assert saved.version=="o5_v0.0.4"
    @assert saved.coupling["U1"]==.197 && saved.coupling["h1"]==-.0985
    @assert saved.space.dim==619436 && saved.space.ltot==0
    @assert size(saved.vectors,1)==saved.space.dim
    @assert size(saved.vectors,2)==length(saved.energies)>=12
    @assert all(isfinite,saved.vectors) && all(isfinite,saved.energies)
    orth=norm(saved.vectors'*saved.vectors-I)
    @assert orth<1e-8
    return Dict("file"=>abspath(path),"bytes"=>filesize(path),"dimension"=>saved.space.dim,
                "state_count"=>length(saved.energies),"orthogonality_error"=>orth,"E0"=>saved.energies[1])
end
r=TOML.parsefile(joinpath(@__DIR__,"results","n10_spectrum.toml"))
rows=[]
for run in values(r["solver_runs"])
    GC.gc();push!(rows,verify_state_artifact(run["state_artifact"]))
end
open(joinpath(@__DIR__,"results","saved_states_validation.toml"),"w") do io
    TOML.print(io,Dict("status"=>"passed","cases"=>rows))
end
println("Saved state artifacts deserialized and checked successfully")
