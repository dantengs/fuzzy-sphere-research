# Offline fallback for a host where Julia cannot spawn the registry unpacker.
# Read installed dependency metadata only; never copy donor source files.
# Usage: julia --compiled-modules=no scripts/local_manifest.jl existing/Manifest.toml
using TOML
length(ARGS)==1 || error("supply an existing Manifest.toml containing installed FuzzifiED 1.3.0")
root=normpath(joinpath(@__DIR__,".."))
source=TOML.parsefile(ARGS[1])["deps"]
selected=Dict{String,Any}()
function dependency!(name)
    haskey(selected,name) && return
    entry=deepcopy(source[name][1])
    haskey(entry,"path") && error("external dependency $name must be an installed package, not donor source")
    selected[name]=[entry]
    foreach(dependency!,get(entry,"deps",String[]))
end
dependency!("FuzzifiED")
for relative in ("packages/FuzzySphereCore","models/SO5DQCP","models/O5Vector")
    p=TOML.parsefile(joinpath(root,relative,"Project.toml"))
    selected[p["name"]]=[Dict("path"=>relative,"uuid"=>p["uuid"],
        "version"=>p["version"],"deps"=>sort(collect(keys(p["deps"]))))]
end
for name in ("SparseArrays","Random")
    haskey(selected,name) || dependency!(name)
end
open(joinpath(root,"Manifest.toml"),"w") do io
    TOML.print(io,Dict("julia_version"=>string(VERSION),"manifest_format"=>"2.0","deps"=>selected);sorted=true)
end
println("Wrote local Manifest with one core and two model path dependencies; no model source copied.")
