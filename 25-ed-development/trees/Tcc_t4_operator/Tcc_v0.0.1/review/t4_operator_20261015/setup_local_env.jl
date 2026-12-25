# Run with JULIA_DEPOT_PATH set to the desired local cache.
# julia setup_local_env.jl /absolute/path/to/FuzzifiED.jl
using Pkg
length(ARGS)==1 || error("Supply the pinned FuzzifiED 2.0.1 source directory")
source=abspath(ARGS[1])
isfile(joinpath(source,"Project.toml")) || error("Missing FuzzifiED Project.toml")
using TOML
TOML.parsefile(joinpath(source,"Project.toml"))["version"]=="2.0.1" || error("Require FuzzifiED 2.0.1")
Pkg.activate(joinpath(@__DIR__,"local_env"))
Pkg.develop(path=source)
Pkg.instantiate()
