# Tcc unified entry:  julia --project=<env> --threads=T bin/tcc.jl run.toml [stage ...] [--force=stage,...]
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc
length(ARGS) >= 1 || error("usage: tcc.jl run.toml [stage ...] [--force=stage,...]")
force = String[]; stages = String[]
for a in ARGS[2:end]
    startswith(a, "--force=") ? append!(force, split(a[9:end], ",")) : push!(stages, a)
end
m = Tcc.run_pipeline(ARGS[1]; stages=isempty(stages) ? nothing : stages, force=force)
println("TCC_PIPELINE_DONE version=", m["tcc_version"], " stages=", join(sort(collect(keys(m["stages"]))), ","))
