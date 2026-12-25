# Tcc unified entry:  julia --project=<env> --threads=T bin/tcc.jl run.toml [step ...] [--force=stage,...]
# Steps: basis tune spectrum targets kk ope summary (pipeline), coverage, targets_pairs, ope3, parity, parity_join,
# fullq, stageb, rawtarget.  Without steps: [plan] steps, else the pipeline stages (src/plan.jl).
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc
length(ARGS) >= 1 || error("usage: tcc.jl run.toml [step ...] [--force=stage,...]")
force = String[]; steps = String[]
for a in ARGS[2:end]
    startswith(a, "--force=") ? append!(force, split(a[9:end], ",")) : push!(steps, a)
end
m = Tcc.run_steps(ARGS[1]; steps=isempty(steps) ? nothing : steps, force=force)
println("TCC_DONE version=", Tcc.TCC_VERSION, " stages=", join(sort(collect(keys(get(m, "stages", Dict())))), ","))
