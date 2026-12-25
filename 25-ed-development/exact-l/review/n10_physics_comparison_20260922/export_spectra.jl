using Serialization, TOML
root = "/nfs/work/researcher/alpha_0.1.0_memory/alpha020_forecast_fresh_20260921/results/n10"
out = Dict{String,Any}()
for name in ("scalar", "scalar_expanded", "descendant", "descendant_expanded", "stress", "vector")
    d = deserialize(joinpath(root, name * ".jls"))
    out[name] = Dict("energies"=>d.E, "C2"=>d.C2,
        "window_cutoff"=>d.window_cutoff, "guard_states"=>d.guard_states,
        "absolute_residuals"=>d.absolute_residuals)
end
TOML.print(stdout, out; sorted=true)
