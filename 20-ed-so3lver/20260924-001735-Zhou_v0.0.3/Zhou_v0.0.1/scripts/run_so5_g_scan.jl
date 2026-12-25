#!/usr/bin/env julia
include(joinpath(@__DIR__, "so5_g_scan.jl"))
length(ARGS) == 2 || error("usage: run_so5_g_scan.jl CONFIG.toml OUTPUT.toml")
result = ZhouGScan.run_config(ARGS[1], ARGS[2])
println("best evaluated g = ", result["best_evaluated_g"])
