using DQCPDMRG
length(ARGS)==1||error("Usage: julia --project=. scripts/run.jl config.toml")
run_pilot(abspath(ARGS[1]))
