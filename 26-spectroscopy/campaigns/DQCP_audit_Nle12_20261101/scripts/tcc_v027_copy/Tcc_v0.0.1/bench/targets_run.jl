# v0.2.7: compute the KK target windows of selected (sA,sB) pairs of a run, outside the pipeline, so that
# several nodes can fill one run's targets/ directory in parallel (targets of different pairs are
# independent; every window is an atomic checkpoint that the pipeline later validates and reuses).
#   julia --project=<env> --threads=T targets_run.jl RUN_TOML "a-b,c-d" [source_delta_max]
# Does not touch manifest.toml.  Give the same source_delta_max as the pipeline run, or the pipeline will
# extend the windows again.
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc, TOML
c = Tcc.pipeline_config(TOML.parsefile(ARGS[1]))
cfg = copy(c); cfg["g"] = Tcc.resolved_g(c)
isempty(cfg["segment_checkpoint"]) && (cfg["segment_checkpoint"] = joinpath(c["out"], "segment_spaces.ckpt"))
cfg["pairs"] = [Tuple(parse.(Int, split(p, "-"))) for p in split(ARGS[2], ",")]
length(ARGS) >= 3 && (cfg["source_delta_max"] = parse(Float64, ARGS[3]))
println("TARGETS_RUN pairs=$(cfg["pairs"]) source_delta_max=$(get(cfg, "source_delta_max", "none")) threads=$(Threads.nthreads())"); flush(stdout)
t0 = time(); st = Tcc.extend_targets(cfg)
for k in sort(collect(keys(st))); println("TARGET_STATUS $k $(st[k])"); end
println("TARGETS_RUN_DONE seconds=$(round(time() - t0; digits=1))")
