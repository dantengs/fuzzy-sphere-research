# Read-only saved-target certification; receipts must be outside run.out.
# julia --project=ENV --threads=T bench/certify_targets.jl CONFIG.toml RECEIPT_DIR [sA,sB,L ...]
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc, TOML
length(ARGS) >= 2 || error("usage: certify_targets.jl CONFIG.toml RECEIPT_DIR [sA,sB,L ...]")
t = TOML.parsefile(ARGS[1]); Tcc.expand_plan!(t); cfg = Tcc.pipeline_config(t)
blocks = length(ARGS) == 2 ? nothing : [parse.(Int, split(x, ',')) for x in ARGS[3:end]]
r = Tcc.audit_target_windows(cfg; receipt_out=ARGS[2], blocks)
all(x["status"] in ("pass", "no_source") for x in values(r)) || exit(2)
