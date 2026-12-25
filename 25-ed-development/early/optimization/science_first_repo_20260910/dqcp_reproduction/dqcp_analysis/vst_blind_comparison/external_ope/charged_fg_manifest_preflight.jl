#!/usr/bin/env julia

# Validate every frozen charged-endpoint input that can be checked before ED.
# Including the worker loads the exact production dependency graph, but its
# `main` guard remains false because this preflight is PROGRAM_FILE.
length(ARGS) == 1 || error("usage: charged_fg_manifest_preflight.jl MANIFEST")
include(joinpath(@__DIR__, "charged_fg_minimal_worker.jl"))

manifest = abspath(only(ARGS))
m = TOML.parsefile(manifest)
solver, coefficients, generator = frozen_inputs(m)
nm = Int(m["nm"])
endpoint = String(m["endpoint_pair"])
threads = Int(solver["threads"])
calibration = String(generator["calibration_semantics"])

println("MANIFEST_PREFLIGHT_PASS nm=$nm endpoint=$endpoint threads=$threads coefficients=$(length(coefficients)) generator=$calibration")
