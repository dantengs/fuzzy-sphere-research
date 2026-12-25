#!/usr/bin/env julia
# Standalone operator comparison only. No TCC solver or ITensors is loaded.
# Run in an environment providing FuzzifiED 2.0.1 / SO3lver.
using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, SHA, Serialization, TOML, Dates

const PROJECT_ROOT = normpath(joinpath(@__DIR__, ".."))
const TCC_SOURCE = get(ENV, "DQCP_TCC_SOURCE",
    normpath(joinpath(PROJECT_ROOT, "..", "..", ".agent-worktrees", "Tcc_v021", "Tcc_v0.0.1", "src")))
include(joinpath(PROJECT_ROOT, "src", "operator_bridge.jl"))

module FrozenTccModel
using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, SHA, Serialization
include(joinpath(Main.TCC_SOURCE, "so5_c2_density_phase.jl"))
include(joinpath(Main.TCC_SOURCE, "model.jl"))
end

toml_safe(x::NamedTuple) = Dict(String(k) => toml_safe(v) for (k,v) in pairs(x))
toml_safe(x::AbstractDict) = Dict(String(k) => toml_safe(v) for (k,v) in x)
toml_safe(x::AbstractVector) = toml_safe.(x)
toml_safe(x) = x
file_sha(path) = bytes2hex(sha256(read(path)))

function main()
    ns = isempty(ARGS) ? [3, 4] : parse.(Int, ARGS)
    out = joinpath(PROJECT_ROOT, "results", "tcc_bridge")
    mkpath(out)
    FuzzifiED.SilentStd = true
    # All operations below are Julia term algebra; no native ED matrices.
    report = Dict{String,Any}(
        "created_utc" => string(Dates.now(Dates.UTC)),
        "julia_version" => string(VERSION),
        "fuzzified_version" => string(pkgversion(FuzzifiED)),
        "fuzzified_source" => pathof(FuzzifiED),
        "tcc_source" => TCC_SOURCE,
        "bridge_sha256" => file_sha(joinpath(PROJECT_ROOT, "src", "operator_bridge.jl")),
        "tcc_model_sha256" => file_sha(joinpath(TCC_SOURCE, "model.jl")),
        "tcc_phase_sha256" => file_sha(joinpath(TCC_SOURCE, "so5_c2_density_phase.jl")),
        "convention" => "H=Hden-g*Hpair; V0=1; A=(1,3), B=(2,4); full Q13,Q24 U1",
        "cases" => Dict{String,Any}(),
    )
    passed = true
    for n in ns
        println("TCC_BRIDGE_START N=$n"); flush(stdout)
        t = time()
        model = build_model_terms(n, 1.0)
        checks = operator_term_checks(model)
        gate = tcc_terms_gate(n; build_couplings=FrozenTccModel.build_terms)
        row = Dict{String,Any}("coefficient_gate" => toml_safe(gate),
                              "operator_checks" => checks, "seconds" => time()-t)
        report["cases"]["N$n"] = row
        passed &= gate.passed
        println("TCC_BRIDGE N=$n passed=$(gate.passed) density=$(gate.density.error) pairing=$(gate.pairing.error) casimir=$(gate.casimir.error)")
        flush(stdout)
        report["passed"] = passed
        open(joinpath(out, "summary.toml"), "w") do io
            TOML.print(io, report; sorted=true)
        end
    end
    passed || error("TCC direct-term coefficient gate failed; see $(joinpath(out, "summary.toml"))")
    println("TCC_BRIDGE_PASS ", joinpath(out, "summary.toml"))
end

main()
