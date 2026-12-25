#!/usr/bin/env julia

include(joinpath(@__DIR__, "ExactLPenaltyPilot.jl"))
using .ExactLPenaltyPilot
using Dates
using Printf

function parse_int(name, value)
    result = tryparse(Int, value)
    result === nothing && error("$name must be an integer")
    return result
end

function parse_float(name, value)
    result = tryparse(Float64, value)
    result === nothing && error("$name must be a number")
    return result
end

function parse_bool(name, value)
    text = lowercase(value)
    text == "true" && return true
    text == "false" && return false
    error("$name must be true or false")
end

function parse_cli(args)
    values = Dict(
        "N" => "7", "sector" => "00p", "ell" => "0", "nev" => "8",
        "backend" => "cpu", "penalty" => "1.0", "solve_states" => "16",
        "ncv" => "80", "census" => "false", "output" => "",
    )
    aliases = Dict(
        "--N" => "N", "--sector" => "sector", "--ell" => "ell",
        "--nev" => "nev", "--backend" => "backend", "--penalty" => "penalty",
        "--solve-states" => "solve_states", "--ncv" => "ncv",
        "--census" => "census", "--output" => "output",
    )
    iseven(length(args)) || error("arguments must be --name value pairs")
    for i in 1:2:length(args)
        key = get(aliases, args[i], nothing)
        key === nothing && error("unknown argument $(args[i])")
        values[key] = args[i + 1]
    end
    backend = Symbol(lowercase(values["backend"]))
    backend in (:cpu, :cuda) || error("--backend must be cpu or cuda")
    output = isempty(values["output"]) ? joinpath(@__DIR__, "..", "results",
        "exact-l-penalty", Dates.format(Dates.now(Dates.UTC), dateformat"yyyymmddTHHMMSSsssZ")) :
        values["output"]
    return (
        N=parse_int("--N", values["N"]), sector=values["sector"],
        ell=parse_int("--ell", values["ell"]), nev=parse_int("--nev", values["nev"]),
        backend=backend, penalty=parse_float("--penalty", values["penalty"]),
        solve_states=parse_int("--solve-states", values["solve_states"]),
        ncv=parse_int("--ncv", values["ncv"]),
        census=parse_bool("--census", values["census"]), output=output,
    )
end

function main(args=ARGS)
    request = parse_cli(args)
    println("Solving N=$(request.N), $(request.sector), L=$(request.ell) via sparse H+mu*L2 ($(request.backend))...")
    result = compute_o5_exact_l_penalty(;
        N=request.N, sector=request.sector, ell=request.ell, nev=request.nev,
        backend=request.backend, penalty=request.penalty,
        solve_states=request.solve_states, ncv=request.ncv,
        run_census=request.census)
    paths = write_penalty_outputs(result, request.output)
    report = result.report
    target_dim = report["target_exact_l_dimension"] === nothing ?
        "not measured in physical-fast mode" : string(report["target_exact_l_dimension"])
    @printf("dim=%d, target-L dim=%s, captured=%d, solve=%.3f s, physical total=%.3f s\n",
        report["full_mscheme_dimension"], target_dim,
        report["captured_target_states"], report["solve_seconds"],
        report["total_compute_seconds"])
    @printf("max H residual=%.3e, max L2 residual=%.3e, Gram defect=%.3e\n",
        report["max_published_h_residual"], report["max_published_l2_residual"],
        report["returned_gram_defect"])
    report["cutoff_cluster_continues"] &&
        @printf(stderr, "WARNING: Nev=%d cuts a target-L energy cluster; oversolve tail is retained in summary.\n", request.nev)
    println("Spectrum written to $(paths.spectrum)")
    println("Summary written to $(paths.summary)")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
