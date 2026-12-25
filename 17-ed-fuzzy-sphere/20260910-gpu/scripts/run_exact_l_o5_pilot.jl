#!/usr/bin/env julia

include(joinpath(@__DIR__, "ExactLProjectionPilot.jl"))
using .ExactLProjectionPilot
using Dates
using Printf

function parse_int_arg(name, value)
    parsed = tryparse(Int, value)
    parsed === nothing && error("$name must be an integer")
    return parsed
end

function parse_cli(args)
    values = Dict(
        "N" => "4",
        "sector" => "00p",
        "ell" => "0",
        "nev" => "8",
        "mode" => "auto",
        "output" => "",
    )
    aliases = Dict(
        "--N" => "N",
        "--sector" => "sector",
        "--ell" => "ell",
        "--nev" => "nev",
        "--mode" => "mode",
        "--output" => "output",
    )
    iseven(length(args)) || error("arguments must be --name value pairs")
    for i in 1:2:length(args)
        key = get(aliases, args[i], nothing)
        key === nothing && error("unknown argument $(args[i])")
        values[key] = args[i + 1]
    end
    N = parse_int_arg("--N", values["N"])
    ell = parse_int_arg("--ell", values["ell"])
    nev = parse_int_arg("--nev", values["nev"])
    mode = values["mode"]
    mode in ("auto", "solve", "census") || error("--mode must be auto, solve, or census")
    output = isempty(values["output"]) ? joinpath(@__DIR__, "..", "results", "exact-l-pilot",
        Dates.format(Dates.now(Dates.UTC), dateformat"yyyymmddTHHMMSSsssZ")) : values["output"]
    return (N=N, sector=values["sector"], ell=ell, nev=nev, mode=mode, output=output)
end

function main(args=ARGS)
    request = parse_cli(args)
    census = exact_l_dimension_census(; N=request.N, sector=request.sector, ell=request.ell)
    if request.mode == "census" ||
        (request.mode == "auto" && !census["dense_projection_oracle_feasible"])
        paths = write_census_output(census, request.output)
        @printf("m-scheme dim=%d, exact-L dim=%d, vector reduction=%.3fx\n",
            census["full_mscheme_dimension"], census["target_exact_l_dimension"],
            census["vector_dimension_reduction_factor"])
        @printf("dense projector skipped: one full FP64 matrix would require %.3f GiB\n",
            census["full_dense_matrix_gib"])
        println("Dimension census written to $(paths.summary)")
        return
    end
    println("Building real O(5) N=$(request.N) sector $(request.sector), then projecting to exact L=$(request.ell)...")
    result = compute_o5_exact_l_pilot(; N=request.N, sector=request.sector,
        ell=request.ell, nev=request.nev)
    paths = write_pilot_outputs(result, request.output)
    report = result.report
    @printf("m-scheme dim=%d, exact-L dim=%d, vector reduction=%.3fx\n",
        report["full_mscheme_dimension"], report["target_exact_l_dimension"],
        report["vector_dimension_reduction_factor"])
    @printf("full-spectrum check=%.3e, max H residual=%.3e, max L2 residual=%.3e\n",
        report["full_spectrum_relative_error"], report["max_target_h_residual"],
        report["max_target_l2_residual"])
    println("Spectrum written to $(paths.spectrum)")
    println("Summary written to $(paths.summary)")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
