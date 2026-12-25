#!/usr/bin/env julia

using LinearAlgebra

const RESULT_ROOT = joinpath(
    @__DIR__, "results", "so5_remaining_ope_task_d",
)

function read_single_csv_row(path)
    lines = readlines(path)
    length(lines) == 2 || error("Expected one data row in $path")
    header = split(lines[1], ',')
    values = split(lines[2], ',')
    length(header) == length(values) || error("Malformed CSV row in $path")
    return Dict(header .=> values)
end

number(row, name) = parse(Float64, row[name])

function write_csv(path, columns, rows)
    open(path, "w") do io
        println(io, join(columns, ','))
        for row in rows
            println(io, join((row[column] for column in columns), ','))
        end
    end
end

function linear_inverse_size_fit(rows, field, sizes)
    selected = [only(filter(row -> parse(Int, row["nm"]) == nm, rows)) for nm in sizes]
    x = 1.0 ./ Float64.(sizes)
    y = [number(row, field) for row in selected]
    design = hcat(ones(length(x)), x)
    coefficients = design \ y
    residual = y - design * coefficients
    return (
        intercept=coefficients[1],
        slope=coefficients[2],
        rms=sqrt(sum(abs2, residual) / length(residual)),
    )
end

function main()
    rows = [read_single_csv_row(joinpath(RESULT_ROOT, "nm$nm", "remaining_ope.csv")) for nm in 5:8]
    summary_columns = [
        "nm", "v0", "delta_s", "delta_t", "f_vvs", "f_vvt",
        "ttt_trace_over_vvt", "ttt_isometric_over_vvt",
        "t_current_orthogonalized_over_vvt", "s_current_orthogonalized_over_vvt",
        "max_current_residual", "max_probe_spread", "max_hermiticity_error",
        "ttt_wigner_eckart_error", "tensor_phase_tie_error", "status",
    ]
    summary_rows = [Dict(
        "nm" => row["nm"],
        "v0" => row["v0"],
        "delta_s" => row["delta_s"],
        "delta_t" => row["delta_t"],
        "f_vvs" => row["f_vvs"],
        "f_vvt" => row["f_vvt"],
        "ttt_trace_over_vvt" => row["ttt_trace_weight_over_vvt"],
        "ttt_isometric_over_vvt" => row["ttt_isometric_weight_over_vvt"],
        "t_current_orthogonalized_over_vvt" => row["t_diagonal_ratio_over_vvt_selected"],
        "s_current_orthogonalized_over_vvt" => row["s_diagonal_ratio_over_vvt_selected"],
        "max_current_residual" => row["max_current_orthogonality_residual"],
        "max_probe_spread" => string(max(
            number(row, "current_orthogonalized_probe_spread_s"),
            number(row, "current_orthogonalized_probe_spread_t"),
        )),
        "max_hermiticity_error" => row["max_hermiticity_error"],
        "ttt_wigner_eckart_error" => row["ttt_wigner_eckart_relative_error"],
        "tensor_phase_tie_error" => row["tensor_phase_tie_error"],
        "status" => row["status"],
    ) for row in rows]
    write_csv(joinpath(RESULT_ROOT, "finite_size_summary.csv"), summary_columns, summary_rows)

    observables = [
        ("lambda_ttt_trace_over_lambda_vvt", "ttt_trace_weight_over_vvt", ""),
        ("lambda_ttt_isometric_over_lambda_vvt", "ttt_isometric_weight_over_vvt", ""),
    ]
    windows = [5:8, 6:8, 7:8]
    fit_columns = [
        "observable", "bootstrap_lambda19", "window", "ansatz", "intercept",
        "slope", "rms", "accepted", "reason",
    ]
    fit_rows = Dict{String,String}[]
    for (observable, field, target) in observables, window in windows
        fit = linear_inverse_size_fit(rows, field, window)
        push!(fit_rows, Dict(
            "observable" => observable,
            "bootstrap_lambda19" => target,
            "window" => "N$(first(window))-N$(last(window))",
            "ansatz" => "a+b/N",
            "intercept" => string(fit.intercept),
            "slope" => string(fit.slope),
            "rms" => string(fit.rms),
            "accepted" => "false",
            "reason" => "four_sizes_only_no_controlled_correction_exponent_or_mixing_closure",
        ))
    end
    write_csv(joinpath(RESULT_ROOT, "fit_diagnostics.csv"), fit_columns, fit_rows)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
