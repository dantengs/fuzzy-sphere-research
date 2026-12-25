#!/usr/bin/env julia

using LinearAlgebra
using Printf

const RESULT_DIR = joinpath(@__DIR__, "results_extended")
const FIXED_U = 0.197
const FIXED_H = -0.0985

function read_simple_csv(path)
    lines = readlines(path)
    header = split(lines[1], ',')
    return [Dict(header .=> split(line, ',')) for line in lines[2:end] if !isempty(line)]
end

number(row, key) = parse(Float64, row[key])

function linear_fit(x, y)
    design = hcat(ones(length(x)), x)
    coeff = design \ y
    residual = y - design * coeff
    return (intercept=coeff[1], slope=coeff[2], rms=sqrt(sum(abs2, residual) / length(y)))
end

function main()
    nms = 4:7
    fixed = Dict{Int,Dict{SubString{String},SubString{String}}}()
    for nm in nms
        rows = read_simple_csv(joinpath(RESULT_DIR, "scan_nm$nm.csv"))
        fixed[nm] = only(filter(rows) do row
            abs(number(row, "u1") - FIXED_U) < 1e-12 &&
            abs(number(row, "h1") - FIXED_H) < 1e-12
        end)
    end
    ope_rows = read_simple_csv(joinpath(RESULT_DIR, "ope_fixed.csv"))
    ope = Dict(round(Int, number(row, "nm")) => row for row in ope_rows)

    summary_path = joinpath(RESULT_DIR, "finite_size_summary.csv")
    columns = [
        "nm", "u1", "h1", "cost_full", "delta_phi", "delta_s", "delta_t2",
        "delta_j", "delta_stress", "delta_t4", "lambda_phi_phi_s",
        "lambda_phi_phi_t2_bootstrap", "alpha_fit", "alpha_stress", "alpha_current",
    ]
    open(summary_path, "w") do io
        println(io, join(columns, ','))
        for nm in nms
            row, orow = fixed[nm], ope[nm]
            values = [
                string(nm), row["u1"], row["h1"], row["cost_full"],
                row["delta_phi"], row["delta_s"], row["delta_t2"], row["delta_j"],
                row["delta_stress"], row["delta_t4"], orow["lambda_phi_phi_s"],
                orow["lambda_phi_phi_t2_bootstrap"], row["alpha"],
                row["alpha_stress"], row["alpha_current"],
            ]
            println(io, join(values, ','))
        end
    end

    observables = [
        ("delta_phi", 0.516985),
        ("delta_s", 1.7182),
        ("delta_t2", 1.162),
        ("delta_j", 2.0),
        ("delta_stress", 3.0),
        ("delta_t4", 2.77),
        ("lambda_phi_phi_s", 0.3542),
        ("lambda_phi_phi_t2_bootstrap", NaN),
        ("cost_full", 0.0),
    ]
    x = 1.0 ./ collect(Float64, nms)
    extrap_path = joinpath(RESULT_DIR, "extrapolation_1overN.csv")
    open(extrap_path, "w") do io
        println(io, "observable,intercept,slope,rms,literature_reference")
        for (name, reference) in observables
            y = if startswith(name, "lambda")
                [number(ope[nm], name) for nm in nms]
            else
                [number(fixed[nm], name) for nm in nms]
            end
            fit = linear_fit(x, y)
            @printf(io, "%s,%.10f,%.10f,%.10f,%s\n",
                name, fit.intercept, fit.slope, fit.rms, string(reference))
        end
    end
    println("summary:       $summary_path")
    println("1/N estimates: $extrap_path")
end

main()
