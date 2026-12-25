#!/usr/bin/env julia

# Diagnostic only: test whether the two Ising pseudopotentials can be written
# exactly as a local density product plus sphere-Laplacian corrections.  An
# exact l=0 identity is required before any l=2 component is used as
# (O_epsilon)_{2,0}.

using FuzzifiED
using LinearAlgebra
using Printf

FuzzifiED.ElementType = Float64

const PUP = [1.0 0.0; 0.0 0.0]
const PDOWN = [0.0 0.0; 0.0 1.0]
const SIGMAX = [0.0 1.0; 1.0 0.0]

term_dict(terms) = Dict(Tuple(term.cstr) => real(term.coeff) for term in SimplifyTerms(terms))

function fit_terms(target, bases)
    target_dict = term_dict(target)
    base_dicts = term_dict.(bases)
    keys_all = collect(union(keys(target_dict), (keys(source) for source in base_dicts)...))
    matrix = [get(source, key, 0.0) for key in keys_all, source in base_dicts]
    vector = [get(target_dict, key, 0.0) for key in keys_all]
    coefficients = matrix \ vector
    residual = norm(matrix * coefficients - vector) / max(norm(vector), eps())
    return coefficients, residual, length(keys_all)
end

function probe(nm, rows)
    up = GetDensityObs(nm, 2, PUP)
    down = GetDensityObs(nm, 2, PDOWN)
    density_pair = (up * down + down * up) / 2
    laplacian_pair = (
        up * Laplacian(down) + down * Laplacian(up)
    ) / 2
    local_bases = [
        GetIntegral(density_pair),
        GetIntegral(laplacian_pair),
        GetIntegral(Laplacian(up) * Laplacian(down)),
    ]
    for (label, pseudopotential) in (("V0", [1.0, 0.0]), ("V1", [0.0, 1.0]))
        target = GetDenIntTerms(nm, 2, pseudopotential, PUP, PDOWN)
        coefficients, residual, count = fit_terms(target, local_bases)
        @printf(
            "N=%d %s coefficients=[%.12g, %.12g, %.12g] relative_residual=%.3e terms=%d\n",
            nm, label, coefficients..., residual, count,
        )
        push!(rows, (
            nm=nm,
            target=label,
            density_product_coefficient=coefficients[1],
            density_laplacian_coefficient=coefficients[2],
            double_laplacian_coefficient=coefficients[3],
            relative_residual=residual,
            term_count=count,
        ))
    end
    polarisation_coefficients, polarisation_residual, count = fit_terms(
        GetPolTerms(nm, 2, SIGMAX),
        [GetIntegral(GetDensityObs(nm, 2, SIGMAX))],
    )
    @printf(
        "N=%d nx coefficient=%.12g relative_residual=%.3e terms=%d\n",
        nm, polarisation_coefficients[1], polarisation_residual, count,
    )
    push!(rows, (
        nm=nm,
        target="nx",
        density_product_coefficient=polarisation_coefficients[1],
        density_laplacian_coefficient=0.0,
        double_laplacian_coefficient=0.0,
        relative_residual=polarisation_residual,
        term_count=count,
    ))
end

rows = NamedTuple[]
for nm in (4, 6, 8)
    probe(nm, rows)
end

output = joinpath(@__DIR__, "results", "oepsilon_local_decomposition.csv")
mkpath(dirname(output))
open(output, "w") do io
    columns = propertynames(first(rows))
    println(io, join(columns, ','))
    for row in rows
        println(io, join((getproperty(row, column) for column in columns), ','))
    end
end
println("wrote $output")
