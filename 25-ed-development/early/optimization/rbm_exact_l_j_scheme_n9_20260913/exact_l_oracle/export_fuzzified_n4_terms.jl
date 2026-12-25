#!/usr/bin/env julia

# Export the authoritative FuzzifiED 1.3.0 N=4 DQCP affine components in a
# dependency-free TSV format.  This is a development oracle, not a solver.

using FuzzifiED
using Printf

length(ARGS) == 1 || error("usage: julia export_fuzzified_n4_terms.jl OUTPUT.tsv")
output = abspath(ARGS[1])
nm = 4
nf = 4
omega = [i - j == nf / 2 ? 1.0 : 0.0 for i in 1:nf, j in 1:nf]
components = (
    Hden=GetDenIntTerms(nm, nf, [1.0]),
    Hpair=GetPairIntTerms(nm, nf, [1.0], omega),
)

open(output, "w") do io
    println(io, "schema_version\tmodel_id\tfuzzified_version\tnm\tcomponent\tcoeff_real\tcoeff_imag\tcstr")
    for (name, terms) in pairs(components)
        ordered = sort(collect(terms); by=term -> Tuple(term.cstr))
        for term in ordered
            @printf(
                io,
                "dqcp-fuzzified-terms/v1\tso5_dqcp_sp4_half_filled\t%s\t%d\t%s\t%.17g\t%.17g\t%s\n",
                string(Base.pkgversion(FuzzifiED)),
                nm,
                string(name),
                real(term.coeff),
                imag(term.coeff),
                join(term.cstr, ","),
            )
        end
    end
end

println("wrote $(sum(length, values(components))) terms to $output")
