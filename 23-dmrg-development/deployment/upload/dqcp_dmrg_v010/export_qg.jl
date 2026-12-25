# Export Tcc's tensor insertion Q_G (direct four-flavour Terms) for dqcp_dmrg OPE.
#   $JULIA --project=$TCC_PROJECT export_qg.jl OUTDIR N1 N2 ...
include("/work/example/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl")
using .Tcc, FuzzifiED, Printf
out = ARGS[1]; mkpath(out)
for N in parse.(Int, ARGS[2:end])
    t = Tcc.with_obs_r2(() -> Tcc._qg_direct_terms(N, Float64(N)), 1.0)
    gate = Tcc.qg_terms_gate(N)
    open(joinpath(out, "qg_N$(N).txt"), "w") do io
        println(io, "# Tcc Q_G direct four-flavour terms, radius2=N, ObsNormRadSq=1; gate vs Fierz expansion: ", gate)
        for x in FuzzifiED.SimplifyTerms(t)
            @printf(io, "%.17g %.17g", real(x.coeff), imag(x.coeff))
            for c in x.cstr; print(io, " ", c); end
            println(io)
        end
    end
    println("N=$N terms=$(length(t)) gate=$(gate)")
end
