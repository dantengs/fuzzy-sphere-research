using SHA

# Read the frozen adapter without changing it. Add diagnostics immediately
# before its existing rejection; no threshold or state is changed.
deploy = ENV["N8_DIAGNOSTIC_DEPLOY"]
path = joinpath(deploy, "experiments", "legacy_n8_q11_export.jl")
source = read(path, String)
anchor = "        gram_defect = maximum(abs, gram - Matrix{eltype(gram)}(I, state_count, state_count))"
length(findall(anchor, source)) == 1 || error("diagnostic insertion anchor is not unique")
extra = raw"""
        println("GRAM_DIAGNOSTIC sector=", sector_spec.name, " max_defect=", gram_defect)
        for j in 1:state_count, i in 1:j-1
            overlap = abs(gram[i,j])
            overlap > MODEL_PARAMETERS.gram_tol || continue
            println((; diagnostic="nonorthogonal_pair", i, j, overlap,
                Ei=levels[i].energy, Ej=levels[j].energy,
                energy_gap=abs(levels[i].energy-levels[j].energy),
                ell_i=levels[i].ell, ell_j=levels[j].ell,
                c2_i=levels[i].c2, c2_j=levels[j].c2,
                h_res_i=levels[i].h_residual, h_res_j=levels[j].h_residual,
                l2_res_i=levels[i].l2_residual, l2_res_j=levels[j].l2_residual,
                c2_res_i=levels[i].c2_residual, c2_res_j=levels[j].c2_residual))
        end
        println("GRAM_DIAGNOSTIC gram_eigenvalues=", eigvals(Hermitian(gram)))
        flush(stdout)
"""
println("diagnostic_adapter_sha256=", bytes2hex(sha256(source)))
include_string(Main, replace(source, anchor => anchor * "\n" * extra; count=1), path)
exit(Base.invokelatest(Main.LegacyN8Q11Exporter.main, ARGS))
