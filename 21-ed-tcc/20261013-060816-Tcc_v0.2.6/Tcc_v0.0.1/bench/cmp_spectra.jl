# Compare two spectrum.tsv files block by block (lowest common window): max |dE|, max |dC2|.
# usage: julia cmp_spectra.jl A/spectrum.tsv B/spectrum.tsv
using Printf
function rd(p)
    d = Dict{Tuple{Int,Int,Int},Vector{Tuple{Float64,Float64}}}()
    for (i, l) in enumerate(eachline(p)); i == 1 && continue
        f = split(l, '\t'); k = (parse(Int, f[3]), parse(Int, f[4]), parse(Int, f[2]))
        push!(get!(d, k, Tuple{Float64,Float64}[]), (parse(Float64, f[1]), parse(Float64, f[6])))
    end
    Dict(k => sort(v) for (k, v) in d)
end
A = rd(ARGS[1]); B = rd(ARGS[2])
de = 0.0; dc = 0.0; n = 0
keys(A) == keys(B) || println("block sets differ: ", setdiff(keys(A), keys(B)), " / ", setdiff(keys(B), keys(A)))
for k in intersect(keys(A), keys(B))
    m = min(length(A[k]), length(B[k]))
    for i in 1:m
        global de = max(de, abs(A[k][i][1] - B[k][i][1])); global dc = max(dc, abs(A[k][i][2] - B[k][i][2])); global n += 1
    end
end
@printf("CMP states=%d max_dE=%.3e max_dC2=%.3e %s\n", n, de, dc, de < 1e-8 && dc < 1e-6 ? "PASS" : "FAIL")
