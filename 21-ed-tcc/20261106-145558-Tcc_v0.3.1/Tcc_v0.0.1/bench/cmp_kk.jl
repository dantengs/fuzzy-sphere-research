# Compare Tcc kk/projected_states.csv with the n11 production exports
# (<prod>/kk/exports/s{a}_s{b}/projected_states.csv): per (pair, L, C2, threshold) the sorted
# projected energies and current-scaled Deltas.
# usage: julia cmp_kk.jl tcc_run_dir production_results_dir
using Printf
function rows(path, cols)
    L = readlines(path); h = [strip(x, '"') for x in split(L[1], ',')]
    idx = [findfirst(==(c), h) for c in cols]
    [[strip(split(l, ',')[i], '"') for i in idx] for l in L[2:end]]
end
key(r) = (r[1], r[2], r[3], parse(Float64, r[4]))
function group(rs)
    d = Dict{Any,Vector{Tuple{Float64,Float64}}}()
    for r in rs; push!(get!(d, key(r), Tuple{Float64,Float64}[]), (parse(Float64, r[5]), parse(Float64, r[6]))); end
    Dict(k => sort(v) for (k, v) in d)
end
T = group(rows(joinpath(ARGS[1], "kk", "projected_states.csv"), ["pair", "L", "C2", "threshold", "energy", "delta"]))
P = Dict()
for d in readdir(joinpath(ARGS[2], "kk", "exports"))
    f = joinpath(ARGS[2], "kk", "exports", d, "projected_states.csv"); isfile(f) || continue
    merge!(P, group(rows(f, ["pair", "L", "C2", "threshold", "energy", "delta"])))
end
nk = 0; nmis = 0; de = 0.0; dd = 0.0; ncount = 0
for k in union(keys(T), keys(P))
    a = get(T, k, []); b = get(P, k, [])
    length(a) == length(b) || (global ncount += 1; ncount <= 10 && println("count differs ", k, " tcc=", length(a), " prod=", length(b)))
    for (x, y) in zip(a, b); global de = max(de, abs(x[1] - y[1])); global dd = max(dd, abs(x[2] - y[2])); end
    global nk += 1
end
@printf("CMP_KK groups=%d count_mismatch=%d max_dE=%.3e max_dDelta=%.3e %s\n", nk, ncount, de, dd,
        ncount == 0 && de < 1e-6 && dd < 1e-6 ? "PASS" : "CHECK")
