# brute-force check of single (block, l) Grams at larger N (forward route only)
include(joinpath(@__DIR__, "common.jl"))
N = parse(Int, ARGS[1]); blocks = Symbol.(split(ARGS[2], ",")); lsel = parse.(Int, split(ARGS[3], ",")); g = GTAB[N]; act = Threads.nthreads()
st = integer_states(N, g; k=60)
n0 = gamma2_matrix(st, N); WB = PointSplit.weight_basis()
partsZ, _ = PointSplit.component_parts(N, WB[:z][1][1])
QG = st.V' * PointSplit.gram_images(st.lib, st.spaces, st.half, st.cs0, st.V, :z, partsZ, 0; workers=act, N).images
src = named_sources(st, n0, QG); ids = [src.idx...]; X = st.V[:, ids] .* src.ph[ids]'
cache = Dict(); t0 = time()
bfi = bf_states(N, g, 0, 0; k=40, cache); println("brute-force dim $(bfi.D), $(length(bfi.states)) L=0 s=0 states, $(round(time()-t0)) s")
match(E, c2) = (j = argmin([abs(s.E - E) + abs(s.c2 - c2) for s in bfi.states]); bfi.states[j])
bfX = reduce(hcat, [match(st.E[i], st.c2[i]).v for i in ids])
println("max energy mismatch ", maximum(abs(dot(bfX[:, k], bfi.Hm * bfX[:, k]) - st.E[ids[k]]) for k in eachindex(ids)))
for c in blocks
    parts, _ = PointSplit.component_parts(N, WB[c][1][1]); rep = [(PointSplit.direct_obs(N, WB[c][1][1]), PointSplit.component_parts(N, WB[c][1][1])[2])]
    for l in lsel
        Ga = PointSplit.gram_images(st.lib, st.spaces, st.half, st.cs0, X, c, parts, l; workers=act, N).G
        Gb = bf_gram(N, bfX, (0, 0, 0), rep, l, cache)
        # compare sign-free: diagonal and |offdiagonal|
        @printf("c=%s l=%d  diag rel diff %.2e   |offdiag| rel diff %.2e\n", c, l, maximum(abs.(diag(Ga) - diag(Gb))) / maximum(abs, diag(Gb)),
                maximum(abs.(abs.(Ga) - abs.(Gb))) / maximum(abs, Gb))
    end
end
