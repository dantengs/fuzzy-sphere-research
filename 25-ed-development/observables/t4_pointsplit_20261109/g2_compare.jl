# Gate 2: the production route (segment CompSpace, images on the complete target space, SO(3) and SO(4)
# Wigner–Eckart) against an independent brute-force four-flavour computation (no SO(3)/SU(2) reduction, every
# component u of each block, every m).  Also: SO(4) Wigner–Eckart factor d_c, half-sector kappa ratios.
# usage: jl.sh g2_compare.jl N [kappa]
include(joinpath(@__DIR__, "common.jl"))
N = parse(Int, ARGS[1]); do_kappa = length(ARGS) >= 2 && ARGS[2] == "kappa"
g = GTAB[N]; ls = 0:2N-2; act = Threads.nthreads()
fails = String[]; chk(ok, msg) = (ok || push!(fails, msg); println(ok ? "PASS " : "FAIL ", msg))
t0 = time()
st = integer_states(N, g; k=60)
@printf("N=%d g=%.6f (0,0) L0 dim %d, %d states, %.1f s\n", N, g, st.D, length(st.E), time() - t0)
n0 = gamma2_matrix(st, N)
WB = PointSplit.weight_basis()
partsZ, _ = PointSplit.component_parts(N, WB[:z][1][1])
QGim = PointSplit.gram_images(st.lib, st.spaces, st.half, st.cs0, st.V, :z, partsZ, 0; workers=act, N).images
QG = st.V' * QGim
src = named_sources(st, n0, QG)
ids = [src.idx...]; labels = string.(collect(keys(src.idx)))
X = st.V[:, ids] .* src.ph[ids]'
println("sources: ", join(["$(labels[k]) E=$(round(st.E[ids[k]]; digits=8)) C2=$(round(st.c2[ids[k]]; digits=6))" for k in eachindex(ids)], " | "))
Gcs, dims = block_grams(st, N, X, ls; log=false)

# ---------------- brute force ----------------
cache = Dict()
bfi = bf_states(N, g, 0, 0; k=80, cache)
println("brute force (0,0,0) sector dim $(bfi.D), L=0 & sA=sB=0 states: $(length(bfi.states))")
function match_state(E, c2, states)
    j = argmin([abs(s.E - E) + abs(s.c2 - c2) for s in states]); s = states[j]
    (abs(s.E - E) < 1e-8 && abs(s.c2 - c2) < 1e-6) || error("no brute-force match for E=$E C2=$c2 (closest $(s.E), $(s.c2))")
    s
end
bfX = reduce(hcat, [match_state(st.E[i], st.c2[i], bfi.states).v for i in ids])
dE = maximum(abs(dot(bfX[:, k], bfi.Hm * bfX[:, k]) - st.E[ids[k]]) for k in eachindex(ids))
chk(dE < 1e-8, @sprintf("brute-force energies of the named states = segment energies (max %.1e)", dE))
# brute-force anchors with the same conventions
bs0 = bf_basis!(cache, N, (0, 0, 0))
n0bf = spmat(bs0, bs0, SimplifyTerms(expand4(N, Tcc.gamma2_terms(N, 0)[1])))
dZ, phZ = PointSplit.direct_obs(N, WB[:z][1][1]), PointSplit.component_parts(N, WB[:z][1][1])[2]
QGbf = spmat(bs0, bs0, SimplifyTerms(GetComponent(dZ, 0, 0) / phZ))
iv, iS, ivv, iT, iT4 = 1, 2, 3, 4, 5
s = ones(length(ids))
s[ivv] = sign(dot(bfX[:, ivv], n0bf * bfX[:, iv]))
s[iS] = sign(s[ivv] * dot(bfX[:, ivv], n0bf * bfX[:, iS]))
s[iT] = sign(s[ivv] * dot(bfX[:, iT], n0bf * bfX[:, ivv]))
ZT = s[iT] * dot(bfX[:, iT], QGbf * bfX[:, iv])
s[iT4] = sign(dot(bfX[:, iT4], QGbf * bfX[:, iT]) * s[iT] / ZT)
bfX = bfX .* s'
# anchored matrix elements agree (signed): Γ² and Q_G
nA = X' * (st.V * n0 * st.V') * X; nB = bfX' * n0bf * bfX
qA = X' * (st.V * QG * st.V') * X; qB = bfX' * QGbf * bfX
chk(norm(nA - nB) < 1e-10 * norm(nA) && norm(qA - qB) < 1e-10 * norm(qA),
    @sprintf("signed Γ² and Q_G matrices on the named states, segment vs brute force: %.1e, %.1e", norm(nA - nB) / norm(nA), norm(qA - qB) / norm(qA)))

worst_rep = 0.0; worst_we = 0.0
for c in PointSplit.BLOCKS
    rep = [(PointSplit.direct_obs(N, WB[c][1][1]), PointSplit.component_parts(N, WB[c][1][1])[2])]
    allc = [(PointSplit.direct_obs(N, M), PointSplit.component_parts(N, M)[2]) for (M, _) in WB[c]]
    for l in ls
        Gb = bf_gram(N, bfX, (0, 0, 0), rep, l, cache)
        Ga = Gcs[c][l]
        sc = max(maximum(abs, Ga), 1e-300)
        e1 = maximum(abs, Ga - Gb) / sc
        global worst_rep = max(worst_rep, e1)
        Gall = bf_gram(N, bfX, (0, 0, 0), allc, l, cache)
        e2 = maximum(abs, Gall / PointSplit.DIMC[c] - Gb) / max(maximum(abs, Gb), 1e-300)
        global worst_we = max(worst_we, e2)
        @printf("  c=%s l=%2d dimT=%7d  |G|max=%.3e  segment-vs-bruteforce %.1e   Σ_u/d_c-vs-rep %.1e\n", c, l, dims[(c, l)], sc, e1, e2)
    end
end
chk(worst_rep < 1e-10, @sprintf("block Grams: segment CompSpace route = brute force Σ_m (signed, all source pairs): %.1e", worst_rep))
chk(worst_we < 1e-10, @sprintf("SO(4) Wigner–Eckart: Σ_{u∈c} G_u = d_c G_rep (brute force, all 14 components): %.1e", worst_we))

if do_kappa
    # half sector (1/2,1/2), weight (1,1): T and T4 components; O_R,l summed over all 14 components explicitly
    bfh = bf_states(N, g, 1, 1; k=80, cache)
    pickh(c2) = (j = findfirst(s -> abs(s.c2 - c2) < 1e-6, sort(bfh.states; by=s -> s.E)); j === nothing ? nothing : sort(bfh.states; by=s -> s.E)[j])
    Th = pickh(5); T4h = pickh(14)
    chk(Th !== nothing && T4h !== nothing && abs(Th.E - st.E[ids[iT]]) < 1e-8 && abs(T4h.E - st.E[ids[iT4]]) < 1e-8,
        "half-sector T and T4 found with the integer-sector energies")
    allcomp = Dict(c => [(PointSplit.direct_obs(N, M), PointSplit.component_parts(N, M)[2]) for (M, _) in WB[c]] for c in PointSplit.BLOCKS)
    Xh = hcat(Th.v, T4h.v); Xi = bfX[:, [iT, iT4]]
    expect = Dict((55, 1) => -2 / 5, (55, 2) => 1 / 2, (14, 1) => 1 / 2, (14, 2) => 23 / 28)
    worstk = 0.0
    for l in ls
        Gh = Dict(c => bf_gram(N, Xh, (0, 1, 1), allcomp[c], l, cache) for c in PointSplit.BLOCKS)
        Gi = Dict(c => bf_gram(N, Xi, (0, 0, 0), allcomp[c], l, cache) for c in PointSplit.BLOCKS)
        for R in (55, 14)
            oh = sum(PointSplit.COEF[R][c] * Gh[c] for c in PointSplit.BLOCKS)
            oi = sum(PointSplit.COEF[R][c] * Gi[c] for c in PointSplit.BLOCKS)
            for (k, nm) in ((1, "T"), (2, "T4"))
                abs(oi[k, k]) < 1e-12 * maximum(abs, oi) && continue
                kap = oh[k, k] / oi[k, k]
                global worstk = max(worstk, abs(kap - expect[(R, k)]))
                @printf("  kappa R=%d l=%2d %-2s : %.12f (expect %.12f)\n", R, l, nm, kap, expect[(R, k)])
            end
        end
    end
    chk(worstk < 1e-9, @sprintf("half-sector kappa = SO(5) CG ratio for O_T4 (T: -2/5, T4: 1/2) and O_T2 (T: 1/2, T4: 23/28): %.1e", worstk))
end
serialize(joinpath(@__DIR__, "logs", "g2_N$(N).jls"), (; Gcs, dims, labels, E=st.E[ids], c2=st.c2[ids]))
println(isempty(fails) ? "GATE2 N=$N ALL_PASS" : "GATE2 N=$N FAILURES: " * join(fails, "; "))
@printf("total %.1f s\n", time() - t0)
