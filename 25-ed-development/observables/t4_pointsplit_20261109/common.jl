# Shared driver code: (0,0) L0 eigenstates in the Tcc segment basis, block Grams of the point-split components,
# and the full four-flavour brute-force reference.
include(raw"X:\research\fuzzy sphere\DQCP\fuzzysphere_template_src\src\Tcc.jl")
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, SparseArrays, Printf, Serialization
import KrylovKit
include(joinpath(@__DIR__, "pointsplit.jl")); using .PointSplit
FuzzifiED.SilentStd = true

const GTAB = Dict(4 => 0.95, 5 => 0.8642902899515241, 6 => 0.8614354464649371, 7 => 0.8715829719358338,
                  8 => 0.8903705662882018)   # N4: regress value (no tuned g); N5-8: docs/en/DATA.md
# bootstrap-convention factors lambda_boot / r  (../t4_ope_fs_20261109/cg_table.csv)
const BOOT = Dict((1, 1, 2) => 0.967168, (2, 2, 2) => 0.895424, (2, 2, 4) => 0.943368, (4, 4, 2) => 0.862852,
                  (4, 4, 4) => 0.810768)

_c2i(c) = abs(c - round(c)) < 1e-4 ? round(Int, c) : -1

"""(0,0) L0 eigenstates of H(g) in the segment basis (dense for small blocks)."""
function integer_states(N, g; k=40, act=Threads.nthreads())
    spaces = build_segment_spaces(N); half = build_half_segment(N)
    tpl = hamiltonian_template(N)
    lib = SegLibrary(builder=:tiled, tile_width=64, workers=act, opmat_threads=min(8, act))
    ss = [spaces[1], spaces[1]]
    cs0 = BuildCompSpace(ss, [2N, 0, 0], 0; disp_std=false)
    sH, fH = segops_shared!(lib, ss, tpl.template); sC, fC = segops_shared!(lib, ss, tpl.c2)
    H = absorb!(set_g!(BuildCompOperator(cs0, tpl.template, sH; num_th=act), tpl, g), fH)
    C = absorb!(BuildCompOperator(cs0, tpl.c2, sC; num_th=act), fC)
    D = cs0.dim
    E, Vs, info = Tcc.lowest(v -> *(H, v; num_th=act), D, min(k, D), 424242; tol=1e-12)
    V = reduce(hcat, Vs); par = zeros(Int, length(E))
    resolve_c2!(E, V, par, C; tol=1e-6, workers=act)
    o = sortperm(E); E = E[o]; V = V[:, o]
    c2, rc = post_c(C, V; workers=act)
    (; spaces, half, lib, cs0, H, C, E, V, c2, D, tpl)
end

"""Rank-0 Γ² density (n_A - n_B) matrix on the window (for the v / S / T anchors)."""
function gamma2_matrix(st, N; act=Threads.nthreads())
    terms = Tcc.gamma2_terms(N, 0)
    ss = [st.spaces[1], st.spaces[1]]
    sg, fac = segops_shared!(st.lib, ss, terms[1])
    op = absorb!(BuildCompOperator(st.cs0, st.cs0, terms[1], sg, 0; disp_std=false, num_th=act), fac)
    st.V' * Tcc.act_block!(zeros(st.cs0.dim, size(st.V, 2)), op, st.V; workers=act)
end

pick(st, c) = sort([i for i in eachindex(st.E) if _c2i(st.c2[i]) == c]; by=i -> st.E[i])

"""Named sources with anchored phases. Γ²: <v|n|0> > 0, <v|n|S> > 0 (λ_svv>0), <T|n|v> > 0 (λ_vvt>0);
T4: <T4|Q_G|T>/<T|Q_G|0> > 0 (λ_ttt4 > 0) with Q_G = Φ^z_0 (zonal rank 0, = Tcc Q_G up to a positive factor)."""
function named_sources(st, n0, QG)
    i0 = pick(st, 0); i2 = pick(st, 2); i5 = pick(st, 5); i14 = pick(st, 14)
    (length(i0) >= 2 && !isempty(i2) && !isempty(i5) && !isempty(i14)) || error("window lacks vac/S/v/T/T4")
    vac, S, v, T, T4 = i0[1], i0[2], i2[1], i5[1], i14[1]
    ph = ones(length(st.E))
    ph[v] = sign(n0[v, vac])
    ph[S] = sign(ph[v] * n0[v, S])
    ph[T] = sign(ph[v] * n0[T, v])
    ZT = ph[T] * QG[T, vac]
    ph[T4] = sign(QG[T4, T] * ph[T] / ZT)
    idx = (vac=vac, S=S, v=v, T=T, T4=T4)
    extra = [i for i in eachindex(st.E) if !(i in values(idx)) && _c2i(st.c2[i]) in (0, 2, 5, 14)][1:min(end, 6)]
    (; idx, ph, extra)
end

# ------------------------------------------------------------------ CompSpace block Grams
"""G[c][l] = Gram of χ = Φ^{u_c}_l X over the complete target space; X = columns of the source matrix."""
function block_grams(st, N, X, ls; act=Threads.nthreads(), log=true)
    WB = PointSplit.weight_basis()
    G = Dict{Symbol,Dict{Int,Matrix{Float64}}}(); dims = Dict{Tuple{Symbol,Int},Int}()
    for c in PointSplit.BLOCKS
        parts, _ = PointSplit.component_parts(N, WB[c][1][1])
        G[c] = Dict{Int,Matrix{Float64}}()
        for l in ls
            r = PointSplit.gram_images(st.lib, st.spaces, st.half, st.cs0, X, c, parts, l; workers=act, N)
            G[c][l] = r.G; dims[(c, l)] = r.dim
            log && @printf("  block %s l=%2d target dim %9d  %.1f s\n", c, l, r.dim, r.seconds)
        end
    end
    G, dims
end

# ------------------------------------------------------------------ brute force (four flavours, no SO(3)/SU(2) reduction)
QND4f(N) = [GetNeQNDiag(4N), GetLz2QNDiag(N, 4), GetFlavQNDiag(N, 4, [1, 0, -1, 0]), GetFlavQNDiag(N, 4, [0, 1, 0, -1], 2)]
function bf_basis!(cache, N, sec)
    get!(cache, sec) do
        Basis(Confs(4N, [2N, sec...], QND4f(N)))
    end
end
function spmat(bsd, bsf, terms)
    om = OpMat(Operator(bsd, bsf, terms))
    om.sym_q == 0 || error("symmetric storage not expected")
    # OpMat CSC arrays may hold repeated (row, col) entries: rebuild with sparse(I, J, V), which sums them
    J = reduce(vcat, [fill(j, om.colptr[j+1] - om.colptr[j]) for j in 1:om.dimd]; init=Int[])
    sparse(om.rowid[1:length(J)], J, om.elval[1:length(J)], om.dimf, om.dimd)
end
expand4(N, cpd) = Tcc._expanded_coupling_terms(N, cpd)

"""Quantum-number change (2Lz, 2SzA, 2SzB) of a Terms object (checked on every term)."""
function qn_shift(N, terms)
    sh = nothing
    for t in terms
        abs(t.coeff) < 1e-14 && continue
        s = [0, 0, 0]
        for k in 1:2:length(t.cstr)
            d = t.cstr[k] == 1 ? 1 : -1; o = t.cstr[k+1]
            f = (o - 1) % 4 + 1; m2 = 2 * ((o - 1) ÷ 4) - (N - 1)
            s[1] += d * m2; s[2] += d * (f == 1 ? 1 : f == 3 ? -1 : 0); s[3] += d * (f == 2 ? 1 : f == 4 ? -1 : 0)
        end
        sh === nothing ? (sh = s) : (sh == s || error("inhomogeneous QN shift"))
    end
    sh
end

"""Lowest states of H with L=0 and given (sA, sB) (2Sz sector wA, wB = lowest weight, S² = s(s+1)) in the brute-force space."""
function bf_states(N, g, wA, wB; k=40, mu=20.0, cache=Dict())
    nn, dd, c2 = build_terms(N)
    Ht = SimplifyTerms(expand4(N, nn) - g * expand4(N, dd))
    Ct = SimplifyTerms(expand4(N, c2))
    maps = PointSplit.MAPS(N)
    SA = SimplifyTerms(RelabelOrbs(GetC2Terms(N, 2, :SU), maps[1])); SB = SimplifyTerms(RelabelOrbs(GetC2Terms(N, 2, :SU), maps[2]))
    L2 = GetL2Terms(N, 4)
    bs = bf_basis!(cache, N, (0, wA, wB))
    Hm = spmat(bs, bs, Ht); Cm = spmat(bs, bs, Ct); SAm = spmat(bs, bs, SA); SBm = spmat(bs, bs, SB); L2m = spmat(bs, bs, L2)
    sA = wA / 2; sB = wB / 2
    Hp = Hm + mu * (L2m + (SAm - sA * (sA + 1) * I) + (SBm - sB * (sB + 1) * I))
    D = size(Hm, 1)
    if D <= 3000
        F = eigen(Symmetric(Matrix((Hp + Hp') / 2))); E = F.values[1:min(k, D)]; V = F.vectors[:, 1:min(k, D)]
    else
        Hs = (Hp + Hp') / 2
        vals, vecs, info = KrylovKit.eigsolve(x -> Hs * x, normalize(randn(D)), k, :SR; tol=1e-12, krylovdim=max(3k, 60), maxiter=500, ishermitian=true)
        vals = real.(vals)
        o = sortperm(vals)[1:k]; E = Float64.(vals[o]); V = reduce(hcat, [Vector{Float64}(real.(vecs[i])) for i in o])
    end
    out = Any[]
    for j in axes(V, 2)
        v = V[:, j]
        l2 = dot(v, L2m * v); sa = dot(v, SAm * v) - sA * (sA + 1); sb = dot(v, SBm * v) - sB * (sB + 1)
        (abs(l2) < 1e-8 && abs(sa) < 1e-8 && abs(sb) < 1e-8) || continue
        push!(out, (E=dot(v, Hm * v), c2=dot(v, Cm * v), v=v))
    end
    (; states=out, bs, D, Hm, cache)
end

"""Σ_m <Φ^u_lm Y|Φ^u_lm X> for every u in `comps`, brute force; X columns in basis bs (sector (0,wA,wB))."""
function bf_gram(N, X, w0, dobs_list, l, cache)
    bsd = bf_basis!(cache, N, w0); G = zeros(size(X, 2), size(X, 2))
    for (dobs, ph) in dobs_list, m in -l:l
        t = SimplifyTerms(GetComponent(dobs, l, m) / ph)
        isempty(PointSplit.tdict(t)) && continue
        maximum(abs(imag(x.coeff)) for x in t) < 1e-12 || error("complex brute-force component")
        sh = qn_shift(N, t)
        bsf = bf_basis!(cache, N, (w0[1] + sh[1], w0[2] + sh[2], w0[3] + sh[3]))
        A = spmat(bsd, bsf, t)
        Y = A * X
        G .+= Y' * Y
    end
    G
end
