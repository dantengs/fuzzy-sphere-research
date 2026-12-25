# pointsplit.jl (2026-11-09): point-split (4,0) and (2,0) insertions on the fuzzy sphere, Tcc segment framework.
#
#   Q_u(Ω) = Σ_ab M^u_ab ρ_a(Ω) ρ_b(Ω),  ρ_a = ψ† Γ_a ψ (Γ basis of src/ope3.jl), M^u a unit symmetric traceless
#   (complex) 5x5 matrix in one SO(4) block c of 14:  z = (0,0) zonal, h = (1/2,1/2), e = (1,1).
#   Φ^u_lm = component (l, m) of Q_u (FuzzifiED GetComponent convention).
#   O_R,l = Σ_m Σ_αβ B_R[α,β] (Φ^α_lm)† Φ^β_lm   (R = 55: O_T4 ; R = 14: O_T2 ; R = 1: singlet check)
#         = Σ_c a^R_c Σ_{u∈c} Σ_m (Φ^u_lm)† Φ^u_lm       (B_R block-scalar, so_coeffs.py)
#   For SO(4)-singlet, L = 0 states X, Y (Wigner–Eckart in SO(3) and SO(4)):
#     <Y|O_R,l|X> = Σ_c a^R_c d_c G^c_l(Y,X),   G^c_l(Y,X) = Σ_m <Φ^{u_c}_lm Y|Φ^{u_c}_lm X>   (one representative u_c)
#   G is computed exactly by acting with Φ^{u_c}_l on X into the COMPLETE intermediate space
#   ((0,0), (1/2,1/2) or (1,1) sector, total angular momentum l) — no truncated sum over intermediate states.
#   Point-split kernels are sums over l; Σ_l O_55,l = ∫ B_55 Q(Ω)Q(Ω) = 0 (LLL: no (4,0) at one point).
module PointSplit

using LinearAlgebra, FuzzifiED, FuzzifiED.SO3lver
import FuzzifiED.SO3lver: clebschgordan
using ..Tcc
const Γ = Tcc._Γ5

# a^R_c from so4_coeffs.py (contraction, Casimir projector and Schur routes agree to 1e-15)
const COEF = Dict(55 => Dict(:z => 1.0, :h => -2 / 5, :e => 1 / 15),
                  14 => Dict(:z => 1.0, :h => 1 / 2, :e => -1 / 3),
                  1  => Dict(:z => 1.0, :h => 1.0, :e => 1.0))
const DIMC = Dict(:z => 1, :h => 4, :e => 9)
const BLOCKS = (:z, :h, :e)

# ------------------------------------------------------------------ SO(4) weight basis of 14
"""Orthonormal weight basis of each SO(4) block: Dict(block => [(M, (2mA, 2mB)), ...]); first entry = representative
(z: zonal; h: weight (1/2,1/2); e: weight (0,0))."""
function weight_basis()
    e = zeros(5); e[2] = 1; perp = [1, 3, 4, 5]
    SzA = Diagonal(ComplexF64[0.5, 0, -0.5, 0]); SzB = Diagonal(ComplexF64[0, 0.5, 0, -0.5])
    adj(s) = ComplexF64[tr(Γ[b] * (s * Γ[a] - Γ[a] * s)) / 4 for b in 1:5, a in 1:5]
    RA = adj(SzA); RB = adj(SzB)
    norm(RA * e) + norm(RB * e) < 1e-14 || error("zonal axis not SO(4) invariant")
    fixphase(M) = (k = argmax(abs.(M)); M * conj(M[k]) / abs(M[k]))
    out = Dict{Symbol,Any}()
    out[:z] = [((5 * e * e' - I) / sqrt(20) .+ 0im, (0, 0))]
    # h: M = (e w^T + w e^T)/sqrt2, w weight vector in the 4-plane
    K = RA + 3 * RB; F = eigen(K[perp, perp])
    hs = Any[]
    for k in 1:4
        w = zeros(ComplexF64, 5); w[perp] = F.vectors[:, k]; w /= norm(w)
        mA = real(dot(w, RA * w)); mB = real(dot(w, RB * w))
        norm(RA * w - mA * w) + norm(RB * w - mB * w) < 1e-12 || error("h weight vector")
        push!(hs, (fixphase((e * transpose(w) + w * transpose(e)) / sqrt(2)), (round(Int, 2mA), round(Int, 2mB))))
    end
    sort!(hs; by=x -> x[2] == (1, 1) ? 0 : 1)
    out[:h] = hs
    # e: traceless symmetric on the 4-plane, weight eigenvectors of ad(RA) + 3 ad(RB)
    basis = Matrix{ComplexF64}[]
    for i in 1:4, j in i:4
        i == j && continue
        M = zeros(ComplexF64, 5, 5); M[perp[i], perp[j]] = M[perp[j], perp[i]] = 1 / sqrt(2); push!(basis, M)
    end
    for v in eachcol(Matrix(qr([1 1 1; -1 1 1; 0 -2 1; 0 0 -3]).Q))
        M = zeros(ComplexF64, 5, 5); for k in 1:4; M[perp[k], perp[k]] = v[k]; end; push!(basis, M)
    end
    ad(R, M) = R * M + M * transpose(R)
    nb = length(basis)
    Kmat = ComplexF64[sum(conj(basis[a]) .* ad(RA + 3RB, basis[b])) for a in 1:nb, b in 1:nb]
    FE = eigen(Kmat)
    es = Any[]
    for k in 1:nb
        M = sum(FE.vectors[j, k] * basis[j] for j in 1:nb); M /= norm(M)
        mA = real(sum(conj(M) .* ad(RA, M))); mB = real(sum(conj(M) .* ad(RB, M)))
        norm(ad(RA, M) - mA * M) + norm(ad(RB, M) - mB * M) < 1e-12 || error("e weight vector")
        push!(es, (fixphase(M), (round(Int, 2mA), round(Int, 2mB))))
    end
    sort!(es; by=x -> x[2] == (0, 0) ? 0 : 1)
    out[:e] = es
    allM = [m for c in BLOCKS for (m, _) in out[c]]
    G = [sum(conj(a) .* b) for a in allM, b in allM]
    norm(G - I) < 1e-12 || error("weight basis not orthonormal")
    all(m -> norm(m - transpose(m)) < 1e-14 && abs(tr(m)) < 1e-14, allM) || error("not symmetric traceless")
    out
end

# ------------------------------------------------------------------ field words and the two-segment split
segof(f) = f in (1, 3) ? 1 : 2            # segment A = flavours 1,3 ; B = 2,4 (maps of ope3._expanded_coupling_terms)
sflav(f) = f in (1, 2) ? 1 : 2            # flavour inside the segment (1 = spin up, 2KSz = +1)

"""Words ψ†_{f1}ψ_{f2}ψ†_{f3}ψ_{f4} of Q_M = Σ M_ab ρ_a ρ_b with their coefficients (operator product as written)."""
function q_words(M)
    W = Dict{NTuple{4,Tuple{Bool,Int}},ComplexF64}()
    for a in 1:5, b in 1:5
        abs(M[a, b]) < 1e-15 && continue
        for f1 in 1:4, f2 in 1:4
            g1 = Γ[a][f1, f2]; iszero(g1) && continue
            for f3 in 1:4, f4 in 1:4
                g2 = Γ[b][f3, f4]; iszero(g2) && continue
                k = ((true, f1), (false, f2), (true, f3), (false, f4))
                W[k] = get(W, k, 0.0im) + M[a, b] * g1 * g2
            end
        end
    end
    filter!(kv -> abs(kv.second) > 1e-14, W)
end

"""Stable partition of a word into (A fields)(B fields): sign, A word, B word (segment flavours)."""
function split_word(w)
    inv = 0
    for i in eachindex(w), j in i+1:length(w)
        segof(w[i][2]) == 2 && segof(w[j][2]) == 1 && (inv += 1)
    end
    A = Tuple((d, sflav(f)) for (d, f) in w if segof(f) == 1)
    B = Tuple((d, sflav(f)) for (d, f) in w if segof(f) == 2)
    (iseven(inv) ? 1 : -1, A, B)
end
segshift(fs) = [count(x -> x[1], fs) - count(x -> !x[1], fs), 0, sum((x[1] ? 1 : -1) * (x[2] == 1 ? 1 : -1) for x in fs; init=0)]

"""Product SphereObs of a field word (2-flavour segment or nf-flavour), memoised; empty word -> nothing."""
function wordobs!(cache, nm, nf, word)
    isempty(word) && return nothing
    haskey(cache, word) && return cache[word]
    el(d, f) = (o = StoreComps(GetElectronObs(nm, nf, f)); d ? StoreComps(o') : o)
    obs = length(word) == 1 ? el(word[1]...) : StoreComps(wordobs!(cache, nm, nf, word[1:end-1]) * el(word[end]...))
    cache[word] = obs
end

"""Real-coefficient check: all c share one phase; returns (phase, real coefficients)."""
function common_phase(cs)
    k = argmax(abs.(cs)); ph = cs[k] / abs(cs[k])
    r = cs ./ ph
    maximum(abs.(imag.(r))) < 1e-12 * maximum(abs.(r)) || error("coefficients do not share one phase")
    ph, real.(r)
end

"""
    component_parts(nm, M) -> (groups, phase)

Groups of the two-segment form of Q_M: each group (obsA, obsB, secA, secB, coeff) with obsA/obsB real-coefficient
SphereObs (nothing = identity) and a REAL channel factor; `phase` = global phase removed (Q_M = phase * Σ groups).
"""
function component_parts(nm, M; cache=Dict())
    W = q_words(M)
    G = Dict{Any,Vector{Any}}()
    for (w, c) in W
        s, A, B = split_word(w)
        push!(get!(G, B, Any[]), (A, s * c))
    end
    groups = Any[]; phases = ComplexF64[]
    for (B, lst) in G
        ph, rc = common_phase([x[2] for x in lst])
        As = [x[1] for x in lst]
        all(a -> segshift(a) == segshift(As[1]), As) || error("inhomogeneous A shift in a group")
        isempty(As[1]) && length(As) != 1 && error("duplicate pure-B word")
        obsA = isempty(As[1]) ? nothing : StoreComps(sum(r * wordobs!(cache, nm, 2, a) for (a, r) in zip(As, rc)))
        push!(groups, (A=obsA, B=wordobs!(cache, nm, 2, B), secA=segshift(As[1]), secB=segshift(B),
                       scalar=isempty(As[1]) ? rc[1] : 1.0, phase=ph))
        push!(phases, ph)
    end
    ph0 = phases[argmax(abs.(phases))]
    out = Any[]
    for g in groups
        r = g.phase / ph0
        abs(imag(r)) < 1e-12 || error("component is not real up to one global phase (group phase $(g.phase), global $ph0)")
        push!(out, merge(g, (coeff=real(r) * g.scalar, liveA=live_ranks(g.A), liveB=live_ranks(g.B))))
    end
    out, ph0
end

"""Ranks 2l of a stored SphereObs whose part is non-zero (every m checked; a partial zero is an error).
(v2: stored with the group; v1 cached by objectid, which GC can reuse — wrong channels after many builds.)"""
function live_ranks(obs)
    obs === nothing && return Set([0])
    out = Set{Int}()
    for j in abs(obs.s2):2:obs.l2m
        nz = [any(t -> abs(t.coeff) > 1e-13, SimplifyTerms(obs.get_comp(j, m))) for m in -j:2:j]
        all(nz) == any(nz) || error("rank $(j/2) part vanishes for some m only")
        any(nz) && push!(out, j)
    end
    out
end

"""Contact channels of A(Ω)B(Ω) at total rank l (FuzzifiED ContactCouple for np = 2, without re-copying the modes)."""
function contact_channels(obsA, obsB, liveA, liveB, ltot, sec, coeff)
    out = CoupleDecomp[]; sA2 = obsA.s2; sB2 = obsB.s2; amdA = AngModes(obsA); amdB = AngModes(obsB)
    for j1 in abs(sA2):2:obsA.l2m, j2 in abs(sB2):2:obsB.l2m
        (abs(j1 - j2) <= ltot <= j1 + j2) || continue
        (j1 in liveA && j2 in liveB) || continue
        abs(sA2 + sB2) <= ltot || continue
        cg = clebschgordan(j1 / 2, -sA2 / 2, j2 / 2, -sB2 / 2, ltot / 2, -(sA2 + sB2) / 2)
        # ContactCouple normalisation divided by sqrt(4π) = SphereObs product A*B (as ope3: ContactCouple(...)/sqrt(4π))
        c = cg * sqrt((j1 + 1) * (j2 + 1) / (ltot + 1)) * FuzzifiED.ObsNormRadSq / sqrt(4π)
        iszero(c) && continue
        push!(out, CoupleDecomp(Union{AngModes,Symbol}[amdA, amdB], [j1 j2; j1 ltot], ComplexF64(coeff * c), sec))
    end
    out
end

"""Two-segment CoupleDecomps of Φ^M_l (rank l) from `component_parts`."""
function component_cpd(parts, l)
    cpd = CoupleDecomp[]
    for g in parts
        sec = hcat(g.secA, g.secB)
        if g.A === nothing
            2l in g.liveB || continue
            push!(cpd, CoupleDecomp(Union{AngModes,Symbol}[:Identity, AngModes(g.B)], [0 2l; 0 2l], ComplexF64(g.coeff), sec))
        elseif g.B === nothing
            2l in g.liveA || continue
            push!(cpd, CoupleDecomp(Union{AngModes,Symbol}[AngModes(g.A), :Identity], [2l 0; 2l 2l], ComplexF64(g.coeff), sec))
        else
            append!(cpd, contact_channels(g.A, g.B, g.liveA, g.liveB, 2l, sec, g.coeff))
        end
    end
    cpd
end

# ------------------------------------------------------------------ Terms gate (direct four-flavour vs two-segment)
MAPS(nm) = (Dict(2o + f => 4o + (f == 1 ? 1 : 3) for o in 0:nm-1 for f in 1:2),
                  Dict(2o + f => 4o + (f == 1 ? 2 : 4) for o in 0:nm-1 for f in 1:2))

"""Direct four-flavour SphereObs Q_M = Σ M_ab ρ_a ρ_b (ρ_a = GetDensityObs(nm, 4, Γ_a))."""
function direct_obs(nm, M; rho=[StoreComps(GetDensityObs(nm, 4, Γ[a])) for a in 1:5])
    obs = nothing
    for a in 1:5, b in 1:5
        abs(M[a, b]) < 1e-15 && continue
        t = M[a, b] * (rho[a] * rho[b])
        obs = obs === nothing ? t : obs + t
    end
    StoreComps(obs)
end

"""Terms of the (l, m) component of a CoupleDecomps on two segments, relabelled to four flavours."""
function expanded_terms(nm, cpd, l, m)
    maps = MAPS(nm); out = Term[]
    for c in cpd
        j1, j2, L = c.ch[1, 1], c.ch[1, 2], c.ch[2, 2]
        L == 2l || error("rank mismatch")
        for m1 in -j1:2:j1
            m2 = 2m - m1; abs(m2) <= j2 || continue
            cg = clebschgordan(j1 / 2, m1 / 2, j2 / 2, m2 / 2, L / 2, m); iszero(cg) && continue
            t1 = c.amd[1] === :Identity ? one(Terms) : RelabelOrbs(GetComponent(c.amd[1], j1 / 2, m1 / 2), maps[1])
            t2 = c.amd[2] === :Identity ? one(Terms) : RelabelOrbs(GetComponent(c.amd[2], j2 / 2, m2 / 2), maps[2])
            append!(out, c.coeff * cg * (t1 * t2))
        end
    end
    SimplifyTerms(out)
end

tdict(ts) = Dict(Tuple(t.cstr) => ComplexF64(t.coeff) for t in SimplifyTerms(ts) if abs(t.coeff) > 1e-14)
function terms_error(a, b)
    da = tdict(a); db = tdict(b)
    sc = maximum(abs, values(da); init=1e-300)
    (error=maximum((abs(get(da, k, 0im) - get(db, k, 0im)) for k in union(keys(da), keys(db))); init=0.0) / sc,
     n_direct=length(da), n_expanded=length(db))
end

# ------------------------------------------------------------------ CompSpace route (production)
"""Intermediate sector of block c reached from the (0,0) sector: (segment spaces, total QN)."""
function target_sector(c, N, spaces, half)
    c === :z && return ([spaces[1], spaces[1]], [2N, 0, 0])
    c === :h && return ([half, half], [2N, 0, 2])
    c === :e && return ([spaces[2], spaces[2]], [2N, 0, 0])
end

"""
    gram_images(lib, spaces, half, cs0, X, c, parts, l; workers) -> (G, dim, seconds)

G[i,j] = Σ_m <Φ^{u_c}_lm X_i|Φ^{u_c}_lm X_j> = (2l+1) <χ_i|χ_j>, χ = Φ^{u_c}_l X (CompSpace reduced vectors) on the
complete target space of total L = l.
"""
function gram_images(lib, spaces, half, cs0, X, c, parts, l; workers=Threads.nthreads(), N)
    t0 = time()
    ssd = [spaces[1], spaces[1]]
    ssf, qn = target_sector(c, N, spaces, half)
    csT = BuildCompSpace(ssf, qn, 2l; disp_std=false)
    csT.dim == 0 && return (G=zeros(size(X, 2), size(X, 2)), dim=0, seconds=time() - t0, images=zeros(0, size(X, 2)))
    cpd = component_cpd(parts, l)
    isempty(cpd) && return (G=zeros(size(X, 2), size(X, 2)), dim=csT.dim, seconds=time() - t0, images=zeros(csT.dim, size(X, 2)))
    sg, fac = Tcc.segops_shared!(lib, ssd, cpd; spaces_f=ssf)
    op = Tcc.absorb!(BuildCompOperator(cs0, csT, cpd, sg, 2l; disp_std=false, num_th=workers), fac)
    Y = Tcc.act_block!(zeros(csT.dim, size(X, 2)), op, X; workers)
    # CompSpace reduced vectors of a rank-l image of an L = 0 source carry the norm of ONE m component:
    # Σ_m <Φ_lm Y|Φ_lm X> = (2l+1) <χ_Y|χ_X>  (gate 2: brute force, every m, N = 4, 5)
    (G=(2l + 1) * (Y' * Y), dim=csT.dim, seconds=time() - t0, images=Y)
end

"""<Y|O_R,l|X> for every R in Rs from the block Grams Gc[c] (Wigner–Eckart: Σ_c a^R_c d_c G^c)."""
insertion(Gc, R) = sum(COEF[R][c] * DIMC[c] * Gc[c] for c in BLOCKS)

end # module
