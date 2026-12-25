# Scalar x scalar -> any operator: rank-l matrix elements of the phi (Gamma2), T14 (Q_G) and S (O_S) insertions between
# L0 scalar sources and L_l targets inside one SU(2)_A x SU(2)_B block.  Blocks: integer (0,0), (1,1), (2,2) of the run,
# and the half-integer (1/2,1/2) sector of ope3.  The insertions are SO(4)-singlet components, so <Z|O|X> is taken inside
# the block shared by X and Z; the SO(5) > SO(4) isoscalar factor is applied afterwards (python, unitary CG).
# Q_G and O_S are kept as two parts (density, pairing).  2026-10-16, Tcc v0.2.7 (code_v027).
# usage: julia xy_blocks.jl RUN_TOML OUT_DIR OPE3_DIR [lmax]
include("/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl"); using .Tcc, TOML, LinearAlgebra, Printf

@eval Tcc begin
function tensor_g_rank_parts(nm, l; radius2=1.0)
    n = GetDensityObs(nm, 2, Matrix{Float64}(I, 2, 2); norm_r2=1.0)
    Ω = Float64[0 1; 0 0]
    pair = StoreComps(GetPairingObs(nm, 2, Ω; norm_r2=1.0, mom_incr=false))
    Δ = StoreComps(SphereObs(pair.s2, pair.l2m, (l2, m2) -> (isodd(m2 ÷ 2) ? -1 : 1) * pair.get_comp(l2, -m2)))
    q = [0, 0, 0]
    nn = FuzzifiED.SO3lver.AngModes(StoreComps(n * n)); n1 = FuzzifiED.SO3lver.AngModes(StoreComps(n))
    aa = SingleSegCouple(2, 1, nn, 2l, q); bb = SingleSegCouple(2, 2, nn, 2l, q)
    ab = ContactCouple([n, n], zeros(Int, 3, 2), 2l) / sqrt(4π)
    na = SingleSegCouple(2, 1, n1, 2l, q); nb = SingleSegCouple(2, 2, n1, 2l, q)
    pab = ContactCouple([Δ', Δ], [2 -2; 0 0; 0 0], 2l) / sqrt(4π) + ContactCouple([Δ, Δ'], [-2 2; 0 0; 0 0], 2l) / sqrt(4π)
    k = nm / (4π); pref = 4 / (sqrt(20) * radius2^2)
    [pref * (aa + bb - ab - k * (na + nb)), pref * (-2 * pab)]
end
end

c = Tcc.pipeline_config(TOML.parsefile(ARGS[1])); c["g"] = Tcc.resolved_g(c)
od = abspath(ARGS[2]); o3 = ARGS[3]; lmax = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 4
mkpath(joinpath(od, "edges")); out = c["out"]; N = c["N"]; cache = get(c, "kk_cache", "")
t0 = time(); spaces, sha = Tcc.ope3_spaces(c)
println("XYB_START N=$N threads=$(Threads.nthreads()) load=$(round(time()-t0; digits=1))s"); flush(stdout)
lib = Tcc.SegLibrary(builder=:tiled, tile_width=get(c, "tile", 64), workers=get(c, "workers", Threads.nthreads()), opmat_threads=get(c, "native", 8))
spc(s) = spaces isa Tcc.SpaceStore ? Tcc.getspace!(spaces, s) : spaces[s+1]
F = Tcc.tuning_F(Tcc.run_rows(out)); alpha = 2 / (F.EJ - F.E0); E0 = F.E0; Δ(E) = alpha * (E - E0)
act = Threads.nthreads()
TERMS = Dict{Tuple{Symbol,Int},Any}()
terms(kind, l) = get!(TERMS, (kind, l)) do
    kind === :gamma2 ? Tcc.ope3_terms(N, :gamma2, l; cache) :
    kind === :singlet ? Tcc.ope3_terms(N, :singlet, l; cache) :
    Tcc.with_obs_r2(() -> Tcc.tensor_g_rank_parts(N, l; radius2=Float64(N)), 1.0)
end
winab(a, b, l) = (w = Tcc.source_window(out, a, b, l); w !== nothing ? w : Tcc.target_window(out, a, b, l))
function modes_ab(a, b, l, W)
    p = joinpath(out, "kk", "projections", "s$(a)_s$(b)_L$(l).ckpt"); isdir(p) || return nothing
    x = Tcc._checked_load(p)
    (x.source_sha == W.sha && length(x.source_E) == length(W.E)) || return nothing
    hit = filter(t -> t[1] == 0.25, x.threshold_channels); isempty(hit) && return nothing
    ms = Any[]
    for ch in last(only(hit))
        ch.Q === nothing && continue
        k2 = diag(ch.Q' * ch.K2 * ch.Q)
        for j in axes(ch.Q, 2)
            v = zeros(length(W.E)); v[ch.source_ids] = ch.Q[:, j]
            push!(ms, (c2=ch.C2, energy=ch.energies[j], sigmaE=ch.energy_mixing_residual[j], K2=k2[j], coeff=v, label="kk_C2_$(ch.C2)_m$(j)"))
        end
    end
    ms
end
rawmodes(E, C2) = [(c2=round(Int, C2[i]), energy=E[i], sigmaE=0.0, K2=NaN, coeff=(v = zeros(length(E)); v[i] = 1.0; v), label="raw_$(i)") for i in eachindex(E)]
rows = ["N,sector,insertion,rank,X_label,X_C2,X_Delta,X_K2,X_sigmaE,Z_label,Z_C2,Z_Delta,Z_K2,Z_sigmaE,me_1,me_2"]
function emit!(sector, ins, l, X, Zs, M)       # M: overlaps (vector of matrices, T' O_p S[:,cols]) ; X has coeff over cols
    for z in Zs
        Δ(z.energy) <= 6.6 || continue
        me = [dot(z.coeff, Mp * X.xc) for Mp in M]
        push!(rows, join(Any[N, sector, ins, l, X.label, X.c2, Δ(X.energy), X.K2, X.sigmaE, z.label, z.c2, Δ(z.energy), z.K2, z.sigmaE,
                             me[1], length(me) > 1 ? me[2] : 0.0], ","))
    end
end
function do_sector!(sector, ss, qn, W, modesW)
    W0 = W[0]; low = [i for i in eachindex(W0.E) if Δ(W0.E[i]) <= 5.0]
    srcs = [merge(m, (xc=m.coeff[low],)) for m in modesW[0] if Δ(m.energy) <= 5.0 &&
            sum(abs2, m.coeff[setdiff(eachindex(m.coeff), low)]; init=0.0) < 1e-6]
    cs = Dict(l => Tcc.BuildCompSpace(ss, qn, 2l) for l in keys(W))
    for l in sort(collect(keys(W)))
        Tw = W[l]; ident(tag) = (tag=tag, source_sha=W0.sha, target_sha=Tw.sha, basis=sha, cols=low, version="xyblocks-v1")
        insl = sector == "s0_s0" ? (:gamma2, :tensorG, :singlet) : (:gamma2, :tensorG)
        for kind in insl
            e = Tcc._ope3_edge(od, "$(sector)_$(kind)_r$(l)", lib, ss, cs[0], cs[l], terms(kind, l), 2l, W0, low, Tw,
                               ident("$(sector)_$(kind)_$(l)"); workers=act, image_bytes=16e9)
            for X in srcs; emit!(sector, String(kind), l, X, modesW[l], e.overlaps); end
        end
        println("XYB $(sector) L$l dimT=$(size(Tw.V,1)) nT=$(length(Tw.E)) srcs=$(length(srcs)) t=$(round(time()-t0; digits=1))"); flush(stdout)
    end
end
# integer blocks
for (a, b) in (get(ENV, "TCC_XY_HALF_ONLY", "0") == "1" ? Tuple{Int,Int}[] : [(0, 0), (1, 1), (2, 2)])
    W = Dict{Int,Any}(); MW = Dict{Int,Any}()
    for l in 0:lmax
        w = winab(a, b, l); w === nothing && continue
        m = modes_ab(a, b, l, w); W[l] = w; MW[l] = m === nothing ? rawmodes(w.E, w.C2) : m
    end
    haskey(W, 0) || continue
    do_sector!("s$(a)_s$(b)", [spc(a), spc(b)], [2N, 0, 0], W, MW)
end
# half-integer (1/2,1/2) sector from ope3 (raw eigenstates; no KK there)
hd = joinpath(o3, "half")
if isdir(joinpath(hd, "segment.ckpt"))
    segp = joinpath(hd, "segment.ckpt"); seg = Tcc._checked_load(segp).space; ssha = String(Tcc._ckpt_sha(segp))
    W = Dict{Int,Any}(); MW = Dict{Int,Any}()
    for l in 0:lmax
        p = joinpath(hd, "blocks", "L$l", "eig.ckpt"); isdir(p) || continue
        w = Tcc._checked_load(p)
        W[l] = (E=w.energy, C2=w.c2, V=w.vectors, sha=ssha * "|L$l|" * string(length(w.energy))); MW[l] = rawmodes(w.energy, w.c2)
    end
    haskey(W, 0) && do_sector!("half", [seg, seg], [2N, 0, 2], W, MW)
end
open(io -> foreach(l -> println(io, l), rows), joinpath(od, "xy_blocks_raw.csv"), "w")
println("XYB_DONE rows=$(length(rows)-1) seconds=$(round(time()-t0; digits=1)) maxrss_gib=$(round(Sys.maxrss()/2^30; digits=2))")
