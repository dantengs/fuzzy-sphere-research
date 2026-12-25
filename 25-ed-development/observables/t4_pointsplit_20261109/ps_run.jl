# ps_run.jl — production driver of the point-split (4,0) / (2,0) insertions on a finished Tcc run (read-only on the run).
#   julia --project=<env> --threads=T ps_run.jl config.toml
# [pointsplit] keys:
#   tcc        path of src/Tcc.jl                pointsplit  path of pointsplit.jl
#   N, g       must match the run                run         run directory (blocks/*/result.ckpt give C2 and the energy calibration)
#   eig        (0,0) L0 eig.ckpt directory (default <run>/blocks/s0_s0_L0/eig.ckpt; an extracted archive copy is allowed)
#   segment    segment_spaces.ckpt directory or segment_split store (its SHA must equal the one recorded in eig.ckpt)
#   half       half-segment checkpoint directory (payload field .space) or "build"
#   out        new output directory      lmax (4)      blocks (["z","h","e"])      dmax (5.0: Δ cut of the extra sources)
#   workers (nthreads)      chunk (4: source columns per operator action)
# Each (block, l) Gram is written atomically to out/grams/<block>_l<l>.ckpt as soon as it is computed (a rerun skips it);
# the summary (selection rules, ratios) is computed from the saved Grams only.
using TOML
const CFG = TOML.parsefile(ARGS[1])["pointsplit"]
include(CFG["tcc"]); using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Serialization, SHA, Printf
include(CFG["pointsplit"]); using .PointSplit
FuzzifiED.SilentStd = true
const N = Int(CFG["N"]); const g = Float64(CFG["g"]); const RUN = CFG["run"]; const OUT = CFG["out"]
const LMAX = Int(get(CFG, "lmax", 4)); const BLK = Symbol.(get(CFG, "blocks", ["z", "h", "e"]))
const ACT = Int(get(CFG, "workers", Threads.nthreads())); const CHUNK = Int(get(CFG, "chunk", 4)); const DMAX = Float64(get(CFG, "dmax", 5.0))
logm(s) = (println(s); flush(stdout))
function main()
    mkpath(joinpath(OUT, "grams")); t0 = time()
    logm("POINTSPLIT N=$N g=$g run=$RUN out=$OUT lmax=$LMAX blocks=$BLK threads=$(Threads.nthreads()) workers=$ACT chunk=$CHUNK")
    # ---------------- source window, calibration, segment bases ----------------
    eigp = get(CFG, "eig", joinpath(RUN, "blocks", "s0_s0_L0", "eig.ckpt"))
    e = Tcc._checked_load(eigp); eig_sha = String(Tcc._ckpt_sha(eigp))
    mf = joinpath(RUN, "manifest.toml")
    if isfile(mf)
        gm = TOML.parsefile(mf); gr = get(get(gm, "physics", Dict()), "g", get(gm, "g", nothing))   # Tcc manifests: [physics] g = "..."
        gr === nothing && logm("WARN run manifest has no g; not checked")
        (gr === nothing || abs(parse(Float64, string(gr)) - g) < 1e-12) || error("config g=$g differs from the run manifest g=$gr")
    end
    rows = Tcc.run_rows(RUN); F = Tcc.tuning_F(rows); F === nothing && error("run lacks ground/current/stress rows")
    alpha = 2 / (F.EJ - F.E0); Δ(E) = alpha * (E - F.E0)
    r0 = sort(Tcc._checked_load(joinpath(RUN, "blocks", "s0_s0_L0", "result.ckpt")).rows; by=x -> x.energy)
    length(r0) >= length(e.energy) && maximum(abs, [x.energy for x in r0[1:length(e.energy)]] - e.energy) < 1e-9 ||
        error("result.ckpt rows do not match eig.ckpt energies")
    C2 = [x.c2 for x in r0[1:length(e.energy)]]
    segp = CFG["segment"]
    sp, basis_sha = if isdir(joinpath(segp, "space_0"))
        store = Tcc.SpaceStore(segp); (s -> Tcc.getspace!(store, s), Tcc._checked_load(joinpath(segp, "bases")).source_sha)
    else
        allsp = Tcc._checked_load(segp).spaces; (s -> allsp[s+1], Tcc._ckpt_sha(segp))
    end
    string(basis_sha) == string(e.basis_sha) || error("segment basis SHA $basis_sha differs from eig.ckpt $(e.basis_sha)")
    spaces = [sp(0), :e in BLK ? sp(1) : sp(0)]
    half = :h in BLK ? (CFG["half"] == "build" ? build_half_segment(N) : Tcc._checked_load(CFG["half"]).space) : nothing
    cs0 = BuildCompSpace([spaces[1], spaces[1]], [2N, 0, 0], 0; disp_std=false)
    cs0.dim == size(e.vectors, 1) || error("CompSpace dimension $(cs0.dim) differs from the eig vectors $(size(e.vectors, 1))")
    c2i(x) = abs(x - round(x)) < 1e-4 ? round(Int, x) : -1
    pickc(cc) = sort([i for i in eachindex(e.energy) if c2i(C2[i]) == cc]; by=i -> e.energy[i])
    i0 = pickc(0); i2 = pickc(2); i5 = pickc(5); i14 = pickc(14)
    (length(i0) >= 2 && !isempty(i2) && !isempty(i5) && !isempty(i14)) || error("window lacks vac/S/v/T/T4")
    named = [i0[1], i0[2], i2[1], i5[1], i14[1]]
    extra = [i for i in eachindex(e.energy) if !(i in named) && c2i(C2[i]) in (0, 2, 5, 14) && Δ(e.energy[i]) <= DMAX]
    ids = [named; extra]
    labels = [["vac", "S", "v", "T", "T4"]; ["C2_$(c2i(C2[i]))_E$(i)" for i in extra]]
    srcE = e.energy[ids]; srcC2 = C2[ids]
    X = Matrix{Float64}(e.vectors[:, ids]); e = nothing; GC.gc()
    logm(@sprintf("source window dim %d; alpha %.12f; segment SHA %s; %d sources:", cs0.dim, alpha, basis_sha, length(ids)))
    for k in eachindex(ids); logm(@sprintf("  %-14s Δ=%.6f C2=%.6f", labels[k], Δ(srcE[k]), srcC2[k])); end
    lib = SegLibrary(builder=:tiled, tile_width=Int(get(CFG, "tile", 64)), workers=ACT, opmat_threads=Int(get(CFG, "native", 8)))
    ident = Dict("N" => N, "g" => g, "eig_sha" => eig_sha, "basis_sha" => string(basis_sha), "labels" => labels,
                 "pointsplit_sha" => bytes2hex(sha256(read(CFG["pointsplit"]))), "version" => "pointsplit-v1")
    # ---------------- Γ² rank-0 on the sources (anchors) ----------------
    gp = joinpath(OUT, "gamma2_r0.ckpt")
    if !isdir(gp)
        t = Tcc.gamma2_terms(N, 0)[1]; sg, fac = segops_shared!(lib, [spaces[1], spaces[1]], t)
        op = absorb!(BuildCompOperator(cs0, cs0, t, sg, 0; disp_std=false, num_th=ACT), fac)
        Tcc._atomic_save(gp, (ident=ident, M=X' * Tcc.act_block!(zeros(cs0.dim, size(X, 2)), op, X; workers=ACT)))
        op = nothing; GC.gc(); logm("saved Γ² rank 0 on the sources")
    end
    # ---------------- block Grams ----------------
    WB = PointSplit.weight_basis()
    for c in BLK
        parts, _ = PointSplit.component_parts(N, WB[c][1][1])
        for l in 0:LMAX
            p = joinpath(OUT, "grams", "$(c)_l$(l).ckpt")
            if isdir(p)
                Tcc._checked_load(p).ident == ident || error("existing $p has another identity; use a new out directory")
                logm("reuse $p"); continue
            end
            ta = time()
            ssf, qn = PointSplit.target_sector(c, N, spaces, half)
            csT = BuildCompSpace(ssf, qn, 2l; disp_std=false)
            cpd = PointSplit.component_cpd(parts, l)
            G = zeros(size(X, 2), size(X, 2)); Z = c === :z && l == 0 ? zeros(size(X, 2), size(X, 2)) : nothing
            if csT.dim > 0 && !isempty(cpd)
                sg, fac = segops_shared!(lib, [spaces[1], spaces[1]], cpd; spaces_f=ssf)
                op = absorb!(BuildCompOperator(cs0, csT, cpd, sg, 2l; disp_std=false, num_th=ACT), fac)
                tb = time(); Ys = Matrix{Float64}[]
                for c0 in 1:CHUNK:size(X, 2)
                    cols = c0:min(c0 + CHUNK - 1, size(X, 2))
                    push!(Ys, Tcc.act_block!(zeros(csT.dim, length(cols)), op, X[:, cols]; workers=ACT))
                    if length(Ys) * CHUNK * csT.dim * 8 > Float64(get(CFG, "image_bytes", 64e9)) && c0 + CHUNK <= size(X, 2)
                        error("images exceed image_bytes; raise it or lower the number of sources")
                    end
                end
                Y = reduce(hcat, Ys); Ys = nothing
                G = (2l + 1) * (Y' * Y)                       # Σ_m <Φ_lm Xi|Φ_lm Xj> (gate 2)
                Z !== nothing && (Z = X' * Y)                 # Φ^z_0 = Q_G (positive multiple of Tcc's Q_G)
                Y = nothing; op = nothing; GC.gc()
                logm(@sprintf("GRAM block %s l=%d dim %d channels %d build %.1f s action %.1f s", c, l, csT.dim, length(cpd), tb - ta, time() - tb))
            else
                logm("GRAM block $c l=$l empty (dim $(csT.dim), channels $(length(cpd)))")
            end
            Tcc._atomic_save(p, (ident=ident, block=string(c), l=l, dim=csT.dim, G=G, QG=Z, seconds=time() - ta))
        end
        c === :h && half !== nothing && release!(lib, half)
        c === :e && release!(lib, spaces[2])
        GC.gc()
    end
    summarize(ident, labels, srcE, srcC2, alpha, F.E0)
    logm(@sprintf("POINTSPLIT_DONE seconds=%.1f maxrss_gib=%.2f", time() - t0, Sys.maxrss() / 2^30))
end

const BOOT = Dict((1, 1, 2) => 0.967168, (2, 2, 2) => 0.895424, (2, 2, 4) => 0.943368, (4, 4, 2) => 0.862852, (4, 4, 4) => 0.810768)
function summarize(ident, labels, srcE, srcC2, alpha, E0)
    ld(c, l) = Tcc._checked_load(joinpath(OUT, "grams", "$(c)_l$(l).ckpt"))
    n0 = Tcc._checked_load(joinpath(OUT, "gamma2_r0.ckpt")).M; QG = ld(:z, 0).QG
    vac, S, v, T, T4 = 1, 2, 3, 4, 5
    s = ones(length(labels))
    s[v] = sign(n0[v, vac]); s[S] = sign(s[v] * n0[v, S]); s[T] = sign(s[v] * n0[T, v])
    ZT = s[T] * QG[T, vac]; s[T4] = sign(QG[T4, T] * s[T] / ZT)
    P = Diagonal(s); n0 = P * n0 * P; QG = P * QG * P
    lam_vvt = BOOT[(1, 1, 2)] * n0[T, v] / n0[v, vac]
    qg = (ttt=BOOT[(2, 2, 2)] * QG[T, T] / QG[T, vac], ttt4=BOOT[(2, 2, 4)] * QG[T4, T] / QG[T, vac], t4t4t=BOOT[(4, 4, 2)] * QG[T4, T4] / QG[T, vac])
    out = Dict{String,Any}("ident" => ident, "labels" => labels, "Delta" => alpha .* (srcE .- E0), "C2" => srcC2, "lambda_vvt_abs" => lam_vvt,
                           "QG_route_over_vvt" => Dict(string(k) => v / lam_vvt for (k, v) in pairs(qg)), "per_l" => Dict{String,Any}())
    zeros55 = [(vac, vac), (S, S), (v, v), (vac, S), (vac, v), (vac, T), (S, T), (v, T), (v, T4), (S, v)]
    zeros14 = [(vac, vac), (S, S), (vac, S), (vac, v), (S, v), (vac, T4), (S, T4), (v, T), (v, T4)]
    csv = open(joinpath(OUT, "pointsplit_values.csv"), "w")
    println(csv, "N,l,Z_T4_O55,Z_T_O14,sel55,sel14,t4t4t4,ttt4_O55,R4,ttt_O14,t4t4t_O14,ttt4_O14,vvt_O14,RT_O14,ttt_QG,ttt4_QG,t4t4t_QG,RT_QG")
    for l in 0:LMAX
        all(cc -> isdir(joinpath(OUT, "grams", "$(cc)_l$(l).ckpt")), PointSplit.BLOCKS) || continue
        Gc = Dict(cc => P * ld(cc, l).G * P for cc in PointSplit.BLOCKS)
        A = PointSplit.insertion(Gc, 55); B = PointSplit.insertion(Gc, 14)
        sel55 = maximum(abs(A[a, b]) for (a, b) in zeros55) / abs(A[T4, vac]); sel14 = maximum(abs(B[a, b]) for (a, b) in zeros14) / abs(B[T, vac])
        r = (t4t4t4=BOOT[(4, 4, 4)] * A[T4, T4] / A[T4, vac] / lam_vvt, ttt4_O55=BOOT[(2, 2, 4)] * A[T, T] / A[T4, vac] / lam_vvt,
             ttt_O14=BOOT[(2, 2, 2)] * B[T, T] / B[T, vac] / lam_vvt, t4t4t_O14=BOOT[(4, 4, 2)] * B[T4, T4] / B[T, vac] / lam_vvt,
             ttt4_O14=BOOT[(2, 2, 4)] * B[T4, T] / B[T, vac] / lam_vvt, vvt_O14=BOOT[(1, 1, 2)] * B[v, v] / B[T, vac] / lam_vvt)
        out["per_l"]["l$l"] = Dict("Z_T4_O55" => A[T4, vac], "Z_T_O14" => B[T, vac], "selection55" => sel55, "selection14" => sel14,
                                   "O55" => A, "O14" => B, (string(k) => v for (k, v) in pairs(r))...)
        println(csv, join(Any[N, l, A[T4, vac], B[T, vac], sel55, sel14, r.t4t4t4, r.ttt4_O55, r.t4t4t4 / r.ttt4_O55, r.ttt_O14, r.t4t4t_O14,
                              r.ttt4_O14, r.vvt_O14, r.t4t4t_O14 / r.ttt_O14, qg.ttt / lam_vvt, qg.ttt4 / lam_vvt, qg.t4t4t / lam_vvt, qg.t4t4t / qg.ttt], ','))
        logm(@sprintf("l=%d sel55 %.1e sel14 %.1e | t4t4t4 %+.5f ttt4(O55) %+.5f R4 %.5f | ttt(O14) %+.5f t4t4t(O14) %+.5f RT(O14) %.5f vvt(O14) %+.5f",
                      l, sel55, sel14, r.t4t4t4, r.ttt4_O55, r.t4t4t4 / r.ttt4_O55, r.ttt_O14, r.t4t4t_O14, r.t4t4t_O14 / r.ttt_O14, r.vvt_O14))
    end
    close(csv)
    # kernels over l (only when every non-zero l = 0..2N-2 is present): contact sum rule, local K2, point split at θ
    if all(l -> all(cc -> isdir(joinpath(OUT, "grams", "$(cc)_l$(l).ckpt")), PointSplit.BLOCKS), 0:2N-2)
        O55 = [out["per_l"]["l$l"]["O55"] for l in 0:2N-2]; O14 = [out["per_l"]["l$l"]["O14"] for l in 0:2N-2]
        sc = maximum(maximum(abs, A) for A in O55)
        out["contact_sum_rule_55"] = maximum(abs, sum(O55)) / sc
        out["K1_55_relative"] = maximum(abs, sum(l * (l + 1) * O55[l+1] for l in 0:2N-2)) / sc
        logm(@sprintf("contact sum rule Σ_l O55_l = 0: %.1e ; K1 = Σ l(l+1) O55_l: %.1e (relative)", out["contact_sum_rule_55"], out["K1_55_relative"]))
        Pl(l, x) = l == 0 ? 1.0 : l == 1 ? x : ((2l - 1) * x * Pl(l - 1, x) - (l - 1) * Pl(l - 2, x)) / l
        ks = [("K2", l -> Float64(l * (l + 1))^2), ("theta_pi_2", l -> Pl(l, 0.0)), ("theta_3pi_4", l -> Pl(l, cos(3π / 4))), ("theta_pi", l -> Pl(l, -1.0))]
        kcsv = open(joinpath(OUT, "pointsplit_kernels.csv"), "w")
        println(kcsv, "N,kernel,Z_T4_O55,t4t4t4,ttt4_O55,R4,ttt_O14,t4t4t_O14,RT_O14,vvt_O14")
        for (nm, w) in ks
            A = sum(w(l) * O55[l+1] for l in 0:2N-2); B = sum(w(l) * O14[l+1] for l in 0:2N-2)
            t444 = BOOT[(4, 4, 4)] * A[T4, T4] / A[T4, vac] / lam_vvt; tt4 = BOOT[(2, 2, 4)] * A[T, T] / A[T4, vac] / lam_vvt
            ttt = BOOT[(2, 2, 2)] * B[T, T] / B[T, vac] / lam_vvt; t4t = BOOT[(4, 4, 2)] * B[T4, T4] / B[T, vac] / lam_vvt
            vvt = BOOT[(1, 1, 2)] * B[v, v] / B[T, vac] / lam_vvt
            println(kcsv, join(Any[N, nm, A[T4, vac], t444, tt4, t444 / tt4, ttt, t4t, t4t / ttt, vvt], ','))
            logm(@sprintf("kernel %-11s t4t4t4 %+.5f ttt4(O55) %+.5f R4 %.5f | ttt(O14) %+.5f RT(O14) %.5f vvt(O14) %+.5f", nm, t444, tt4, t444 / tt4, ttt, t4t / ttt, vvt))
        end
        close(kcsv)
    end
    logm(@sprintf("Q_G route (÷vvt): ttt %.6f ttt4 %.6f t4t4t %.6f RT %.6f ; lambda_vvt(abs) %.8f", qg.ttt / lam_vvt, qg.ttt4 / lam_vvt, qg.t4t4t / lam_vvt, qg.t4t4t / qg.ttt, lam_vvt))
    open(io -> serialize(io, out), joinpath(OUT, "pointsplit_summary.jls"), "w")
end

main()
