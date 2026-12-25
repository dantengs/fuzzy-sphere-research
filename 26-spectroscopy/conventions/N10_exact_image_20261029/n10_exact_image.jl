# N=10 exact full-image check of projected KK modes. Reads only; frozen Tcc code and restored inputs are never modified.
#   julia --threads=T n10_exact_image.jl p0|k02 RESTORED_N10_RUN_DIR NEW_OUTPUT_DIR
# p0 : regression of the frozen edge_arrays on two saved edges + timing/memory.
# k02: for each projected mode q (Q_K<=0.25 production projection) apply the SAME calibrated generator to the
#      coherent vector q and build ||Gq||^2, ||Kq||^2, ||Zq||^2, ||Pq||^2 = ||Gq - Kq - Zq||^2 with cross terms.
using LinearAlgebra, SHA, TOML, Printf, Dates

const GIB = 1024^3
const TREE_SHA = "5da4202f25c0137fc4a98d9849ed3560fc7f104823c5c5f037b59a4a0d675dd6"  # v0.2.7 tree used by 5816
function rss_bytes()
    Sys.islinux() || return 0
    for line in eachline("/proc/self/status")
        startswith(line, "VmRSS:") && return parse(Int, split(line)[2]) * 1024
    end
    0
end
required_lf(L) = L == 0 ? [1] : [L-1, L, L+1]

# (label, rep, L, pair a,b, C2, delta from three_sector_existing_diagnostics.csv)
const CANDIDATES = [
    ("rep30_L2_s1s1", 30, 2, 1, 1, 9,  4.444970475015936),
    ("rep14_L1_s1s1", 14, 1, 1, 1, 5,  6.08148902385993),
    ("rep30_L2_s0s0", 30, 2, 0, 0, 9,  6.227614002191404),
    ("rep55_L2_s0s0", 55, 2, 0, 0, 14, 5.735413378273743),
]

if ARGS == ["--parse-only"]
    ex = Meta.parseall(read(@__FILE__, String))
    function checkparse(x)
        x isa Expr || return
        x.head in (:error, :incomplete) && error("Julia parse failure: $x")
        foreach(checkparse, x.args)
    end
    checkparse(ex); println("N10_EXACT_PARSE_PASS"); exit()
end
length(ARGS) == 3 && ARGS[1] in ("p0", "k02") || error("usage: n10_exact_image.jl p0|k02 RUN_DIR NEW_OUT_DIR")
const MODE = ARGS[1]
const RUN = realpath(ARGS[2])
const OUT = abspath(ARGS[3])
ispath(OUT) && error("Refusing to reuse output directory $OUT")
get(ENV, "SLURM_JOB_ID", "") != "" || error("run under Slurm only")
const SOURCE = get(ENV, "TCC_SOURCE_FILE", "/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl")
isfile(SOURCE) || error("frozen Tcc source not found")
include(SOURCE)
using .Tcc
string(Tcc.TCC_VERSION) == "0.2.7" || error("Wrong Tcc release $(Tcc.TCC_VERSION)")
Tcc.tree_digest(dirname(SOURCE)) == TREE_SHA || error("Frozen source tree changed")
mkpath(OUT)
const NTHR = Threads.nthreads()
const LOG = joinpath(OUT, "progress.log")
function logp(msg)
    line = string(Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SS"), " rss_GiB=", round(rss_bytes() / GIB, digits=2), " ", msg)
    open(io -> println(io, line), LOG, "a"); println(line); flush(stdout)
end

N = 10
logp("start mode=$MODE threads=$NTHR run=$RUN")
seg = Tcc._checked_load(joinpath(RUN, "segment_spaces.ckpt"))
spaces = seg.spaces
basis_sha = String(Tcc._ckpt_sha(joinpath(RUN, "segment_spaces.ckpt")))
fit = Tcc._checked_load(joinpath(RUN, "kk", "calibration.ckpt"))
coeff = Float64.(fit.coefficients)
logp("loaded segment spaces and calibration: alpha=$(fit.alpha) E0=$(fit.E0) coeff=$coeff")
lib = Tcc.SegLibrary(builder=:tiled, tile_width=64, workers=NTHR, opmat_threads=8)
kt = Tcc.kk_terms(N; cache=joinpath(OUT, "operator_terms"))
logp("kk_terms built")

const CS = Dict{Tuple{Int,Int,Int},Any}()
function compspace(a, b, L)
    get!(CS, (a, b, L)) do
        Tcc.BuildCompSpace([spaces[a+1], spaces[b+1]], [2N, 0, 0], 2L)
    end
end
saved_edge(a, b, li, lf) = Tcc._checked_load(joinpath(RUN, "kk", "edges", "s$(a)_s$(b)_L$(li)_to_L$(lf).ckpt"))

# Target window == saved target? (targets/ were not restored; block windows must be the same vectors.)
function check_target_identity(e, T)
    T.E == e.target_E || error("TARGET_MISMATCH: block energies differ from saved edge target; restore targets/ first")
    cs = Tcc._colsha(T)
    cs == e.target_colsha || error("TARGET_MISMATCH: column SHAs differ from saved edge target; restore targets/ first")
    true
end

if MODE == "p0"
    report = Dict{String,Any}("mode" => "p0", "threads" => NTHR, "basis_sha" => basis_sha,
                              "generator_digest_now" => Tcc.file_digest(joinpath(dirname(SOURCE), "ZhouGenerator.jl")))
    worst = Ref(0.0)
    for (a, b, li, lf, ncol) in ((1, 1, 1, 1, 4), (1, 1, 2, 3, 2))
        key = "s$(a)_s$(b)_L$(li)_to_L$(lf)"
        e = saved_edge(a, b, li, lf)
        report[key*"_saved_generator_digest"] = String(e.identity.generator)
        S = Tcc.source_window(RUN, a, b, li); T = Tcc.source_window(RUN, a, b, lf)
        check_target_identity(e, T)
        report[key*"_source_sha_matches_edge"] = S.sha == e.identity.source_sha
        report[key*"_basis_sha_matches_segment"] = S.basis_sha == basis_sha
        logp("$key windows loaded: source dim=$(S.dim) cols=$(size(S.V,2)) target cols=$(size(T.V,2))")
        cs = compspace(a, b, li); ct = compspace(a, b, lf)
        cs.dim == S.dim && ct.dim == T.dim || error("comp-space dims differ")
        cols = 1:ncol
        t0 = time()
        A = Tcc.edge_arrays(lib, [spaces[a+1], spaces[b+1]], cs, ct, kt, 2, Matrix(S.V[:, cols]), T.V; workers=NTHR, chunk=1)
        dt = time() - t0
        errs = [norm(A.overlaps[p] - e.overlaps[p][:, cols]) / max(1.0, norm(e.overlaps[p][:, cols])) for p in eachindex(A.overlaps)]
        errg = norm(A.image_gram - e.image_gram[:, :, cols]) / max(1.0, norm(e.image_gram[:, :, cols]))
        worst[] = max(worst[], maximum(errs), errg)
        report[key] = Dict("dim_source" => S.dim, "dim_target" => T.dim, "columns" => ncol, "seconds" => dt,
                           "rel_err_overlaps" => errs, "rel_err_image_gram" => errg, "rss_GiB" => rss_bytes() / GIB)
        logp("$key regression: seconds=$(round(dt,digits=1)) err_overlaps=$errs err_gram=$errg")
        S = nothing; T = nothing; A = nothing; GC.gc(true)
    end
    wv = worst[]
    report["worst_rel_err"] = wv
    report["status"] = wv <= 1e-8 ? "P0_PASS" : "P0_FAIL"
    open(io -> TOML.print(io, report), joinpath(OUT, "p0_report.toml"), "w")
    wv <= 1e-8 || error("P0_FAIL regression error $wv")
    open(io -> println(io, "P0_PASS"), joinpath(OUT, "P0_PASS"), "w")
    logp("P0_PASS worst=$wv")
    exit()
end

# ---------------------------------------------------------------- k02
function find_mode(a, b, li, c2, delta)
    r = Tcc._checked_load(joinpath(RUN, "kk", "projections", "s$(a)_s$(b)_L$(li).ckpt"))
    for want in (0.25, 0.5, 0.1, 0.05), (t, chans) in r.threshold_channels
        abs(t - want) < 1e-12 || continue
        for ch in chans
            round(Int, ch.C2) == c2 && ch.Q !== nothing || continue
            for j in axes(ch.Q, 2)
                d = fit.alpha * (ch.energies[j] - fit.E0)
                abs(d - delta) < 1e-7 && return (ch=ch, j=j, delta=d, threshold=t)
            end
        end
    end
    error("mode not found: pair s$(a)_s$(b) L$li C2=$c2 delta=$delta")
end

rows = Any[]; summary = Dict{String,Any}()
for (label, rep, li, a, b, c2, dtarget) in CANDIDATES
    m = find_mode(a, b, li, c2, dtarget)
    ch = m.ch; ids = ch.source_ids; Qm = ch.Q[:, m.j]
    S = Tcc.source_window(RUN, a, b, li)
    q = S.V[:, ids] * Qm
    abs(norm(q) - 1) < 1e-8 || error("q not normalized: $(norm(q))")
    srcE = S.E[ids]; Ebar = sum(abs2.(Qm) .* srcE)
    logp("$label: mode j=$(m.j) threshold=$(m.threshold) Delta=$(m.delta) ncomp=$(length(ids)) srcE-range=($(minimum(srcE)),$(maximum(srcE)))")
    tot = Dict(f => Dict("K2" => 0.0, "Z2" => 0.0, "P2" => 0.0, "G2" => 0.0, "P2inc" => 0.0, "K2inc" => 0.0, "ok" => true)
               for f in (0.1, 1.0, 10.0))
    for lf in required_lf(li)
        e = saved_edge(a, b, li, lf)
        T = Tcc.source_window(RUN, a, b, lf)
        check_target_identity(e, T)
        e.source_E[ids] == srcE || error("saved edge source energies differ")
        cs = compspace(a, b, li); ct = compspace(a, b, lf)
        t0 = time()
        A = Tcc.edge_arrays(lib, [spaces[a+1], spaces[b+1]], cs, ct, kt, 2, reshape(q, :, 1), T.V; workers=NTHR, chunk=1)
        dt = time() - t0
        Mq = coeff[1] .* A.overlaps[1][:, 1] .+ coeff[2] .* A.overlaps[2][:, 1]
        G2 = real(dot(coeff, A.image_gram[:, :, 1] * coeff))
        Mc = coeff[1] .* e.overlaps[1][:, ids] .+ coeff[2] .* e.overlaps[2][:, ids]   # <t|G v_i>
        lin = norm(Mq - Mc * Qm) / max(1.0, norm(Mq))
        lin <= 1e-8 || error("linearity check failed at $label lf=$lf: $lin")
        capt = sum(abs2, Mq)
        capt <= G2 * (1 + 1e-7) + 1e-9 || error("saved-window capture exceeds full image at $label lf=$lf")
        w = (2lf + 1) / (2li + 1)
        for f in (0.1, 1.0, 10.0)
            atol = f * e.energy_atol
            lowm = [e.target_E[t] < srcE[i] - atol for t in eachindex(e.target_E), i in eachindex(ids)]
            zm = [abs(e.target_E[t] - srcE[i]) <= atol for t in eachindex(e.target_E), i in eachindex(ids)]
            WK = (Mc .* lowm) * Qm; WZ = (Mc .* zm) * Qm; W = WK .+ WZ
            guarded = all(srcE .+ atol .< e.target_frontier)
            P2 = G2 - 2 * real(dot(Mq, W)) + sum(abs2, W)
            # incoherent (per-component) version from stored per-column quantities
            P2inc = 0.0; K2inc = 0.0
            for (ci, i) in enumerate(ids)
                Gi = real(dot(coeff, e.image_gram[:, :, i] * coeff)); Mi = Mc[:, ci]
                Wi = Mi .* (lowm[:, ci] .| zm[:, ci])
                P2inc += abs2(Qm[ci]) * (Gi - 2 * real(dot(Mi, Wi)) + sum(abs2, Wi))
                K2inc += abs2(Qm[ci]) * sum(abs2, Mi .* lowm[:, ci])
            end
            tt = tot[f]
            tt["K2"] += w * sum(abs2, WK); tt["Z2"] += w * sum(abs2, WZ); tt["P2"] += w * P2; tt["G2"] += w * G2
            tt["P2inc"] += w * P2inc; tt["K2inc"] += w * K2inc; tt["ok"] &= guarded
            push!(rows, (label, "lf=$lf", f, w, G2, capt, sum(abs2, WK), sum(abs2, WZ), P2, P2inc, K2inc, guarded, dt))
        end
        logp("$label lf=$lf done seconds=$(round(dt,digits=1)) G2=$G2 capture=$capt lin=$lin")
        T = nothing; A = nothing; GC.gc(true)
    end
    S = nothing; GC.gc(true)
    for f in (0.1, 1.0, 10.0)
        tt = tot[f]
        summary["$(label)_atolx$(f)"] = Dict("Delta_bar" => m.delta, "Ebar" => Ebar, "threshold" => m.threshold,
            "K2_coherent" => tt["K2"], "K2_incoherent" => tt["K2inc"], "Z2" => tt["Z2"], "P2_coherent" => tt["P2"],
            "P2_incoherent" => tt["P2inc"], "G2_total" => tt["G2"], "P2_minus_K2" => tt["P2"] - tt["K2"],
            "six_Delta" => 6 * m.delta, "ratio_to_6Delta" => (tt["P2"] - tt["K2"]) / (6 * m.delta),
            "K2_stored_quadratic" => dot(Qm, ch.K2 * Qm), "frontier_guarded" => tt["ok"])
    end
end
Tcc._csv(joinpath(OUT, "mode_images_by_edge.csv"),
         ["label", "edge", "atol_factor", "weight", "G2_full", "capture_saved_targets", "K2", "Z2", "P2_coherent", "P2_incoherent", "K2_incoherent", "frontier_guarded", "seconds"], rows)
open(io -> TOML.print(io, summary), joinpath(OUT, "summary.toml"), "w")
open(io -> println(io, "K02_DONE"), joinpath(OUT, "K02_DONE"), "w")
logp("K02_DONE")
