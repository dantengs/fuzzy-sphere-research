# N=10 follow-up on existing vectors: direct parity, cross-window overlaps and coherent images of locked q vectors.
# No eigen solve. Frozen Tcc code and all inputs are read only; everything is written under a new output directory.
#   julia --threads=T n10_followup.jl smoke|full Q_LIST NEW_OUTPUT_DIR
# coherent: for each q, Gq acts on the coherent vector; K and Z are split per source energy from the saved edge, as in K02.
# overlaps: U = Va' Vb and both Grams for block and target windows of one (pair, L).
# parity  : <v_i|P|v_j> on every saved window, and <q|P|q>, using src/parity.jl.
using LinearAlgebra, SHA, TOML, Printf, Dates

const GIB = 1024^3
const TREE_SHA = "5da4202f25c0137fc4a98d9849ed3560fc7f104823c5c5f037b59a4a0d675dd6"  # v0.2.7
const FROZEN_COEFF = [-678.8481390009279, 647.4376803695121]
const FROZEN_ALPHA = 0.6157798463994382
const W = "/nfs/work/researcher/review/N10_windows_20261030/results"
const OLD = "/nfs/work/researcher/review/N10_exact_image_20261029/restored_inputs/Tcc_v0.0.1_20261011/results/supp_v027_20261016/N10"
const RUNS = Dict("OLD_FULL" => OLD, "S0" => "$W/N10_S0", "T2" => "$W/N10_T2", "W1" => "$W/N10_W1", "W2" => "$W/N10_W2")
const SEGMENT = joinpath(OLD, "segment_spaces.ckpt")
const NEW_SETTINGS = ["S0", "T2", "W1", "W2"]
const U_PAIRS = [("OLD_FULL", "S0"), ("S0", "T2"), ("T2", "W2"), ("W1", "W2"), ("S0", "W2")]
const U_BLOCKS = [(0, 0, 0), (0, 0, 1), (0, 0, 2), (0, 0, 3), (1, 1, 0), (1, 1, 1), (1, 1, 2), (1, 1, 3), (0, 1, 1)]
const ATOLS = (0.1, 1.0, 10.0)
required_lf(L) = L == 0 ? [1] : [L-1, L, L+1]

function rss_bytes()
    for line in eachline("/proc/self/status")
        startswith(line, "VmRSS:") && return parse(Int, split(line)[2]) * 1024
    end
    0
end

length(ARGS) == 3 && ARGS[1] in ("smoke", "full") || error("usage: n10_followup.jl smoke|full Q_LIST NEW_OUT_DIR")
const MODE = ARGS[1]
const QFILE = realpath(ARGS[2])
const OUT = abspath(ARGS[3])
ispath(OUT) && error("Refusing to reuse output directory $OUT")
get(ENV, "SLURM_JOB_ID", "") != "" || error("run under Slurm only")
const SOURCE = get(ENV, "TCC_SOURCE_FILE", "/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl")
include(SOURCE)
using .Tcc
string(Tcc.TCC_VERSION) == "0.2.7" || error("Wrong Tcc release $(Tcc.TCC_VERSION)")
Tcc.tree_digest(dirname(SOURCE)) == TREE_SHA || error("Frozen source tree changed")
mkpath(OUT); mkpath(joinpath(OUT, "overlaps")); mkpath(joinpath(OUT, "parity"))
const NTHR = Threads.nthreads()
function logp(msg)
    line = string(Dates.format(now(UTC), dateformat"yyyy-mm-ddTHH:MM:SS"), " rss_GiB=", round(rss_bytes() / GIB, digits=2), " ", msg)
    open(io -> println(io, line), joinpath(OUT, "progress.log"), "a"); println(line); flush(stdout)
end
stamp(name) = open(io -> println(io, Dates.now(UTC)), joinpath(OUT, name), "w")

const N = 10
logp("start mode=$MODE threads=$NTHR q_list_sha=$(bytes2hex(open(sha256, QFILE)))")
seg = Tcc._checked_load(SEGMENT)
const SPACES = seg.spaces
const BASIS_SHA = String(Tcc._ckpt_sha(SEGMENT))
const FIT = Dict(s => Tcc._checked_load(joinpath(r, "kk", "calibration.ckpt")) for (s, r) in RUNS)
for (s, f) in FIT
    Float64.(f.coefficients) == FROZEN_COEFF || error("$s coefficients differ from frozen $(f.coefficients)")
    abs(f.alpha - FROZEN_ALPHA) < 1e-12 || error("$s alpha differs $(f.alpha)")  # refit in each run: differs at rounding level
    logp("$s coefficients exact, alpha=$(repr(f.alpha)) diff=$(f.alpha - FROZEN_ALPHA) E0=$(repr(f.E0))")
end
logp("calibration of all settings matches the frozen values; basis_sha=$BASIS_SHA")
const LIB = Tcc.SegLibrary(builder=:tiled, tile_width=64, workers=NTHR, opmat_threads=8)
const KT = Tcc.kk_terms(N; cache=joinpath(OUT, "operator_terms"))
const CS = Dict{Tuple{Int,Int,Int},Any}()
compspace(a, b, L) = get!(CS, (a, b, L)) do
    Tcc.BuildCompSpace([SPACES[a+1], SPACES[b+1]], [2N, 0, 0], 2L)
end

# OLD_FULL has no targets/ restored; its block windows are its edge targets (K02 checked column SHAs the same way).
function target_or_block(run, a, b, lf)
    T = Tcc.target_window(run, a, b, lf)
    T !== nothing && return T
    Tcc.source_window(run, a, b, lf)
end
function load_block(s, a, b, L)
    S = Tcc.source_window(RUNS[s], a, b, L)
    S === nothing && return nothing
    S.basis_sha == BASIS_SHA || error("$s s$(a)_s$(b)_L$L is in another segment basis")
    S
end

function read_q()
    lines = readlines(QFILE); head = split(lines[1], '\t'); out = Any[]
    for l in lines[2:end]
        d = Dict(zip(head, split(l, '\t')))
        m = match(r"^s(\d)_s(\d)_L(\d+)$", d["block"])
        push!(out, (label=String(d["label"]), role=String(d["role"]), setting=String(d["setting"]), block=String(d["block"]),
                    a=parse(Int, m[1]), b=parse(Int, m[2]), L=parse(Int, m[3]), C2=parse(Int, d["C2"]), P=parse(Int, d["P"]),
                    energy=parse(Float64, d["energy"]), Delta=parse(Float64, d["Delta"]),
                    ids=parse.(Int, split(d["ids"], ',')), coeffs=parse.(Float64, split(d["coeffs"], ','))))
    end
    out
end

# ---------------------------------------------------------------- coherent images
function stage_coherent(qs)
    edge_rows = Any[]; sum_rows = Any[]; worst_reg = Ref(0.0); nreg = Ref(0)
    groups = Dict{Tuple{String,String},Vector{Any}}()
    for q in qs; push!(get!(groups, (q.setting, q.block), Any[]), q); end
    for key in sort(collect(keys(groups)))
        s, block = key; g = groups[key]; a, b, li = g[1].a, g[1].b, g[1].L
        S = load_block(s, a, b, li)
        S === nothing && error("no source window $s $block")
        Qmat = zeros(length(S.E), length(g))
        for (c, q) in enumerate(g)
            abs(norm(q.coeffs) - 1) < 1e-8 || error("coefficients not normalized: $(q.label) $s")
            Ebar = sum(abs2.(q.coeffs) .* S.E[q.ids])
            abs(Ebar - q.energy) < 1e-8 || error("locked energy differs for $(q.label) $s: $Ebar vs $(q.energy)")
            Qmat[q.ids, c] .= q.coeffs
        end
        qv = S.V * Qmat
        all(c -> abs(norm(view(qv, :, c)) - 1) < 1e-8, axes(qv, 2)) || error("microscopic q not normalized in $s $block")
        tot = Dict((c, f) => Dict("K2" => 0.0, "Z2" => 0.0, "P2" => 0.0, "G2" => 0.0, "GK" => 0.0, "GZ" => 0.0, "KZ" => 0.0, "ok" => true)
                   for c in eachindex(g), f in ATOLS)
        for lf in required_lf(li)
            epath = joinpath(RUNS[s], "kk", "edges", "s$(a)_s$(b)_L$(li)_to_L$(lf).ckpt")
            isdir(epath) || error("missing edge $epath")
            e = Tcc._checked_load(epath)
            e.source_E == S.E || error("edge source energies differ from block $s $block lf=$lf")
            T = target_or_block(RUNS[s], a, b, lf)
            T.E == e.target_E && Tcc._colsha(T) == e.target_colsha || error("target window differs from saved edge $s $block lf=$lf")
            t0 = time()
            A = Tcc.edge_arrays(LIB, [SPACES[a+1], SPACES[b+1]], compspace(a, b, li), compspace(a, b, lf), KT, 2, qv, T.V; workers=NTHR, chunk=1)
            dt = time() - t0
            coeff = FROZEN_COEFF; frontier = e.target_frontier === nothing ? Inf : e.target_frontier
            w = (2lf + 1) / (2li + 1)
            for (c, q) in enumerate(g)
                Mq = coeff[1] .* A.overlaps[1][:, c] .+ coeff[2] .* A.overlaps[2][:, c]
                G2 = real(dot(coeff, A.image_gram[:, :, c] * coeff))
                Mc = coeff[1] .* e.overlaps[1][:, q.ids] .+ coeff[2] .* e.overlaps[2][:, q.ids]
                lin = norm(Mq - Mc * q.coeffs) / max(1.0, norm(Mq))
                lin <= 1e-8 || error("linearity failed $(q.label) $s lf=$lf: $lin")
                capt = sum(abs2, Mq)
                capt <= G2 * (1 + 1e-7) + 1e-9 || error("saved-window capture exceeds image $(q.label) $s lf=$lf")
                if length(q.ids) == 1      # a single stored column must reproduce the saved edge exactly
                    i = q.ids[1]
                    errG = norm(A.image_gram[:, :, c] - e.image_gram[:, :, i]) / max(1.0, norm(e.image_gram[:, :, i]))
                    worst_reg[] = max(worst_reg[], errG, lin); nreg[] += 1
                end
                srcE = S.E[q.ids]
                for f in ATOLS
                    atol = f * e.energy_atol
                    lowm = [e.target_E[t] < srcE[i] - atol for t in eachindex(e.target_E), i in eachindex(srcE)]
                    zm = [abs(e.target_E[t] - srcE[i]) <= atol for t in eachindex(e.target_E), i in eachindex(srcE)]
                    WK = (Mc .* lowm) * q.coeffs; WZ = (Mc .* zm) * q.coeffs; WW = WK .+ WZ
                    guarded = all(srcE .+ atol .< frontier)
                    K2 = sum(abs2, WK); Z2 = sum(abs2, WZ); P2 = G2 - 2dot(Mq, WW) + sum(abs2, WW)
                    GK = dot(Mq, WK); GZ = dot(Mq, WZ); KZ = dot(WK, WZ)
                    tt = tot[(c, f)]
                    tt["K2"] += w * K2; tt["Z2"] += w * Z2; tt["P2"] += w * P2; tt["G2"] += w * G2
                    tt["GK"] += w * GK; tt["GZ"] += w * GZ; tt["KZ"] += w * KZ; tt["ok"] &= guarded
                    push!(edge_rows, (q.label, q.role, s, block, lf, f, w, G2, capt, G2 - capt, K2, Z2, P2, GK, GZ, KZ, guarded, lin, dt))
                end
            end
            logp("$s $block lf=$lf qs=$(length(g)) nt=$(length(T.E)) seconds=$(round(dt,digits=1))")
            T = nothing; A = nothing; e = nothing; GC.gc(true)
        end
        for (c, q) in enumerate(g), f in ATOLS
            tt = tot[(c, f)]
            push!(sum_rows, (q.label, q.role, s, block, q.C2, q.P, q.Delta, length(q.ids), minimum(S.E[q.ids]), maximum(S.E[q.ids]), f,
                             tt["G2"], tt["K2"], tt["Z2"], tt["P2"], tt["GK"], tt["GZ"], tt["KZ"], tt["P2"] - tt["K2"], 6q.Delta,
                             tt["P2"] - tt["K2"] - 6q.Delta, tt["ok"]))
        end
        S = nothing; qv = nothing; GC.gc(true)
    end
    worst_reg[] <= 1e-8 || error("single-column regression against saved edges failed: $(worst_reg[])")
    Tcc._csv(joinpath(OUT, "coherent_images_by_edge.csv"),
             ["label", "role", "setting", "block", "lf", "atol_factor", "weight", "G2", "capture", "tail", "K2", "Z2", "P2", "G_K", "G_Z", "K_Z", "guarded", "lin_err", "seconds"], edge_rows)
    Tcc._csv(joinpath(OUT, "coherent_images_per_q.csv"),
             ["label", "role", "setting", "block", "C2", "P", "Delta_bar", "ncomp", "Emin", "Emax", "atol_factor", "G2", "K2", "Z2", "P2", "G_K", "G_Z", "K_Z",
              "P2_minus_K2", "six_Delta", "residual", "guarded"], sum_rows)
    logp("coherent done single_column_regressions=$(nreg[]) worst=$(worst_reg[])")
end

# ---------------------------------------------------------------- cross-window overlaps
function window(s, a, b, L, kind)
    kind == "block" ? load_block(s, a, b, L) : Tcc.target_window(RUNS[s], a, b, L)
end
function stage_overlaps(pairs, blocks)
    rows = Any[]
    for (sa, sb) in pairs, (a, b, L) in blocks, kind in ("block", "target")
        A = window(sa, a, b, L, kind); B = window(sb, a, b, L, kind)
        (A === nothing || B === nothing) && continue
        A.dim == B.dim || error("dimension differs $sa $sb $a $b $L")
        A.basis_sha == B.basis_sha == BASIS_SHA || error("basis differs $sa $sb $a $b $L $kind")
        U = A.V' * B.V
        Ga = A.V' * A.V; Gb = B.V' * B.V
        ea = norm(Ga - I); eb = norm(Gb - I)
        key = "$(sa)__$(sb)__s$(a)_s$(b)_L$(L)_$kind"
        open(io -> write(io, U), joinpath(OUT, "overlaps", key * ".f64"), "w")
        open(io -> (write(io, Ga); write(io, Gb)), joinpath(OUT, "overlaps", key * ".gram.f64"), "w")
        push!(rows, (key, sa, sb, a, b, L, kind, length(A.E), length(B.E), A.dim, ea, eb, opnorm(U), A.sha, B.sha, join(repr.(A.E), ';'), join(repr.(B.E), ';'), join(A.C2, ';'), join(B.C2, ';')))
        logp("$key U=$(size(U)) gram_err=($ea,$eb)")
        A = nothing; B = nothing; GC.gc(true)
    end
    Tcc._csv(joinpath(OUT, "overlap_index.csv"), ["key", "sa", "sb", "a", "b", "L", "kind", "na", "nb", "dim", "gram_err_a", "gram_err_b", "opnorm_U", "sha_a", "sha_b", "Ea", "Eb", "C2a", "C2b"], rows)
end

# ---------------------------------------------------------------- direct parity
function stage_parity(settings, blocks, qs)
    maps = Dict(s => first(Tcc.segment_ph_maps(SPACES[s+1], N)) for s in (0, 1))
    plan(a, b, L) = Tcc.comp_parity(compspace(a, b, L), maps[a], maps[b])
    vac = Dict{String,Float64}()
    for s in settings
        S = load_block(s, 0, 0, 0)
        vac[s] = first(first(Tcc.parity_values(plan(0, 0, 0), S.V[:, 1:1])))
        abs(abs(vac[s]) - 1) < 1e-8 || error("vacuum parity not +-1 in $s: $(vac[s])")
    end
    rows = Any[]; qrows = Any[]
    for s in settings, (a, b, L) in blocks, kind in ("block", "target")
        X = window(s, a, b, L, kind)
        X === nothing && continue
        pl = plan(a, b, L)
        PV = Tcc.apply_parity(pl, X.V)
        M = X.V' * PV
        for c in axes(M, 1)
            r = norm(view(PV, :, c) .- M[c, c] .* view(X.V, :, c))
            offdiag = sqrt(max(0.0, sum(abs2, view(M, :, c)) - abs2(M[c, c])))
            push!(rows, (s, "s$(a)_s$(b)_L$L", kind, c, X.E[c], X.C2[c], M[c, c], Tcc.physical_parity(M[c, c], vac[s], L), r, offdiag))
        end
        key = "$(s)__s$(a)_s$(b)_L$(L)_$kind"
        open(io -> write(io, M), joinpath(OUT, "parity", key * ".f64"), "w")
        if kind == "block"
            for q in qs
                (q.setting == s && (q.a, q.b, q.L) == (a, b, L)) || continue
                pq = dot(q.coeffs, M[q.ids, q.ids] * q.coeffs)
                push!(qrows, (q.label, q.role, s, q.block, q.P, pq, Tcc.physical_parity(pq, vac[s], L), pq * vac[s] * (isodd(L) ? -1 : 1)))
            end
        end
        logp("$key parity max_residual=$(maximum(norm(view(PV, :, c) .- M[c, c] .* view(X.V, :, c)) for c in axes(M, 1)))")
        X = nothing; PV = nothing; GC.gc(true)
    end
    Tcc._csv(joinpath(OUT, "physical_P_all_windows.csv"), ["setting", "block", "kind", "index", "energy", "C2", "P_raw", "P", "residual", "offdiag_in_window"], rows)
    Tcc._csv(joinpath(OUT, "physical_P_of_q.csv"), ["label", "role", "setting", "block", "P_locked", "P_raw_q", "P_rounded", "P_phys_expect"], qrows)
end

function run_stage(f, name)
    t0 = time()
    try
        f(); stamp("STAGE_$(name)_OK"); logp("STAGE_OK $name seconds=$(round(time()-t0,digits=1))"); true
    catch err
        open(io -> (showerror(io, err, catch_backtrace()); println(io)), joinpath(OUT, "STAGE_$(name)_FAILED"), "w")
        logp("STAGE_FAILED $name $(sprint(showerror, err))"); false
    end
end

allq = read_q()
qs = MODE == "smoke" ? [q for q in allq if q.setting in ("S0", "OLD_FULL") && q.block == "s1_s1_L1"] : allq
pairs = MODE == "smoke" ? [("OLD_FULL", "S0"), ("S0", "T2")] : U_PAIRS
ublocks = MODE == "smoke" ? [(1, 1, 1)] : U_BLOCKS
psets = MODE == "smoke" ? ["S0"] : NEW_SETTINGS
pblocks = MODE == "smoke" ? [(1, 1, 1), (0, 1, 1)] : U_BLOCKS
ok = [run_stage(() -> stage_coherent(qs), "coherent"), run_stage(() -> stage_overlaps(pairs, ublocks), "overlaps"), run_stage(() -> stage_parity(psets, pblocks, qs), "parity")]
all(ok) || error("N10_FOLLOWUP_INCOMPLETE stages=$ok")
stamp("N10_FOLLOWUP_DONE")
logp("N10_FOLLOWUP_DONE mode=$MODE")
