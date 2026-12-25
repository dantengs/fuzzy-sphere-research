# kk_ext_helper.jl -- KK classification of states that exist only as KK *target* windows of a Tcc run (code_v027).
# 2026-10-22.  Purpose: N12b-type spaces ((0,0) L1/L3, (0,1) L0/L2 at N12) whose low-lying eigenstates were
# already solved by the run as target windows, without making them spectrum blocks (no new eigensolve).
#
#   julia --threads=T kk_ext_helper.jl RUN.toml EXT_OUT SOURCES MODE [EDGES]
#     SOURCES : "a,b,li;a,b,li;..."  (source = out/targets/s{a}_s{b}_L{li}.ckpt)
#     MODE    : plan | edges | classify
#     EDGES   : optional "a,b,li,lf;..." subset for MODE=edges (default: all edges of SOURCES)
#
# Everything is written under EXT_OUT (never into the run directory):
#   EXT_OUT/blocks  -> symlink to run/blocks      (read only; needed for the calibration current)
#   EXT_OUT/targets -> symlink to run/targets     (read only)
#   EXT_OUT/kk/edges/s0_s0_L0_to_L1.ckpt -> symlink to the run's calibration edge (if present)
#   EXT_OUT/kk/edges/ext_s{a}_s{b}_L{li}_to_L{lf}.ckpt     edges with a target window as source
#   EXT_OUT/kk/calibration.ckpt                             (Tcc.kk_calibration!, identical rule to the run)
#   EXT_OUT/kk/projections/ext_s{a}_s{b}_L{li}.ckpt, ext_projected_states.csv, ext_channel_coverage.csv
# The edge is Tcc.kk_edge! with the source window taken from targets/ instead of blocks/ (same edge_arrays,
# same C2-preservation gate); classification is Tcc.kk_classify unchanged (frontier guards included).
# v2 (2026-10-23):
#   * memory: the source columns are imaged KKEXT_CHUNK at a time (cfg kk_chunk; default 8 instead of all), and for
#     li == lf the source window is reused as the target (no second copy).  Results are unchanged (column batching).
#   * a target L whose targets/ window is empty (e.g. (0,0) L0 at N12: a spectrum block, never a target request) is
#     taken from the run's block eig window; its frontier is the top block energy (status "block_top_frontier");
#     sources at or above it are excluded by the unchanged kk_classify guard.
#   * one edge per process is recommended (EDGES argument) so that the segment-operator library does not accumulate.
const TCC_SRC = get(ENV, "TCC_SRC", "/nfs/work/researcher/Tcc_v0.0.1_20261011/code_v027/v027/Tcc_v0.0.1/src/Tcc.jl")
include(TCC_SRC)
using .Tcc, TOML, Printf, Dates, LinearAlgebra

@eval Tcc begin
"""Target of an ext edge: the run's target window, else (empty/absent target) the block eig window with frontier = top."""
function ext_target(out, a, b, l; vectors=true)
    T = target_window(out, a, b, l; vectors)
    T !== nothing && return (T, "target_window")
    B = source_window(out, a, b, l; vectors)
    B === nothing && return (nothing, "missing")
    (merge(B, (frontier=maximum(B.E), status="block_top_frontier")), "block_window")
end
"""kk_edge! with a target window of the run as the source (written under ctx.out as ext_<key>)."""
function ext_kk_edge!(ctx::KKContext, a, b, li, lf)
    path = joinpath(ctx.out, "kk", "edges", "ext_s$(a)_s$(b)_L$(li)_to_L$(lf).ckpt")
    S = target_window(ctx.out, a, b, li; vectors=false); T, tkind = ext_target(ctx.out, a, b, lf; vectors=false)
    (S === nothing || T === nothing) && return nothing
    identity = (source_kind="target_window", target_kind=tkind, source_sha=S.sha, target_sha=T.sha, basis_sha=ctx.basis_sha,
                tcc=string(TCC_VERSION), generator=file_digest($(joinpath(dirname(TCC_SRC), "ZhouGenerator.jl"))))
    if isdir(path)
        old = _checked_load(path)
        (old.identity.source_sha, old.identity.target_sha, old.identity.basis_sha) ==
            (identity.source_sha, identity.target_sha, identity.basis_sha) && return old
        error("stale ext edge $path (windows changed); remove it by hand after checking")
    end
    S = target_window(ctx.out, a, b, li)
    T = (li == lf && tkind == "target_window") ? S : first(ext_target(ctx.out, a, b, lf))
    S.basis_sha == T.basis_sha == ctx.basis_sha || error("source/target computed in another segment basis")
    ss = [ctx.space(a), ctx.space(b)]
    cs = BuildCompSpace(ss, [2ctx.N, 0, 0], 2li); ct = BuildCompSpace(ss, [2ctx.N, 0, 0], 2lf)
    cs.dim == S.dim && ct.dim == T.dim || error("source/target basis dimensions differ")
    ch = min(get(ctx.cfg, "kk_chunk", 8), size(S.V, 2))
    SS = _colsha(S); TS = _colsha(T)
    A = edge_arrays(ctx.lib, ss, cs, ct, ctx.terms, 2, S.V, T.V; workers=ctx.workers, chunk=ch)
    Ms, G = A.overlaps, A.image_gram
    mask = [abs(t - s) > 1e-5 for t in T.C2, s in S.C2]
    all(norm(M .* mask) <= 1e-6 * max(1, norm(M)) for M in Ms) || error("Generator changes C2 in $path")
    e = (identity=identity, a=a, b=b, li=li, lf=lf, source_E=S.E, source_C2=S.C2, target_E=T.E, target_C2=T.C2,
         source_dim=S.dim, target_dim=T.dim, overlaps=Ms, image_gram=G, energy_atol=max(1e-8, 10(S.max_h + T.max_h)),
         target_full=T.frontier == Inf, target_frontier=T.frontier, target_status=T.status,
         source_frontier=S.frontier, source_status=S.status,
         source_parity=S.parity, target_parities=sort(unique(T.parity)),
         basis_overlap=li == lf ? T.V' * S.V : zeros(0, 0), source_colsha=SS, target_colsha=TS, reused=nothing)
    _atomic_save(path, e); e
end
end

parse_list(s, n) = [Tuple(parse.(Int, split(strip(x), ','))) for x in split(s, ';'; keepempty=false)] |>
                   (v -> (all(length(t) == n for t in v) || error("bad list $s"); v))
required(li) = li == 0 ? [1] : [li - 1, li, li + 1]

function main(args)
    length(args) >= 4 || error("usage: kk_ext_helper.jl RUN.toml EXT_OUT SOURCES plan|edges|classify [EDGES]")
    conf = TOML.parsefile(args[1]); ext = abspath(args[2]); mode = args[4]
    c = Tcc.pipeline_config(conf); run = c["out"]
    abspath(ext) == abspath(run) && error("EXT_OUT must differ from the run directory")
    sources = parse_list(args[3], 3)
    edges = length(args) >= 5 ? parse_list(args[5], 4) : [(a, b, li, lf) for (a, b, li) in sources for lf in required(li)]
    mkpath(joinpath(ext, "kk", "edges")); mkpath(joinpath(ext, "kk", "projections"))
    for d in ("blocks", "targets")
        p = joinpath(ext, d); ispath(p) || symlink(joinpath(run, d), p)
    end
    for d in ("segment_split",)        # residency pair store, read only
        p = joinpath(ext, d); (ispath(p) || !ispath(joinpath(run, d))) || symlink(joinpath(run, d), p)
    end
    ce = joinpath(run, "kk", "edges", "s0_s0_L0_to_L1.ckpt"); cl = joinpath(ext, "kk", "edges", "s0_s0_L0_to_L1.ckpt")
    (isdir(ce) && !ispath(cl)) && symlink(ce, cl)
    cfg = merge(c, Dict("g" => Tcc.resolved_g(c), "out" => ext, "kk_chunk" => parse(Int, get(ENV, "KKEXT_CHUNK", "8"))))
    println("KKEXT_START ", now(), " tcc=", Tcc.TCC_VERSION, " run=", run, " ext=", ext, " mode=", mode, " threads=", Threads.nthreads())
    # spaces exactly as run_pipeline's spaces!() (on the run directory)
    sp = joinpath(run, "segment_split"); store = nothing; spaces = nothing
    if get(c, "residency", "all") != "all" && isdir(joinpath(sp, "space_2"))
        store = Tcc.SpaceStore(sp); bsha = Tcc._checked_load(joinpath(sp, "bases")).source_sha
    elseif isempty(c["segment_checkpoint"])
        own = joinpath(run, "segment_spaces.ckpt"); spaces = Tcc._checked_load(own).spaces; bsha = Tcc._ckpt_sha(own)
    else
        s = Tcc.load_segment_spaces(c["segment_checkpoint"]); spaces = s.spaces; bsha = s.sha
    end
    getsp = store === nothing ? (s -> spaces[s+1]) : (s -> Tcc.getspace!(store, s))
    println("KKEXT_BASIS sha=", bsha)
    if mode == "plan" || mode == "edges"
        ctx = mode == "edges" ? Tcc.KKContext(cfg, getsp, bsha) : nothing
        lockroot = rstrip(ext, '/') * ".locks"; mkpath(lockroot); cur = nothing; n = 0
        for (a, b, li, lf) in sort(unique(edges))
            key = "ext_s$(a)_s$(b)_L$(li)_to_L$(lf)"; p = joinpath(ext, "kk", "edges", key * ".ckpt")
            S = Tcc.target_window(ext, a, b, li; vectors=false); T, tkind = Tcc.ext_target(ext, a, b, lf; vectors=false)
            if S === nothing || T === nothing
                println("EDGE_SKIP_MISSING $key source=", S !== nothing, " target=", T !== nothing); continue
            end
            isdir(p) && (println("EDGE_SKIP_PRESENT $key"); continue)
            @printf("EDGE_PLAN %s source_dim=%d ns=%d source_status=%s target_dim=%d nt=%d target_status=%s target_kind=%s chunk=%d\n",
                    key, S.dim, length(S.E), S.status, T.dim, length(T.E), T.status, tkind, min(get(cfg, "kk_chunk", 8), length(S.E)))
            mode == "plan" && continue
            lk = joinpath(lockroot, key)
            try; mkdir(lk); catch; println("EDGE_SKIP_LOCKED $key"); continue; end
            try
                if store !== nothing && cur != (a, b)
                    for s in collect(keys(store.live)); s in (a, b) || Tcc.dropspace!(store, ctx.lib, s); end
                end
                cur = (a, b); t0 = time()
                Tcc.ext_kk_edge!(ctx, a, b, li, lf)
                @printf("EDGE_DONE %s wall_s=%.1f maxrss_gib=%.2f\n", key, time() - t0, Sys.maxrss() / 2^30); n += 1
            finally
                rm(lk; recursive=true, force=true)
            end
            flush(stdout)
        end
        println("KKEXT_EDGES_DONE ", now(), " computed=", n)
    elseif mode == "classify"
        ctx = Tcc.KKContext(cfg, getsp, bsha)
        fit = Tcc.kk_calibration!(ctx)
        println("KKEXT_CALIBRATION alpha=", fit.alpha, " E0=", fit.E0, " coefficients=", fit.coefficients)
        thresholds = get(get(c, "kk", Dict()), "thresholds", [0.05, 0.1, 0.25, 0.5])
        states = Any[]; coverage = Any[]
        for (a, b, li) in sources
            S = Tcc.target_window(ext, a, b, li; vectors=false); S === nothing && (println("SOURCE_MISSING $a $b $li"); continue)
            es = Any[]
            for lf in required(li)
                p = joinpath(ext, "kk", "edges", "ext_s$(a)_s$(b)_L$(li)_to_L$(lf).ckpt")
                isdir(p) && push!(es, Tcc._checked_load(p))
            end
            for e in es
                (e.identity.source_sha, e.identity.basis_sha) == (S.sha, bsha) || error("edge identity mismatch for source $a $b $li")
            end
            tc = [(t, Tcc.kk_classify(es, S, li, fit.coefficients; threshold=t)) for t in thresholds]
            x = (a=a, b=b, L=li, source_kind="target_window", source_sha=S.sha, source_frontier=S.frontier, source_status=S.status,
                 source_E=S.E, source_C2=S.C2, calibration=fit, threshold_channels=tc, edge_identities=[e.identity for e in es])
            Tcc._atomic_save(joinpath(ext, "kk", "projections", "ext_s$(a)_s$(b)_L$(li).ckpt"), x)
            for (t, chans) in tc, ch in chans
                types = join(Tcc.so5_types(ch.C2), "|")
                push!(coverage, (a, b, li, ch.C2, t, join(ch.source_ids, ";"), join(ch.excluded_ids, ";"), join(ch.missing_L, ";"), ch.status, types))
                ch.Q === nothing && continue
                for j in axes(ch.Q, 2)
                    push!(states, ("s$(a)_s$(b)", li, ch.C2, j, t, ch.energies[j], fit.alpha * (ch.energies[j] - fit.E0),
                                   dot(ch.Q[:, j], ch.K2 * ch.Q[:, j]), ch.status, types))
                end
            end
            @printf("CLASSIFIED s%d_s%d_L%d states=%d frontier_delta=%.4f edges=%d\n", a, b, li, length(S.E),
                    fit.alpha * (S.frontier - fit.E0), length(es))
        end
        Tcc._csv(joinpath(ext, "kk", "ext_projected_states.csv"), ["pair", "L", "C2", "mode", "threshold", "energy", "delta", "K2", "status", "SO5_irrep_types"], states)
        Tcc._csv(joinpath(ext, "kk", "ext_channel_coverage.csv"), ["sA", "sB", "L", "C2", "threshold", "source_ids", "excluded_ids", "missing_L", "status", "SO5_irrep_types"], coverage)
        println("KKEXT_CLASSIFY_DONE ", now(), " projected_rows=", length(states))
    else
        error("mode must be plan | edges | classify")
    end
end

main(ARGS)
