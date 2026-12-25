# stfig5_runner.jl -- fixed-(N, g) energies for the S/T/J + Fig.5 supplement (merged_compute_plan_20261025_v2), Tcc code_v027.
# st_runner.jl (S/T/J) extended to every reduced sector of the merged plan; one point bundle per (N, g), shared
# g-independent construction per N.  No tuning, no KK/OPE.
#
#   julia --project=$TCC_PROJECT --threads=T stfig5_runner_v3.jl N PLAN1.tsv=OUT1 [PLAN2.tsv=OUT2 ...]
#
# v3 over v2 (2026-10-26, Table V spectrum-only supplement): sector codes L0m (phi), L1p (dT) and B2 (dJ, new block
# s0_s1_L2); the s=1 segment space is kept whenever B, BC or B2 is requested; STF_ORDER=plan processes points in plan
# order (default: increasing g).  Everything else is v2.
#   L0m  s0_s0_L0 X=-1 : phi  (C2=2, P=-1)
#   L1p  s0_s0_L1 X=+1 : dT   (C2=5, P=+1)     (shares the L1 construction with L1m)
#   B2   s0_s1_L2      : dJ   (C2=3, P=+1)
#
# v2 over v1 (2026-10-25, parallel scheme v2): several plan/output pairs processed in order (blocks of all plans are
# built once); optional SHA-verified segment checkpoint; optional shared work queue; s=1 segment space released
# when no plan needs block B.  Physics, targets, gates and seeds are those of v1.
# Environment:
#   STF_SEGCKPT  production segment_spaces.ckpt directory (load_segment_spaces, SHA verified); empty = build
#   STF_CLAIM    claim directory: a point is computed only by the process whose mkdir(CLAIM/<outname>_<g bits>)
#                succeeds (atomic on NFS); points claimed by others are skipped.  Empty = no queue (v1 behaviour)
#   STF_TAG      suffix of results_<TAG>.csv / run_<TAG>.toml (default SLURM_JOB_ID, else "local")
#
# PLAN.tsv columns: N  point_id  g_decimal  g_hex  sectors   (rows of other N are ignored)
# sector codes (comma separated):
#   A    s0_s0_L0 X=+1 : E0, S (next C2=0, P=+1), T (C2=5, P=+1)
#   A0   s0_s0_L0 X=+1 : E0 only -- auxiliary vacuum reference for the physical parity, not a new target
#   B    s0_s1_L1      : J (C2=3, P=+1)          BC  as B plus curlJ (C2=3, P=-1)
#   L1m  s0_s0_L1 X=-1 : dphi (C2=2, P=-1)
#   L2p  s0_s0_L2 X=+1 : stress (C2=0, P=+1)     L2m  s0_s0_L2 X=-1 : ddphi (C2=2, P=-1)   (one L2 construction)
# Every point solves A or A0 first: P_phys = P_seg * P_seg(vac) * (-1)^L (src/parity.jl), vac = E0 state at this g.
# Every target is the lowest state of its (C2, P_phys) label (S: above E0); the lowest state of the same C2 and either
# parity is recorded as *_anyP.  No primary/descendant identity is asserted.
# Window: lowest k states per sector (k ladder below), enlarged until every target is found, all states up to the
# last target cluster have resolved integer C2 and pure parity (res <= 1e-6), every target cluster is complete and
# the eigensolver converged that far.  H-degenerate clusters (relative gap < 1e-9): C2 then P diagonalised inside
# the cluster; a target with (C2, P) multiplicity > 1 is flagged (energy unaffected, vector not unique).
# Outputs (never overwritten): OUT/points/<bitstring g>/result.ckpt (target vectors, all windows),
# OUT/results_<TAG>.csv, OUT/run_<TAG>.toml (with a queue: only the points this process computed).
const B = "/nfs/work/researcher/Tcc_v0.0.1_20261011"
include(joinpath(B, "code_v027", "v027", "Tcc_v0.0.1", "src", "Tcc.jl"))
using .Tcc
using .Tcc: lowest, _atomic_save, _checked_load
using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Serialization, SHA, Printf, TOML, Dates

N = parse(Int, ARGS[1])
const CODES = ("A", "A0", "B", "BC", "L1m", "L2p", "L2m", "L0m", "L1p", "B2")
function read_plan(planfile)
    plan = NamedTuple[]
    for (ln, line) in enumerate(eachline(planfile))
        (ln == 1 || isempty(strip(line))) && continue
        f = split(line, '\t'); parse(Int, f[1]) == N || continue
        push!(plan, (point_id=String(f[2]), g_decimal=String(f[3]), g=parse(Float64, f[4]), sectors=String.(split(f[5], ","))))
    end
    isempty(plan) && error("no plan rows for N=$N in $planfile")
    for p in plan
        all(in(CODES), p.sectors) || error("unknown sector code at $(p.point_id): $(p.sectors)")
        count(in(("A", "A0")), p.sectors) == 1 || error("$(p.point_id): exactly one of A / A0 required")
        count(in(("B", "BC")), p.sectors) <= 1 || error("$(p.point_id): B and BC are exclusive")
    end
    length(unique(p.g for p in plan)) == length(plan) || error("duplicate g in $planfile for N=$N")
    plan
end
specs = map(ARGS[2:end]) do a
    pf, o = split(a, '='; limit=2)
    (planfile=String(pf), out=String(o), plan=read_plan(pf))
end
isempty(specs) && error("usage: stfig5_runner_v3.jl N PLAN.tsv=OUT [PLAN.tsv=OUT ...]")
order_plan = get(ENV, "STF_ORDER", "g") == "plan"
length(unique(s.out for s in specs)) == length(specs) || error("output roots must differ between plans")
need = union((p.sectors for s in specs for p in s.plan)...)
segckpt = get(ENV, "STF_SEGCKPT", ""); claimdir = get(ENV, "STF_CLAIM", "")
tag = get(ENV, "STF_TAG", get(ENV, "SLURM_JOB_ID", "local"))
act = Threads.nthreads(); foreach(s -> mkpath(s.out), specs); isempty(claimdir) || mkpath(claimdir)
vsha(v) = bytes2hex(sha256(reinterpret(UInt8, collect(v))))
ghex(g) = @sprintf("%a", g)
println("STF_START ", now(), " N=$N threads=$act tcc=", TCC_VERSION, " host=", gethostname(), " tag=$tag",
        " plans=", [(basename(s.planfile), s.out, length(s.plan)) for s in specs], " sectors=", sort(collect(need)),
        " segckpt=", isempty(segckpt) ? "build" : segckpt, " claim=", isempty(claimdir) ? "none" : claimdir)

# ---- g-independent setup: only the blocks this N needs -------------------------------------------------------
"""Ordering fingerprint from plain arrays only (fig3 v3 definition for s0_s0 blocks, segment spaces in order)."""
function basis_fp(cp, sps)
    ctx = SHA.SHA2_256_CTX()
    for sp in sps; SHA.update!(ctx, reinterpret(UInt8, Int64.(vec(sp.sec)))); end
    for a in (cp.idsec, reduce(vcat, cp.ptr_st)); SHA.update!(ctx, reinterpret(UInt8, Int64.(vec(a)))); end
    for sp in sps, m in sp.sts; SHA.update!(ctx, reinterpret(UInt8, vec(Float64.(real.(Matrix(m)))))); end
    bytes2hex(SHA.digest!(ctx))
end

blocks = Dict{String,Any}(); sectors = Dict{String,Any}()
t_setup = @elapsed begin
    if isempty(segckpt)
        spaces = build_segment_spaces(N); seg_source = "build_segment_spaces($N)"
    else
        sl = load_segment_spaces(segckpt); spaces = sl.spaces; seg_source = "$segckpt sha=$(sl.sha) mode=$(sl.sha_mode)"; sl = nothing
    end
    needB = any(in(("B", "BC", "B2")), need)
    sp0 = spaces[1]; sp1 = needB ? spaces[2] : nothing; spaces = nothing; GC.gc()   # s=1 kept only for blocks B / B2
    tpl = hamiltonian_template(N)
    lib = SegLibrary(builder=:tiled, tile_width=64, workers=act, opmat_threads=min(8, act))
    maps0, ph0 = segment_ph_maps(sp0, N); maps1, ph1 = needB ? segment_ph_maps(sp1, N) : (nothing, 0.0)
    function build_block(name, ss, L, mA, mB)
        sH, fH = segops_shared!(lib, ss, tpl.template); sC, fC = segops_shared!(lib, ss, tpl.c2)
        cp = BuildCompSpace(ss, [2N, 0, 0], 2L)
        H = BuildCompOperator(cp, tpl.template, sH; num_th=act)
        C = absorb!(BuildCompOperator(cp, tpl.c2, sC; num_th=act), fC)
        (name=name, L=L, cp=cp, H=H, C=C, fH=fH, plan=comp_parity(cp, mA, mB),
         sha=basis_fp(cp, ss[1] === ss[2] ? [ss[1]] : ss), xmap=ss[1] === ss[2] ? exchange_map(cp) : nothing)
    end
    xsec(b, x) = ExchangeSector(b.xmap[1], b.xmap[2], x)
    # sector = (block, exchange sector or nothing, seed, k ladder)
    blocks["s0_s0_L0"] = build_block("s0_s0_L0", [sp0, sp0], 0, maps0, maps0)
    sectors["A"] = (blk="s0_s0_L0", X=xsec(blocks["s0_s0_L0"], 1), Xv=1, seed=7401 + N, ks=[16, 32, 64, 128])
    sectors["A0"] = (blk="s0_s0_L0", X=sectors["A"].X, Xv=1, seed=7401 + N, ks=[8, 16, 32, 64])
    sectors["L0m"] = (blk="s0_s0_L0", X=xsec(blocks["s0_s0_L0"], -1), Xv=-1, seed=7406 + N, ks=[8, 16, 32, 64, 128])
    if any(in(("B", "BC")), need)
        blocks["s0_s1_L1"] = build_block("s0_s1_L1", [sp0, sp1], 1, maps0, maps1)
        sectors["B"] = (blk="s0_s1_L1", X=nothing, Xv=0, seed=7402 + N, ks=[8, 16, 32, 64])
        sectors["BC"] = (blk="s0_s1_L1", X=nothing, Xv=0, seed=7402 + N, ks=[8, 16, 32, 64, 128])
    end
    if "B2" in need
        blocks["s0_s1_L2"] = build_block("s0_s1_L2", [sp0, sp1], 2, maps0, maps1)
        sectors["B2"] = (blk="s0_s1_L2", X=nothing, Xv=0, seed=7408 + N, ks=[8, 16, 32, 64, 128])
    end
    if any(in(("L1m", "L1p")), need)
        blocks["s0_s0_L1"] = build_block("s0_s0_L1", [sp0, sp0], 1, maps0, maps0)
        sectors["L1m"] = (blk="s0_s0_L1", X=xsec(blocks["s0_s0_L1"], -1), Xv=-1, seed=7403 + N, ks=[16, 32, 64, 128])
        sectors["L1p"] = (blk="s0_s0_L1", X=xsec(blocks["s0_s0_L1"], 1), Xv=1, seed=7407 + N, ks=[16, 32, 64, 128])
    end
    if any(in(("L2p", "L2m")), need)
        blocks["s0_s0_L2"] = build_block("s0_s0_L2", [sp0, sp0], 2, maps0, maps0)
        sectors["L2p"] = (blk="s0_s0_L2", X=xsec(blocks["s0_s0_L2"], 1), Xv=1, seed=7404 + N, ks=[16, 32, 64, 128])
        sectors["L2m"] = (blk="s0_s0_L2", X=xsec(blocks["s0_s0_L2"], -1), Xv=-1, seed=7405 + N, ks=[16, 32, 64, 128])
    end
end
sdim(s) = (x = sectors[s].X; x === nothing ? blocks[sectors[s].blk].cp.dim : length(x))
println(@sprintf("STF_SETUP %s ph_worst=%.2e wall_s=%.1f", join(["$s:dim=$(sdim(s))" for s in sort(collect(keys(sectors)))], " "),
                 max(ph0, ph1), t_setup))
for (k, b) in blocks; println("STF_BASIS $k sha=$(b.sha)"); end

# ---- targets ---------------------------------------------------------------------------------------------
const TGT = (E0=(c2=0.0, P=0, after=:none), S=(c2=0.0, P=1, after=:E0), T=(c2=5.0, P=1, after=:none),
             J=(c2=3.0, P=1, after=:none), curlJ=(c2=3.0, P=-1, after=:none), dphi=(c2=2.0, P=-1, after=:none),
             stress=(c2=0.0, P=1, after=:none), ddphi=(c2=2.0, P=-1, after=:none),
             phi=(c2=2.0, P=-1, after=:none), dT=(c2=5.0, P=1, after=:none), dJ=(c2=3.0, P=1, after=:none))
const SECTOR_TARGETS = Dict("A" => (:E0, :S, :T), "A0" => (:E0,), "B" => (:J,), "BC" => (:J, :curlJ),
                            "L1m" => (:dphi,), "L2p" => (:stress,), "L2m" => (:ddphi,),
                            "L0m" => (:phi,), "L1p" => (:dT,), "B2" => (:dJ,))
const ALLT = (:E0, :S, :T, :J, :curlJ, :dphi, :stress, :ddphi, :phi, :dT, :dJ)
const DEGTOL = 1e-9     # relative energy gap below which window states form one H-degenerate cluster

"""Inside every H-degenerate cluster diagonalise C2, then P inside equal-C2 groups (v3 rule, block operators)."""
function resolve_clusters!(E, W, C, pplan)
    n = length(E); clusters = UnitRange{Int}[]; i = 1
    while i <= n
        j = i
        while j < n && E[j+1] - E[i] <= DEGTOL * max(1.0, abs(E[i])); j += 1; end
        push!(clusters, i:j); i = j + 1
    end
    for cl in clusters
        length(cl) == 1 && continue
        Wc = W[:, cl]; CW = zeros(size(Wc)); act_block!(CW, C, Wc; workers=act)
        M = Wc' * CW; lam, U = eigen(Symmetric((M + M') / 2)); Wc = Wc * U
        Pm = Wc' * apply_parity(pplan, Wc)
        for c in unique(round.(lam; digits=5))
            grp = findall(x -> abs(x - c) < 1e-4, lam); length(grp) == 1 && continue
            _, Up = eigen(Symmetric((Pm[grp, grp] + Pm[grp, grp]') / 2)); Wc[:, grp] = Wc[:, grp] * Up
        end
        W[:, cl] = Wc
    end
    clusters
end

isc2(c2, rc, i, c) = abs(c2[i] - c) <= 1e-6 && rc[i] <= 1e-6
nz(x) = x === nothing ? 0 : x

"""Indices of the requested targets and their *_anyP diagnostics (0 = not in the window)."""
function pick(tg, c2, rc, pp)
    idx = Dict{Symbol,Int}()
    for t in tg
        d = TGT[t]; lo = d.after === :none ? 0 : get(idx, d.after, 0)
        d.after !== :none && lo == 0 && (idx[t] = 0; idx[Symbol(t, :_anyP)] = 0; continue)
        idx[t] = nz(findfirst(i -> i > lo && isc2(c2, rc, i, d.c2) && (d.P == 0 || pp[i] == d.P), eachindex(c2)))
        idx[Symbol(t, :_anyP)] = nz(findfirst(i -> i > lo && isc2(c2, rc, i, d.c2), eachindex(c2)))
    end
    idx
end

"""Lowest window of sector `s` covering its targets (see header); vacraw = nothing on A / A0."""
function window(s, vacraw)
    sec = sectors[s]; b = blocks[sec.blk]; tg = SECTOR_TARGETS[s]; X = sec.X
    n = X === nothing ? b.cp.dim : length(X)
    f = X === nothing ? (v -> *(b.H, v; num_th=act)) : reduced_action(b.H, X; num_th=act)
    for k in unique(min.(sec.ks, n))
        E, V, info = lowest(f, n, k, sec.seed; tol=1e-11)
        W = reduce(hcat, [X === nothing ? v : sector_expand!(zeros(b.cp.dim), X, v) for v in V])
        clusters = resolve_clusters!(E, W, b.C, b.plan)
        rh = post_h(b.H, W, E; workers=act); c2, rc = post_c(b.C, W; workers=act)
        (maximum(rh) <= 1e-8 && norm(W' * W - I) <= 1e-8) || error("H residual / orthogonality gate failed ($s, k=$k)")
        ps, pr = parity_values(b.plan, W)
        vr = vacraw
        if vr === nothing
            i0 = findfirst(i -> isc2(c2, rc, i, 0.0), eachindex(E)); i0 === nothing && continue
            pr[i0] <= 1e-6 || error("vacuum not a parity eigenstate ($(pr[i0]))")
            vr = ps[i0]
        end
        pp = [pr[i] <= 1e-6 ? physical_parity(ps[i], vr, b.L) : 0 for i in eachindex(E)]
        idx = pick(tg, c2, rc, pp)
        all(t -> idx[t] > 0, tg) || continue
        clof(j) = clusters[findfirst(c -> j in c, clusters)]
        top = maximum(last(clof(idx[t])) for t in tg)
        all(i -> rc[i] <= 1e-6 && abs(c2[i] - round(c2[i])) <= 1e-6 && pr[i] <= 1e-6, 1:top) ||
            error("unresolved C2 or parity at or below the targets ($s, k=$k)")
        (top < length(E) || length(E) == n) || continue          # every target cluster must be complete
        info.converged >= top || continue
        mult = Dict(t => (j = idx[t]; count(i -> abs(c2[i] - c2[j]) <= 1e-6 && pp[i] == pp[j], clof(j))) for t in tg)
        csize = Dict(t => length(clof(idx[t])) for t in tg)
        return (sector=s, E=E, c2=c2, rc=rc, rh=rh, ps=ps, pr=pr, pp=pp, idx=idx, mult=mult, csize=csize, vacraw=vr,
                k=k, returned=length(E), converged=info.converged, top=top, n=n, tg=tg,
                vec=Dict(t => W[:, idx[t]] for t in tg))
    end
    error("targets $(tg) not covered in the lowest $(min(last(sec.ks), n)) states of $s")
end

# ---- fixed CSV schema ------------------------------------------------------------------------------------
const SECCOLS = ("A", "B", "L1m", "L2p", "L2m", "L0m", "L1p", "B2")   # A0 is reported in the A columns, BC in the B columns
secslot(s) = s == "A0" ? "A" : s == "BC" ? "B" : s
function make_row(p, ws, tsec)
    r = Pair{String,Any}["N" => N, "Ne" => 2N, "point_id" => p.point_id, "g_decimal" => p.g_decimal, "g" => p.g,
                         "g_hex" => ghex(p.g), "g_bits" => bitstring(p.g), "sectors" => join(p.sectors, ";")]
    found = Dict{Symbol,Any}(); for w in ws, t in w.tg; found[t] = w; end
    aux = "A0" in p.sectors
    E(t) = haskey(found, t) ? found[t].E[found[t].idx[t]] : NaN
    for t in ALLT
        w = get(found, t, nothing); j = w === nothing ? 0 : w.idx[t]; ja = w === nothing ? 0 : w.idx[Symbol(t, :_anyP)]
        push!(r, "E_$t" => E(t), "idx_$t" => j, "C2_$t" => j > 0 ? w.c2[j] : NaN, "P_$t" => j > 0 ? w.pp[j] : 0,
              "Hres_$t" => j > 0 ? w.rh[j] : NaN, "C2res_$t" => j > 0 ? w.rc[j] : NaN, "Pres_$t" => j > 0 ? w.pr[j] : NaN,
              "mult_$t" => j > 0 ? w.mult[t] : 0, "cluster_$t" => j > 0 ? w.csize[t] : 0,
              "anyP_idx_$t" => ja, "anyP_E_$t" => ja > 0 ? w.E[ja] : NaN, "anyP_P_$t" => ja > 0 ? w.pp[ja] : 0)
    end
    e0, ej = E(:E0), E(:J)
    for t in (:S, :T, :curlJ, :dphi, :stress, :ddphi, :phi, :dT, :dJ)
        push!(r, "Delta_$t" => isnan(ej) ? NaN : 2 * (E(t) - e0) / (ej - e0))
    end
    push!(r, "E0_role" => aux ? "auxiliary_vacuum_reference" : "target")
    for c in SECCOLS
        w = findfirst(x -> secslot(x.sector) == c, ws); w = w === nothing ? nothing : ws[w]
        push!(r, "$(c)_code" => w === nothing ? "" : w.sector, "$(c)_dim" => w === nothing ? 0 : w.n,
              "$(c)_k" => w === nothing ? 0 : w.k, "$(c)_returned" => w === nothing ? 0 : w.returned,
              "$(c)_converged" => w === nothing ? 0 : w.converged, "$(c)_top" => w === nothing ? 0 : w.top,
              "$(c)_window_top_E" => w === nothing ? NaN : w.E[end], "$(c)_wall_s" => get(tsec, c, NaN))
    end
    degen = join([string(t) for w in ws for t in w.tg if w.mult[t] > 1], ";")
    hmax = maximum(w.rh[w.idx[t]] for w in ws for t in w.tg); pmax = maximum(w.pr[w.idx[t]] for w in ws for t in w.tg)
    ok = hmax <= 1e-8 && pmax <= 1e-8 && (isnan(ej) || ej > e0)
    push!(r, "vac_Pseg" => ws[1].vacraw, "degenerate_targets" => degen, "Hres_max" => hmax, "Pres_max" => pmax)
    for k in ("s0_s0_L0", "s0_s0_L1", "s0_s0_L2", "s0_s1_L1", "s0_s1_L2"); push!(r, "basis_sha_$k" => haskey(blocks, k) ? blocks[k].sha : ""); end
    push!(r, "source_commit" => get(ENV, "TCC_GIT_COMMIT", ""), "segment_source" => seg_source, "host" => gethostname(),
          "tag" => tag, "maxrss_gib" => Sys.maxrss() / 2^30, "runner" => "stfig5_v3", "status" => ok ? "ok" : "check")
    r
end

# ---- points ------------------------------------------------------------------------------------------------
"""Atomic claim of one point (mkdir is atomic on the NFS server); true = this process computes it."""
function claim!(out, p)
    isempty(claimdir) && return true
    d = joinpath(claimdir, basename(rstrip(out, '/')) * "_" * bitstring(p.g))
    try
        mkdir(d)
    catch err
        err isa Base.IOError && ispath(d) && return false
        rethrow()
    end
    write(joinpath(d, "owner.txt"), "tag=$tag host=$(gethostname()) pid=$(getpid()) point=$(p.point_id) t=$(now())\n")
    true
end

allrows = Dict{String,Vector{Any}}(); allfailed = Dict{String,Vector{Any}}()
for spec in specs
out = spec.out; rows = Any[]; failed = Any[]; allrows[out] = rows; allfailed[out] = failed
for p in (order_plan ? spec.plan : sort(spec.plan; by=p -> p.g))
    pdir = joinpath(out, "points", bitstring(p.g)); rp = joinpath(pdir, "result.ckpt")
    if isdir(rp)
        x = _checked_load(rp); x.sectors == p.sectors || error("existing $(rp) has sectors $(x.sectors), plan $(p.sectors)")
        println("STF_SKIP_PRESENT out=$out g=$(p.g)")
        isempty(claimdir) && push!(rows, x.row)
        continue
    end
    if !claim!(out, p)
        println("STF_SKIP_CLAIMED out=$out g=$(p.g)"); continue
    end
    try
        for b in values(blocks); absorb!(set_g!(b.H, tpl, p.g), b.fH); end
        seq = vcat(filter(in(("A", "A0")), p.sectors), filter(s -> !(s in ("A", "A0")), p.sectors))
        ws = Any[]; tsec = Dict{String,Float64}(); vac = nothing
        for s in seq
            t = @elapsed w = window(s, vac)
            vac === nothing && (vac = w.vacraw)
            push!(ws, w); tsec[secslot(s)] = t
        end
        row = make_row(p, ws, tsec); rd = Dict(row)
        win(w) = (E=w.E, C2=w.c2, C2_res=w.rc, H_res=w.rh, P_seg=w.ps, parity_res=w.pr, P_phys=w.pp, k=w.k, idx=w.idx)
        _atomic_save(rp, (row=row, sectors=p.sectors, point_id=p.point_id,
                          vectors=Dict(t => w.vec[t] for w in ws for t in w.tg),
                          vector_sha=Dict(t => vsha(w.vec[t]) for w in ws for t in w.tg),
                          windows=Dict(w.sector => win(w) for w in ws), tcc_version=string(TCC_VERSION),
                          code_commit=get(ENV, "TCC_GIT_COMMIT", ""), julia=string(VERSION)))
        push!(rows, row)
        es = join([@sprintf("%s=%.12f", t, rd["E_$t"]) for t in ALLT if rd["idx_$t"] > 0], " ")
        println("STF_POINT N=$N id=$(p.point_id) g=$(p.g) sectors=$(join(p.sectors, ";")) $es status=$(rd["status"]) ",
                join([@sprintf("%s:k%d/%.1fs", w.sector, w.k, tsec[secslot(w.sector)]) for w in ws], " "),
                @sprintf(" maxrss_gib=%.1f", rd["maxrss_gib"]))
        isempty(rd["degenerate_targets"]) || println("STF_DEGENERATE N=$N g=$(p.g) targets=$(rd["degenerate_targets"])")
    catch err
        msg = sprint(showerror, err); push!(failed, (g=p.g, id=p.point_id, error=first(msg, 400)))
        println("STF_POINT_FAIL N=$N id=$(p.point_id) g=$(p.g) error=", first(replace(msg, '\n' => ' '), 400))
    end
    flush(stdout)
end
end

anyfail = false
for spec in specs
    out = spec.out; rows = allrows[out]; failed = allfailed[out]
    if !isempty(rows)
        ks = first.(first(rows))
        all(r -> first.(r) == ks, rows) || error("inconsistent result columns")
        open(joinpath(out, "results_$tag.csv"), "w") do io
            println(io, join(ks, ","))
            for r in rows; println(io, join([x isa AbstractString ? "\"$x\"" : string(x) for x in last.(r)], ",")); end
        end
    end
    ok = all(r -> Dict(r)["status"] == "ok", rows) && isempty(failed)
    open(io -> TOML.print(io, Dict("N" => N, "threads" => act, "tcc_version" => string(TCC_VERSION), "julia" => string(VERSION),
         "code_commit" => get(ENV, "TCC_GIT_COMMIT", ""), "plan" => abspath(spec.planfile),
         "plan_sha256" => open(io -> bytes2hex(sha256(io)), spec.planfile), "segment_source" => seg_source,
         "claim" => claimdir, "tag" => tag, "host" => gethostname(),
         "basis_sha" => Dict(k => b.sha for (k, b) in blocks), "dims" => Dict(s => sdim(s) for s in keys(sectors)),
         "setup_wall_s" => t_setup, "points_this_process" => length(rows), "all_ok" => ok,
         "failed" => [Dict("g" => f.g, "point_id" => f.id, "error" => f.error) for f in failed], "runner" => "stfig5_v3",
         "finished" => string(now()))), joinpath(out, "run_$tag.toml"), "w")
    println("STF_DONE ", now(), " N=$N out=$out points=", length(rows), " failed=", length(failed), " all_ok=", ok)
    global anyfail |= !isempty(failed)
end
anyfail && exit(2)
