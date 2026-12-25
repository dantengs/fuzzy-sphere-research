# st_runner.jl -- S / T / J energies at fixed (N, g) for the DeltaS, DeltaT supplement, Tcc code_v027 (2026-10-25).
# Extends fig3_m2_runner_v3.jl: block A = (0,0) L0 in X=+1 (E0, S, T), block B = (0,1) L1 (J), physical parity of
# every window state.  No tuning, no KK/OPE, no X=-1 or L2 solve.
#
#   julia --project=$TCC_PROJECT --threads=T st_runner.jl N OUT g1,g2,...
#
# g items are decimal or hex floats, optionally "label=hexfloat" (label kept as g_decimal).
# Physical parity P_phys = P_seg * P_seg(vac) * (-1)^L (src/parity.jl), vac = E0 state of block A at the same g.
#   E0 = lowest C2=0 of block A;  S = next C2=0 with P_phys=+1;  T = lowest C2=5 with P_phys=+1;
#   J  = lowest C2=3 of block B with P_phys=+1.  The lowest same-C2 state of either parity is recorded as well.
# Window: lowest k states, k = 16,32,64,128 (block B 8,16,32,64), enlarged until every target is found, all states
# up to the last target cluster have resolved integer C2 (res <= 1e-6) and pure parity (res <= 1e-6), every target
# cluster is complete and the eigensolver converged that far.  H-degenerate clusters (relative gap < 1e-9): C2,
# then P diagonalised inside the cluster (as v3); no continuity step -- a target whose (C2,P) multiplicity is > 1
# is flagged (its energy is unaffected, its vector is not unique).
# Outputs (never overwritten): OUT/points/<bitstring g>/result.ckpt (target vectors, both windows, metadata),
# OUT/results.csv, OUT/run.toml.
const B = "/nfs/work/researcher/Tcc_v0.0.1_20261011"
include(joinpath(B, "code_v027", "v027", "Tcc_v0.0.1", "src", "Tcc.jl"))
using .Tcc
using .Tcc: lowest, _atomic_save, _checked_load
using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Serialization, SHA, Printf, TOML, Dates

N = parse(Int, ARGS[1]); out = ARGS[2]
items = split(ARGS[3], ","; keepempty=false)
glabel = Dict{Float64,String}()
gs = map(items) do it
    lab, val = occursin('=', it) ? split(it, '='; limit=2) : (it, it)
    g = parse(Float64, val); glabel[g] = String(lab); g
end
act = Threads.nthreads(); mkpath(out)
vsha(v) = bytes2hex(sha256(reinterpret(UInt8, collect(v))))
ghex(g) = @sprintf("%a", g)
println("ST_START ", now(), " N=$N threads=$act tcc=", TCC_VERSION, " g=", gs)

# ---- g-independent setup ---------------------------------------------------------------------------------
"""Ordering fingerprint from plain arrays only (fig3 v3 definition for block A, segment spaces appended in order)."""
function basis_fp(cp, sps)
    ctx = SHA.SHA2_256_CTX()
    for sp in sps; SHA.update!(ctx, reinterpret(UInt8, Int64.(vec(sp.sec)))); end
    for a in (cp.idsec, reduce(vcat, cp.ptr_st)); SHA.update!(ctx, reinterpret(UInt8, Int64.(vec(a)))); end
    for sp in sps, m in sp.sts; SHA.update!(ctx, reinterpret(UInt8, vec(Float64.(real.(Matrix(m)))))); end
    bytes2hex(SHA.digest!(ctx))
end

t_setup = @elapsed begin
    spaces = build_segment_spaces(N); seg_source = "build_segment_spaces($N)"
    sp0, sp1 = spaces[1], spaces[2]; spaces = nothing; GC.gc()
    tpl = hamiltonian_template(N)
    lib = SegLibrary(builder=:tiled, tile_width=64, workers=act, opmat_threads=min(8, act))
    maps0, ph0 = segment_ph_maps(sp0, N); maps1, ph1 = segment_ph_maps(sp1, N)
    function build_block(name, ss, L, mA, mB, useX)
        sH, fH = segops_shared!(lib, ss, tpl.template); sC, fC = segops_shared!(lib, ss, tpl.c2)
        cp = BuildCompSpace(ss, [2N, 0, 0], 2L)
        H = BuildCompOperator(cp, tpl.template, sH; num_th=act)
        C = absorb!(BuildCompOperator(cp, tpl.c2, sC; num_th=act), fC)
        X = useX ? (p = exchange_map(cp); ExchangeSector(p[1], p[2], 1)) : nothing
        (name=name, L=L, cp=cp, H=H, C=C, fH=fH, X=X, plan=comp_parity(cp, mA, mB),
         n=X === nothing ? cp.dim : length(X))
    end
    BA = build_block("s0_s0_L0_X+", [sp0, sp0], 0, maps0, maps0, true)
    BB = build_block("s0_s1_L1", [sp0, sp1], 1, maps0, maps1, false)
    shaA = basis_fp(BA.cp, [sp0]); shaB = basis_fp(BB.cp, [sp0, sp1])
end
println(@sprintf("ST_SETUP dimA=%d dimA_X+=%d dimB=%d basisA=%s basisB=%s ph_worst=%.2e wall_s=%.1f", BA.cp.dim, BA.n,
                 BB.n, shaA[1:16], shaB[1:16], max(ph0, ph1), t_setup))

const DEGTOL = 1e-9     # relative energy gap below which window states form one H-degenerate cluster

"""Inside every H-degenerate cluster diagonalise C2, then P inside equal-C2 groups (v3 rule, block operators)."""
function resolve_clusters!(E, W, C, plan)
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
        Pm = Wc' * apply_parity(plan, Wc)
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

pickA(c2, rc, pp) = begin
    e0 = nz(findfirst(i -> isc2(c2, rc, i, 0.0), eachindex(c2)))
    Dict("E0" => e0,
         "S" => e0 == 0 ? 0 : nz(findfirst(i -> i > e0 && isc2(c2, rc, i, 0.0) && pp[i] == 1, eachindex(c2))),
         "S_anyP" => e0 == 0 ? 0 : nz(findfirst(i -> i > e0 && isc2(c2, rc, i, 0.0), eachindex(c2))),
         "T" => nz(findfirst(i -> isc2(c2, rc, i, 5.0) && pp[i] == 1, eachindex(c2))),
         "T_anyP" => nz(findfirst(i -> isc2(c2, rc, i, 5.0), eachindex(c2))))
end
pickB(c2, rc, pp) = Dict("J" => nz(findfirst(i -> isc2(c2, rc, i, 3.0) && pp[i] == 1, eachindex(c2))),
                         "J_anyP" => nz(findfirst(i -> isc2(c2, rc, i, 3.0), eachindex(c2))))

"""Lowest window of block `b` that covers the required targets (see header); vacraw = nothing on block A."""
function window(b, seed, ks, vacraw, pick, required)
    f = b.X === nothing ? (v -> *(b.H, v; num_th=act)) : reduced_action(b.H, b.X; num_th=act)
    for k in unique(min.(ks, b.n))
        E, V, info = lowest(f, b.n, k, seed; tol=1e-11)
        W = reduce(hcat, [b.X === nothing ? v : sector_expand!(zeros(b.cp.dim), b.X, v) for v in V])
        clusters = resolve_clusters!(E, W, b.C, b.plan)
        rh = post_h(b.H, W, E; workers=act); c2, rc = post_c(b.C, W; workers=act)
        (maximum(rh) <= 1e-8 && norm(W' * W - I) <= 1e-8) || error("H residual / orthogonality gate failed ($(b.name), k=$k)")
        ps, pr = parity_values(b.plan, W)
        vr = vacraw
        if vr === nothing
            i0 = findfirst(i -> isc2(c2, rc, i, 0.0), eachindex(E)); i0 === nothing && continue
            pr[i0] <= 1e-6 || error("vacuum not a parity eigenstate ($(pr[i0]))")
            vr = ps[i0]
        end
        pp = [pr[i] <= 1e-6 ? physical_parity(ps[i], vr, b.L) : 0 for i in eachindex(E)]
        idx = pick(c2, rc, pp)
        all(t -> idx[t] > 0, required) || continue
        clof(j) = clusters[findfirst(c -> j in c, clusters)]
        top = maximum(last(clof(idx[t])) for t in required)
        all(i -> rc[i] <= 1e-6 && abs(c2[i] - round(c2[i])) <= 1e-6 && pr[i] <= 1e-6, 1:top) ||
            error("unresolved C2 or parity at or below the targets ($(b.name), k=$k)")
        (top < length(E) || length(E) == b.n) || continue          # every target cluster must be complete
        info.converged >= top || continue
        mult = Dict(t => (j = idx[t]; count(i -> abs(c2[i] - c2[j]) <= 1e-6 && pp[i] == pp[j], clof(j))) for t in keys(idx) if idx[t] > 0)
        csize = Dict(t => length(clof(idx[t])) for t in keys(idx) if idx[t] > 0)
        return (E=E, c2=c2, rc=rc, rh=rh, ps=ps, pr=pr, pp=pp, idx=idx, mult=mult, csize=csize, vacraw=vr, k=k,
                returned=length(E), converged=info.converged, top=top, n=b.n,
                vec=Dict(t => W[:, idx[t]] for t in required))
    end
    error("targets $(required) not covered in the lowest $(min(last(ks), b.n)) states of $(b.name)")
end

rows = Any[]; failed = Any[]
for g in sort(unique(gs))
    pdir = joinpath(out, "points", bitstring(g)); rp = joinpath(pdir, "result.ckpt")
    if isdir(rp)
        println("ST_SKIP_PRESENT g=$g"); push!(rows, _checked_load(rp).row); continue
    end
    try
    absorb!(set_g!(BA.H, tpl, g), BA.fH); absorb!(set_g!(BB.H, tpl, g), BB.fH)
    tA = @elapsed wa = window(BA, 7401 + N, [16, 32, 64, 128], nothing, pickA, ("E0", "S", "T"))
    tB = @elapsed wb = window(BB, 7402 + N, [8, 16, 32, 64], wa.vacraw, pickB, ("J",))
    e(w, t) = w.E[w.idx[t]]
    E0, ES, ET, EJ = e(wa, "E0"), e(wa, "S"), e(wa, "T"), e(wb, "J")
    dS = 2 * (ES - E0) / (EJ - E0); dT = 2 * (ET - E0) / (EJ - E0)
    getp(w, t) = w.idx[t] > 0 ? w.pp[w.idx[t]] : 0
    gete(w, t) = w.idx[t] > 0 ? e(w, t) : NaN
    degen = join([t for (w, ts) in ((wa, ("E0", "S", "T")), (wb, ("J",))) for t in ts if w.mult[t] > 1], ";")
    tgt = [(wa, "E0"), (wa, "S"), (wa, "T"), (wb, "J")]
    status = EJ > E0 && maximum(w.rh[w.idx[t]] for (w, t) in tgt) <= 1e-8 &&
             maximum(w.pr[w.idx[t]] for (w, t) in tgt) <= 1e-8 ? "ok" : "check"
    row = (N=N, Ne=2N, g_decimal=get(glabel, g, string(g)), g=g, g_hex=ghex(g), g_bits=bitstring(g),
           E0=E0, ES=ES, ET=ET, EJ=EJ, DeltaS=dS, DeltaT=dT,
           S_index=wa.idx["S"], T_index=wa.idx["T"], J_index=wb.idx["J"], E0_index=wa.idx["E0"],
           S_P_phys=getp(wa, "S"), T_P_phys=getp(wa, "T"), J_P_phys=getp(wb, "J"),
           S_anyP_index=wa.idx["S_anyP"], S_anyP_E=gete(wa, "S_anyP"), S_anyP_P_phys=getp(wa, "S_anyP"),
           T_anyP_index=wa.idx["T_anyP"], T_anyP_E=gete(wa, "T_anyP"), T_anyP_P_phys=getp(wa, "T_anyP"),
           J_anyP_index=wb.idx["J_anyP"], J_anyP_E=gete(wb, "J_anyP"), J_anyP_P_phys=getp(wb, "J_anyP"),
           E0_C2=wa.c2[wa.idx["E0"]], S_C2=wa.c2[wa.idx["S"]], T_C2=wa.c2[wa.idx["T"]], J_C2=wb.c2[wb.idx["J"]],
           E0_H_res=wa.rh[wa.idx["E0"]], S_H_res=wa.rh[wa.idx["S"]], T_H_res=wa.rh[wa.idx["T"]], J_H_res=wb.rh[wb.idx["J"]],
           E0_C2_res=wa.rc[wa.idx["E0"]], S_C2_res=wa.rc[wa.idx["S"]], T_C2_res=wa.rc[wa.idx["T"]], J_C2_res=wb.rc[wb.idx["J"]],
           S_parity_res=wa.pr[wa.idx["S"]], T_parity_res=wa.pr[wa.idx["T"]], J_parity_res=wb.pr[wb.idx["J"]],
           vac_Pseg=wa.vacraw, degenerate_targets=degen,
           S_cluster=wa.csize["S"], T_cluster=wa.csize["T"], J_cluster=wb.csize["J"],
           A_dim_Xplus=wa.n, A_k=wa.k, A_returned=wa.returned, A_converged=wa.converged, A_top=wa.top, A_window_top_E=wa.E[end],
           B_dim=wb.n, B_k=wb.k, B_returned=wb.returned, B_converged=wb.converged, B_top=wb.top, B_window_top_E=wb.E[end],
           basis_sha_A=shaA, basis_sha_B=shaB, source_commit=get(ENV, "TCC_GIT_COMMIT", ""),
           wall_A_s=tA, wall_B_s=tB, maxrss_gib=Sys.maxrss() / 2^30,
           E0_vec_sha=vsha(wa.vec["E0"]), S_vec_sha=vsha(wa.vec["S"]), T_vec_sha=vsha(wa.vec["T"]), J_vec_sha=vsha(wb.vec["J"]),
           runner="st_v1", status=status)
    win(w) = (E=w.E, C2=w.c2, C2_res=w.rc, H_res=w.rh, P_seg=w.ps, parity_res=w.pr, P_phys=w.pp, k=w.k, idx=w.idx)
    _atomic_save(rp, (row=row, E0=wa.vec["E0"], S=wa.vec["S"], T=wa.vec["T"], J=wb.vec["J"],
                      window_A=win(wa), window_B=win(wb), tcc_version=string(TCC_VERSION),
                      code_commit=get(ENV, "TCC_GIT_COMMIT", ""), julia=string(VERSION)))
    push!(rows, row)
    println(@sprintf("ST_POINT N=%d g=%s E0=%.12f ES=%.12f ET=%.12f EJ=%.12f dS=%.9f dT=%.9f idx=S%d/T%d/J%d kA=%d kB=%d status=%s tA=%.1f tB=%.1f",
                     N, g, E0, ES, ET, EJ, dS, dT, wa.idx["S"], wa.idx["T"], wb.idx["J"], wa.k, wb.k, status, tA, tB))
    isempty(degen) || println("ST_DEGENERATE N=$N g=$g targets=$degen")
    catch err
        msg = sprint(showerror, err); push!(failed, (g=g, error=first(msg, 400)))
        println("ST_POINT_FAIL N=$N g=$g error=", first(replace(msg, '\n' => ' '), 400))
    end
    flush(stdout)
end

isempty(rows) && error("no point succeeded: $failed")
ks = collect(keys(first(rows)))
open(joinpath(out, "results.csv"), "w") do io
    println(io, join(ks, ","))
    for r in rows; println(io, join([x isa AbstractString ? "\"$x\"" : string(x) for x in values(r)], ",")); end
end
open(io -> TOML.print(io, Dict("N" => N, "threads" => act, "tcc_version" => string(TCC_VERSION), "julia" => string(VERSION),
     "code_commit" => get(ENV, "TCC_GIT_COMMIT", ""), "basis_sha_A" => shaA, "basis_sha_B" => shaB,
     "segment_source" => seg_source, "dimA" => BA.cp.dim, "dimA_Xplus" => BA.n, "dimB" => BB.n, "setup_wall_s" => t_setup,
     "points" => length(rows), "all_ok" => all(r -> r.status == "ok", rows) && isempty(failed),
     "failed" => [Dict("g" => f.g, "error" => f.error) for f in failed], "runner" => "st_v1",
     "finished" => string(now()))), joinpath(out, "run.toml"), "w")
println("ST_DONE ", now(), " N=$N points=", length(rows), " failed=", length(failed),
        " all_ok=", all(r -> r.status == "ok", rows) && isempty(failed))
isempty(failed) || exit(2)
