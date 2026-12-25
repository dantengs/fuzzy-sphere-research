# fig3_m2_runner_v3.jl -- Fig.3b/c observables at fixed (N, g) on the (0,0) L0 block, Tcc code_v027 (2026-10-24).
# v3 over v2: H-degenerate clusters resolved by C2 then P (g = 0); residual target multiplicity fixed by g -> g+1e-3
# continuity; a failing point is logged (FIG3_POINT_FAIL) and the next point runs; order g*, 0.1, 1, 2, rest, 0.
#
#   julia --project=$TCC_PROJECT --threads=T fig3_m2_runner.jl N OUT g1,g2,... [GSTAR] [OLD_TUNE_POINTS] [SEGCKPT]
#
# g values may be decimal or hex floats.  SEGCKPT: a production segment_spaces.ckpt directory (SHA-verified load);
# empty = build_segment_spaces(N).  GSTAR is solved first (control).
#
# ground = lowest C2=0 state of (0,0) L0 in X=+1;  phi = lowest C2=2 state of (0,0) L0 in X=-1 (the n_A-n_B
# component of the SO(5) vector; the other four components live in (1/2,1/2) blocks).  Both are solved fresh at
# the exact g in one basis; no tuning, current, stress or spectrum.
#   m = Q/N,  Q = Ne_A - Ne_B = sum_m c+_m Gamma c_m,  Gamma = diag(1,1,-1,-1)  (diagonal in the composite basis)
#   m2_component = ||m|0>||^2,  <m> = <0|m|0>,  amp = <phi|m|0>,  A_phi = |amp|
# Regression at every point against the native rank-0 density insertion of the OPE stage (gamma2_terms(N,0),
# r^2 = N):  m = sqrt(4 pi) Gamma2_0.  At GSTAR, |<phi|Gamma2_0|0>| must reproduce the production
# density_normalization of the production ope.toml (supp_v027_20261016 for N <= 10, supp_v0116_20261012 for N11/N12).
# Outputs (never overwritten): OUT/points/<bitstring g>/result.ckpt (vectors + metadata), OUT/results.csv,
# OUT/run.toml.
const B = "/nfs/work/researcher/Tcc_v0.0.1_20261011"
include(joinpath(B, "code_v027", "v027", "Tcc_v0.0.1", "src", "Tcc.jl"))
using .Tcc
using .Tcc: lowest, _atomic_save, _checked_load
using FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Serialization, SHA, Printf, TOML, Dates

N = parse(Int, ARGS[1]); out = ARGS[2]; gs = parse.(Float64, split(ARGS[3], ","; keepempty=false))
gstar = length(ARGS) >= 4 && !isempty(ARGS[4]) ? parse(Float64, ARGS[4]) : NaN
oldroot = length(ARGS) >= 5 ? ARGS[5] : ""
segckpt = length(ARGS) >= 6 ? ARGS[6] : ""
act = Threads.nthreads(); mkpath(out)
vsha(v) = bytes2hex(sha256(reinterpret(UInt8, collect(v))))
ghex(g) = @sprintf("%a", g)
println("FIG3_START ", now(), " N=$N threads=$act tcc=", TCC_VERSION, " g=", gs, " gstar=", gstar)

# ---- g-independent setup ---------------------------------------------------------------------------------
t_setup = @elapsed begin
    if isempty(segckpt)
        spaces = build_segment_spaces(N); seg_source = "build_segment_spaces($N)"
    else
        sl = load_segment_spaces(segckpt); spaces = sl.spaces; seg_source = "$segckpt sha=$(sl.sha)"; sl = nothing
    end
    sp0 = spaces[1]; spaces = nothing; GC.gc(); ss = [sp0, sp0]
    csp = BuildCompSpace(ss, [2N, 0, 0], 0)
    # ordering fingerprint from plain arrays only (serialising the whole SegSpace is not byte-stable), streamed
    basis_sha = let ctx = SHA.SHA2_256_CTX()
        for a in (sp0.sec, csp.idsec, reduce(vcat, csp.ptr_st)); SHA.update!(ctx, reinterpret(UInt8, Int64.(vec(a)))); end
        for m in sp0.sts; SHA.update!(ctx, reinterpret(UInt8, vec(Float64.(real.(Matrix(m)))))); end
        bytes2hex(SHA.digest!(ctx))
    end
    tpl = hamiltonian_template(N)
    lib = SegLibrary(builder=:tiled, tile_width=64, workers=act, opmat_threads=min(8, act))
    sH, fH = segops_shared!(lib, ss, tpl.template); sC, fC = segops_shared!(lib, ss, tpl.c2)
    H = BuildCompOperator(csp, tpl.template, sH; num_th=act)
    C = absorb!(BuildCompOperator(csp, tpl.c2, sC; num_th=act), fC)
    perm, sgn = exchange_map(csp); Xp = ExchangeSector(perm, sgn, 1); Xm = ExchangeSector(perm, sgn, -1)
    t0 = only(gamma2_terms(N, 0)); s0, f0 = segops_shared!(lib, ss, t0)
    G0 = absorb!(BuildCompOperator(csp, csp, t0, s0, 0; disp_std=false, num_th=act), f0)
    maps, ph_worst = segment_ph_maps(sp0, N); plan = comp_parity(csp, maps, maps)
    # Q = Ne_A - Ne_B on every composite basis vector (rows of sector isec: ptr_st[isec][1] : ptr_st[isec][end]-1)
    q = fill(NaN, csp.dim)
    for isec in axes(csp.idsec, 2)
        iA, iB = csp.idsec[1, isec], csp.idsec[2, isec]
        r = csp.ptr_st[isec]
        q[r[1]:r[end]-1] .= csp.sgsp[1].sec[1, iA] - csp.sgsp[2].sec[1, iB]
    end
    any(isnan, q) && error("Q map does not cover the composite space")
end
println(@sprintf("FIG3_SETUP dim=%d dimX+=%d dimX-=%d basis_sha=%s ph_worst=%.2e wall_s=%.1f", csp.dim, length(Xp),
                 length(Xm), basis_sha[1:16], ph_worst, t_setup))

ref = Dict{String,Any}()
for run in ("supp_v027_20261016", "supp_v0116_20261012")
    p = joinpath(B, "results", run, "N$N", "ope", "ope.toml")
    if isempty(ref) && isfile(p)
        r = TOML.parsefile(p)
        global ref = Dict("g" => r["g"], "density_normalization" => r["density_normalization"],
                          "phi_energy" => get(r, "phi_energy", NaN), "path" => p)
    end
end

const DEGTOL = 1e-9     # relative energy gap below which window states form one H-degenerate cluster

"""v3: inside every H-degenerate cluster of the window diagonalise C2, then P inside equal-C2 groups (enhanced
symmetry at g = 0).  Singleton clusters are left untouched, so non-degenerate points are identical to v2."""
function resolve_clusters!(E, W)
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

function solve_target(X, c2want, seed)
    n = length(X); f = reduced_action(H, X; num_th=act)
    for k in unique(min.([8, 16, 24, 48], n))
        E, V, info = lowest(f, n, k, seed; tol=1e-11)
        W = reduce(hcat, [sector_expand!(zeros(csp.dim), X, v) for v in V])
        clusters = resolve_clusters!(E, W)
        rh = post_h(H, W, E; workers=act); c2, rc = post_c(C, W; workers=act)
        (maximum(rh) <= 1e-8 && norm(W' * W - I) <= 1e-8) || error("H residual / orthogonality gate failed (k=$k)")
        ids = findall(i -> abs(c2[i] - c2want) <= 1e-6 && rc[i] <= 1e-6, eachindex(E))
        isempty(ids) && continue
        j = first(ids); cl = clusters[findfirst(c -> j in c, clusters)]
        all(i -> rc[i] <= 1e-6 && abs(c2[i] - round(c2[i])) <= 1e-6, 1:last(cl)) || error("unresolved C2 at or below the target")
        (last(cl) < length(E) || length(E) == n) || continue          # the target's cluster must be complete
        pv, _ = parity_values(plan, W[:, cl]); pj = round(Int, pv[j-first(cl)+1])
        same = [i for i in cl if abs(c2[i] - c2want) <= 1e-6 && round(Int, pv[i-first(cl)+1]) == pj]
        return (E=E, c2=c2, rh=rh, rc=rc, j=j, v=W[:, j], k=k, sector_dim=n, converged=info.converged,
                cluster_size=length(cl), multiplicity=length(same), Wsame=W[:, same])
    end
    error("target C2=$c2want not found in the lowest 48 states")
end

"""Residual multiplicity of the (C2, P) target inside a degenerate cluster: take the g -> g+dg continuation
(projection of the non-degenerate state at g + 1e-3 onto the degenerate target subspace)."""
function continuity!(res, X, c2want, seed, g)
    res.multiplicity == 1 && return merge(res, (continuity="unique", cont_overlap=NaN, gref=NaN))
    gref = g + 1e-3
    absorb!(set_g!(H, tpl, gref), fH); r = solve_target(X, c2want, seed); absorb!(set_g!(H, tpl, g), fH)
    r.multiplicity == 1 || error("continuity reference at g=$gref is still degenerate")
    c = res.Wsame' * r.v; ov = norm(c)
    ov > 0.5 || error("continuity overlap too small ($ov)")
    merge(res, (v=res.Wsame * (c / ov), continuity="projection_of_state_at_g+1e-3", cont_overlap=ov, gref=gref))
end

rows = Any[]; failed = Any[]
probe = [g for g in (0.1, 1.0, 2.0) if g in gs]
order = unique(vcat(isnan(gstar) ? Float64[] : [gstar], probe, sort(filter(!iszero, gs)), filter(iszero, gs)))
for g in order
    pdir = joinpath(out, "points", bitstring(g)); rp = joinpath(pdir, "result.ckpt")
    if isdir(rp)
        println("FIG3_SKIP_PRESENT g=$g"); push!(rows, _checked_load(rp).row); continue
    end
    try
    absorb!(set_g!(H, tpl, g), fH)
    t_solve = @elapsed begin
        gr = continuity!(solve_target(Xp, 0.0, 7301 + N), Xp, 0.0, 7301 + N, g)
        ph = continuity!(solve_target(Xm, 2.0, 7302 + N), Xm, 2.0, 7302 + N, g)
    end
    v0 = gr.v; vp = ph.v
    t_meas = @elapsed begin
        mv = (q ./ N) .* v0
        m2c = dot(mv, mv); mexp = dot(v0, mv); amp = dot(vp, mv)
        y = *(G0, v0; num_th=act); gamp = dot(vp, y); gn2 = dot(y, y)
        pv, pr = parity_values(plan, hcat(v0, vp))
    end
    reg_amp = abs(abs(amp) - sqrt(4pi) * abs(gamp)) / abs(amp)
    reg_m2 = abs(m2c - 4pi * gn2) / m2c
    Pphi = physical_parity(pv[2], pv[1], 0)
    old = (dE=NaN, overlap=NaN, path="")
    if !isempty(oldroot)
        op = joinpath(oldroot, bitstring(g), "main", "ground.ckpt")
        isdir(op) || (op = joinpath(oldroot, bitstring(g), "final", "ground.ckpt"))
        if isdir(op)
            o = _checked_load(op)
            old = (dE=o.energy - gr.E[gr.j], overlap=length(o.vector) == csp.dim ? abs(dot(o.vector, v0)) : NaN, path=op)
        end
    end
    ctrl = (!isempty(ref) && g == ref["g"]) ? abs(abs(gamp) - ref["density_normalization"]) : NaN
    status = reg_amp <= 1e-9 && reg_m2 <= 1e-9 && Pphi == -1 && round(Int, pv[1]) * round(Int, pv[1]) == 1 &&
             maximum(pr) <= 1e-8 && (isnan(ctrl) || ctrl <= 1e-9) ? "ok" : "check"
    row = (N=N, g=g, g_hex=ghex(g), g_bits=bitstring(g), is_gstar=g == gstar, dim=csp.dim,
           E0=gr.E[gr.j], E_phi=ph.E[ph.j], gap_phi=ph.E[ph.j] - gr.E[gr.j],
           ground_index=gr.j, phi_index=ph.j, ground_C2=gr.c2[gr.j], phi_C2=ph.c2[ph.j],
           ground_H_res=gr.rh[gr.j], phi_H_res=ph.rh[ph.j], ground_C2_res=gr.rc[gr.j], phi_C2_res=ph.rc[ph.j],
           ground_norm=norm(v0), phi_norm=norm(vp), ground_X=1, phi_X=-1,
           ground_Pseg=pv[1], phi_Pseg=pv[2], phi_P_phys=Pphi, parity_purity_res=maximum(pr),
           Q_amp_raw=amp * N, amp_m=amp, A_phi=abs(amp), m_expect=mexp, m2_component=m2c, m2_SO5sum=5m2c,
           m2_SO5sum_rule="5*component; ground verified C2=0 singlet (isotropy assumed, not summed explicitly)",
           Gamma0_amp=gamp, Gamma0_norm2=gn2, reg_amp_rel=reg_amp, reg_m2_rel=reg_m2,
           control_density_norm_diff=ctrl, old_ground_dE=old.dE, old_ground_overlap=old.overlap, old_ground_path=old.path,
           wall_solve_s=t_solve, wall_measure_s=t_meas, maxrss_gib=Sys.maxrss() / 2^30,
           ground_vec_sha=vsha(v0), phi_vec_sha=vsha(vp), basis_sha=basis_sha,
           window_k_ground=gr.k, window_k_phi=ph.k, ground_cluster_size=gr.cluster_size, phi_cluster_size=ph.cluster_size,
           ground_multiplicity=gr.multiplicity, phi_multiplicity=ph.multiplicity, ground_continuity=gr.continuity,
           phi_continuity=ph.continuity, ground_cont_overlap=gr.cont_overlap, phi_cont_overlap=ph.cont_overlap,
           runner="v3", status=status)
    _atomic_save(rp, (row=row, ground=v0, phi=vp, ground_window=(E=gr.E, C2=gr.c2), phi_window=(E=ph.E, C2=ph.c2),
                      q_definition="Ne_A - Ne_B per composite basis vector", tcc_version=string(TCC_VERSION),
                      code_commit=get(ENV, "TCC_GIT_COMMIT", ""), julia=string(VERSION)))
    push!(rows, row)
    println(@sprintf("FIG3_POINT N=%d g=%s E0=%.12f Ephi=%.12f A_phi=%.12e m2=%.12e reg_amp=%.1e reg_m2=%.1e P_phi=%d ctrl=%.1e oldDE=%.1e status=%s solve_s=%.1f",
                     N, g, row.E0, row.E_phi, row.A_phi, m2c, reg_amp, reg_m2, Pphi, ctrl, old.dE, status, t_solve))
    (gr.cluster_size > 1 || ph.cluster_size > 1) && println(@sprintf("FIG3_DEGENERATE N=%d g=%s ground cluster=%d mult=%d %s ov=%.6f | phi cluster=%d mult=%d %s ov=%.6f",
        N, g, gr.cluster_size, gr.multiplicity, gr.continuity, gr.cont_overlap, ph.cluster_size, ph.multiplicity, ph.continuity, ph.cont_overlap))
    catch err
        msg = sprint(showerror, err); push!(failed, (g=g, error=first(msg, 400)))
        println("FIG3_POINT_FAIL N=$N g=$g error=", first(replace(msg, '\n' => ' '), 400))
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
     "code_commit" => get(ENV, "TCC_GIT_COMMIT", ""), "basis_sha" => basis_sha, "segment_source" => seg_source, "dim" => csp.dim, "setup_wall_s" => t_setup,
     "reference" => ref, "points" => length(rows), "all_ok" => all(r -> r.status == "ok", rows) && isempty(failed),
     "failed" => [Dict("g" => f.g, "error" => f.error) for f in failed], "runner" => "v3",
     "finished" => string(now()))), joinpath(out, "run.toml"), "w")
println("FIG3_DONE ", now(), " N=$N points=", length(rows), " failed=", length(failed),
        " all_ok=", all(r -> r.status == "ok", rows) && isempty(failed))
isempty(failed) || exit(2)
