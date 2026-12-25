# o5cc_v0.0.12 calib.jl: two-condition calibration of the plain O(5) vector fuzzy sphere, one N per process.
#
#   condition 1 (critical line):  h1*(U1) = argmin_h1 Q_protected(U1, h1)          (valley floor)
#   condition 2 (improvement):    C(U1)  = alpha_protected * (E_stress - E0) - 3 = 0 along the valley
#
# Physics, channels, sectors, objective, certificates and the frozen Tcc find_root are those of scan.jl
# (included unchanged; scan.jl itself includes the frozen o5cc_v0.0.11 worker).  New here is only the
# nesting: the outer root in U1 evaluates, at every trial U1, a local h1 scan + golden-section valley
# minimisation.  Checks: every evaluated point carries the o5_v0.0.7 certificate; 0.95 state continuity
# between successive outer iterates, between the root and its nearest outer neighbour, and along a dense
# valley path through the bracket; a seed-changed final solve; valley uniqueness on full h1 lines; no
# crossing edges on a local grid around the solution; dual-G3 check of the solution on the full sector.
# usage: julia calib.jl config.toml outdir
include(joinpath(@__DIR__, "scan.jl"))   # main() of scan.jl is guarded and does not run

"""eval_point with the nine channels evaluated in parallel (same seeds, same numbers as eval_point)."""
function eval_point_par(chans, U, h, tag; seed_offset=0)
    t = @elapsed begin
        seed = Int(mod(hash((U, h, seed_offset)), 2^31))
        res = Vector{Any}(undef, length(chans))
        Threads.@threads :dynamic for i in eachindex(chans)
            res[i] = eval_channel(chans[i], U, h, seed + length(chans[i].name))
        end
        rows = Dict{String,Any}(); Ys = Dict{String,Matrix{Float64}}(); E = Dict{String,Float64}()
        for (ch, (r, Y)) in zip(chans, res)
            rows[ch.name] = r; Ys[ch.name] = Y
            if ch.vacuum; E["vacuum"] = r["energies"][1]; E["S"] = r["energies"][2]
            else; E[ch.name] = r["energies"][1]; end
        end
        obj = objective(E); F = tcc_F(E)
    end
    PointResult(pkey(U, h), U, h, tag, rows, Ys, E, obj, F, all(r["certified"] for r in values(rows)), t)
end

function eval_many(chans, pairs, tag)
    ps = Vector{PointResult}(undef, length(pairs))
    Threads.@threads :dynamic for q in eachindex(pairs); ps[q] = eval_point(chans, pairs[q][1], pairs[q][2], tag); end
    ps
end

Qof(p) = p.obj === nothing ? Inf : p.obj["Q_protected"]
Cof(p) = p.obj === nothing ? NaN : p.obj["dimensions"]["stress"] - 3
"""Convention-sensitivity control: alpha fitted to the four descendant gaps only (targets 1, 1, 1, 2)."""
function alpha_desc(E)
    e = [E["dphi"] - E["phi"], E["dS"] - E["S"], E["dT2"] - E["T2"], E["ddphi"] - E["phi"]]
    all(v -> isfinite(v) && v > 0, e) || return NaN
    fitscale(e, [1.0, 1.0, 1.0, 2.0])[1]
end
Cdesc(p) = p.obj === nothing ? NaN : alpha_desc(p.E) * (p.E["stress"] - p.E["vacuum"]) - 3

struct Valley
    U1::Float64; h1::Float64; p::PointResult; scan::Vector{PointResult}; golden_evals::Int; shifts::Int
end

"""Valley floor at fixed U: local scan around hg (21 points, step 0.002), then golden section."""
function valley(chans, U, hg, ALL; tol=1e-8, step=0.002, half=10)
    shifts = 0; scan = PointResult[]
    while true
        hs = [round(hg + k * step; digits=12) for k in -half:half]
        sc = eval_many(chans, [(U, h) for h in hs], "valley_scan"); append!(ALL, sc); scan = sc
        Q = Qof.(sc); j = argmin(Q)
        isfinite(Q[j]) || error("no valid Q on the valley scan at U1=$U")
        if j == 1 || j == length(hs)
            shifts += 1; shifts > 6 && error("valley minimum not bracketed at U1=$U")
            hg = hs[j]; continue
        end
        cache = Dict{Float64,PointResult}()
        qf(h) = (p = eval_point_par(chans, U, h, "valley_golden"); cache[h] = p; push!(ALL, p); Qof(p))
        hmin, _ = golden(qf, hs[j-1], hs[j+1]; tol=tol, maxit=200)
        return Valley(U, hmin, cache[hmin], sc, length(cache), shifts)
    end
end

Qof(v::Valley) = Qof(v.p)
Cof(v::Valley) = Cof(v.p)

valley_json(v::Valley) = Dict{String,Any}("U1" => v.U1, "h1" => v.h1, "Q_protected" => Qof(v.p), "C" => Cof(v.p),
    "G" => v.p.F, "certified" => v.p.certified, "golden_evaluations" => v.golden_evals, "window_shifts" => v.shifts,
    "objective" => v.p.obj, "energies" => v.p.E)

"""Discrete local minima of Q on a line of points sorted by h1."""
function line_minima(ps)
    sort!(ps; by=p -> p.h1); Q = Qof.(ps)
    [Dict("h1" => ps[j].h1, "Q_protected" => Q[j]) for j in 2:length(Q)-1 if isfinite(Q[j]) && Q[j] <= Q[j-1] && Q[j] <= Q[j+1]]
end

gate_min(g, chans) = minimum(minimum(g[ch.name]["state_abs_overlaps"]) for ch in chans)

function g3_check(chans, U, h)
    ref = eval_point_par(chans, U, h, "g3_reference"); rec = Dict{String,Any}("U1" => U, "h1" => h)
    BLAS.set_num_threads(1)
    for ch in chans
        ch.d <= 3 * (ch.count + 2) && (rec[ch.name] = "sector too small for Lanczos"; continue)
        Hp = Affine(ch.sec.D, ch.sec.G, ch.sec.F, U, h, zeros(ch.d))
        try
            row, _ = point_iterative(Hp, ch.sec.C, ch.d, Dict{String,Any}("count" => ch.count), ch.plan, 1)
            rec[ch.name] = Dict("g3_energies" => row["energies"], "dense_energies" => ref.rows[ch.name]["energies"],
                "abs_difference" => maximum(abs.(row["energies"] .- ref.rows[ch.name]["energies"])),
                "g3_span" => row["span_min_singular_value"], "g3_independent_error" => row["independent_energy_error"])
        catch exc
            rec[ch.name] = "g3 failed: " * sprint(showerror, exc)
        end
    end
    diffs = [v["abs_difference"] for v in values(rec) if v isa Dict]
    rec["max_abs_difference"] = isempty(diffs) ? NaN : maximum(diffs)
    rec, ref
end

function calib_main(config_path, outdir)
    cfg = TOML.parsefile(config_path); n = cfg["n"]; th = Int(get(cfg, "threads", Threads.nthreads()))
    mkpath(outdir); isfile(joinpath(outdir, "calib_summary.json")) && error("refusing to overwrite $outdir")
    cc_setup!(th); sources = scientific_sources()
    for f in (@__FILE__, joinpath(HERE12, "scan.jl"), joinpath(HERE12, "jsonio.jl"))
        sources[normpath(abspath(f))] = file_sha(f)
    end
    dims = JSONIO_parse_dims(joinpath(HERE12, "..", "o5_v0.0.7", "dimensions.json"), n)
    guard = Float64(get(cfg, "assembly_guard_gib", 200.0)); bt = Int(get(cfg, "build_threads", min(th, 16)))
    logm(s) = (println("[$(round(time() - T0; digits=1)) s] ", s); flush(stdout))
    S = Dict{String,Any}("version" => V12, "driver" => "calib.jl", "N" => n, "config" => cfg,
        "julia_version" => string(VERSION), "threads" => Threads.nthreads(), "build_threads" => bt,
        "gates" => Dict(string(k) => v for (k, v) in pairs(GATES)), "source_sha256" => sources,
        "hostname" => gethostname(), "started_unix" => time(),
        "conditions" => Dict("1" => "h1*(U1) = argmin_h1 Q_protected (golden section)",
                             "2" => "C(U1) = alpha_protected*(E_stress-E0) - 3 = 0 on the valley (frozen Tcc find_root)",
                             "reported" => "G = 2(E_stress-E0)/(E_J-E0) - 3"))
    chans = Chan[]
    for ch in CHANNELS
        logm("build $(ch[1])"); c = build_channel(n, ch, dims, th, bt, guard); push!(chans, c)
        logm("  d=$(c.d) m=$(c.m) kk=$(c.kk) $(round(c.info["build_seconds"]; digits=1)) s")
    end
    S["channels"] = Dict(c.name => merge(c.info, Dict("count" => c.count, "kk" => c.kk)) for c in chans)
    ALL = PointResult[]
    vtol = Float64(get(cfg, "valley_tol", 1e-8)); ftol = Float64(get(cfg, "ftol", 1e-6)); xtol = Float64(get(cfg, "xtol", 1e-6))
    href, uref, slope = Float64.(cfg["h_guess"])        # h1 guess = href + slope (U1 - uref)
    VC = Dict{Float64,Valley}()
    function V(U)
        haskey(VC, U) && return VC[U]
        known = collect(values(VC))
        hg = isempty(known) ? href + slope * (U - uref) :
             (k = known[argmin([abs(v.U1 - U) for v in known])]; k.h1 + slope * (U - k.U1))
        v = valley(chans, U, hg, ALL; tol=vtol); VC[U] = v
        logm("  valley U1=$(U) h1*=$(round(v.h1; digits=9)) Q=$(round(Qof(v.p); digits=6)) C=$(round(Cof(v.p); digits=8)) Cdesc=$(round(Cdesc(v.p); digits=8)) cert=$(v.p.certified)")
        v
    end
    pstep = Float64(get(cfg, "path_step", 0.005)); d = Float64(get(cfg, "derivative_step", 1e-3))
    function solve_root(label, Cf, br, est)
        R = Dict{String,Any}("label" => label)
        # ---- bracket: signs of the condition at the ends (expand by 0.025 per side if needed, reported)
        lo, hi = Float64.(br); expansions = Any[]
        logm("[$label] bracket [$lo, $hi]")
        while !(Cf(V(lo).p) * Cf(V(hi).p) < 0)
            length(expansions) >= 4 && error("[$label] no sign change after expanding to [$lo, $hi]")
            push!(expansions, Dict("lo" => lo, "hi" => hi, "C_lo" => Cf(V(lo).p), "C_hi" => Cf(V(hi).p)))
            lo = max(0.0, lo - 0.025); hi += 0.025; logm("[$label] expand bracket to [$lo, $hi]")
        end
        R["bracket"] = Dict("initial" => br, "final" => [lo, hi], "expansions" => expansions,
            "C_lo" => Cf(V(lo).p), "C_hi" => Cf(V(hi).p))
        # ---- outer root (frozen Tcc controller), start at the estimate
        order = Float64[]
        fC(U) = (v = V(U); push!(order, U); c = Cf(v.p); isfinite(c) || error("invalid objective on the valley at U1=$U"); c)
        logm("[$label] root from estimate $est")
        r = find_root(fC, est; bounds=(lo, hi), maxpoints=40, ftol=ftol, xtol=xtol)
        sol = V(r.g); nb = V(r.neighbor_g)
        seq = Any[]
        for k in 2:length(order)
            a, b = V(order[k-1]), V(order[k]); g = gate(a.p, b.p, chans; threshold=0.95)
            push!(seq, Dict("from" => a.U1, "to" => b.U1, "pass" => g["pass"], "min_overlap" => gate_min(g, chans)))
        end
        cont_nb = gate(nb.p, sol.p, chans; threshold=0.95)
        R["root"] = Dict("U1" => r.g, "C" => r.F, "bracket" => r.bracket, "bracket_width" => r.bracket_width,
            "outer_evaluations" => r.physical_points, "neighbor_U1" => r.neighbor_g, "evaluation_order" => order,
            "successive_iterate_continuity_0p95" => seq, "neighbor_continuity_0p95" => cont_nb)
        logm("[$label] root U1*=$(r.g) C=$(r.F) outer=$(r.physical_points)")
        # ---- seed-changed final solve at the solution
        fin = eval_point_par(chans, sol.U1, sol.h1, "final_reseed"; seed_offset=7919); push!(ALL, fin)
        de = maximum(abs(fin.E[k] - sol.p.E[k]) for k in keys(sol.p.E))
        R["final_reseed"] = Dict("certified" => fin.certified, "energy_difference" => de, "C" => Cf(fin), "Q" => Qof(fin))
        # ---- dense valley path through the bracket (continuity of the branch the root lives on)
        pathU = sort(unique(vcat([round(lo + k * pstep; digits=10) for k in 0:floor(Int, (hi - lo) / pstep + 1e-9)], [hi, sol.U1])))
        logm("[$label] valley path: $(length(pathU)) points")
        path = [V(U) for U in pathU]
        pchk = [(g = gate(path[k-1].p, path[k].p, chans; threshold=0.95); Dict("from" => path[k-1].U1, "to" => path[k].U1,
                 "pass" => g["pass"], "min_overlap" => gate_min(g, chans))) for k in 2:length(path)]
        R["valley_path"] = Dict("points" => [merge(valley_json(v), Dict("C_this_root" => Cf(v.p))) for v in path], "continuity_0p95" => pchk)
        # ---- slope of the valley at the solution
        vm, vp = V(sol.U1 - d), V(sol.U1 + d)
        pm, pp = eval_point_par(chans, sol.U1 - d, sol.h1, "partial"), eval_point_par(chans, sol.U1 + d, sol.h1, "partial")
        append!(ALL, [pm, pp])
        R["valley_slope"] = Dict("step" => d,
            "dQ_dU1_along_valley" => (Qof(vp.p) - Qof(vm.p)) / 2d,
            "d2Q_dU1_2_along_valley" => (Qof(vp.p) - 2Qof(sol.p) + Qof(vm.p)) / d^2,
            "dQ_dU1_partial_fixed_h1" => (Qof(pp) - Qof(pm)) / 2d,
            "dh1star_dU1" => (vp.h1 - vm.h1) / 2d, "dC_dU1" => (Cf(vp.p) - Cf(vm.p)) / 2d,
            "Q_minus" => Qof(vm.p), "Q_plus" => Qof(vp.p))
        # ---- crossing edges on a local grid around the solution
        du, dh, K = 0.0025, 0.00125, 3
        loc = [(sol.U1 + i * du, sol.h1 + j * dh) for i in -K:K for j in -K:K]
        logm("[$label] local crossing grid $(2K+1)x$(2K+1)")
        lp = eval_many(chans, loc, "local_grid"); append!(ALL, lp)
        G = Dict((i, j) => lp[(i + K) * (2K + 1) + (j + K) + 1] for i in -K:K for j in -K:K)
        edges = [((i, j), (i + 1, j)) for i in -K:K-1 for j in -K:K]; append!(edges, [((i, j), (i, j + 1)) for i in -K:K for j in -K:K-1])
        perch = Dict(ch.name => 1.0 for ch in chans); fails90 = 0
        for (a, b) in edges
            g = gate(G[a], G[b], chans; threshold=0.9); g["pass"] || (fails90 += 1)
            for ch in chans; perch[ch.name] = min(perch[ch.name], minimum(g[ch.name]["state_abs_overlaps"]), g[ch.name]["span_min"]); end
        end
        R["local_crossings"] = Dict("dU1" => du, "dh1" => dh, "half_width" => K, "edges" => length(edges),
            "crossing_edges_0p9" => fails90, "min_overlap_per_channel" => perch, "certified_points" => count(p -> p.certified, lp))
        # ---- dual G3 on the full sector at the solution
        if get(cfg, "g3_check", true)
            logm("[$label] dual G3 at the solution"); rec, ref = g3_check(chans, sol.U1, sol.h1); push!(ALL, ref); R["g3_check"] = rec
        end
        o = sol.p.obj; ad = alpha_desc(sol.p.E); e0 = sol.p.E["vacuum"]
        R["solution"] = Dict("U1" => sol.U1, "h1" => sol.h1, "Q_protected" => o["Q_protected"], "alpha_protected" => o["alpha_protected"],
            "alpha_desc" => ad, "cost_full" => o["cost_full_target_informed"], "dimensions" => o["dimensions"],
            "dimensions_alpha_desc" => Dict(k => ad * (sol.p.E[k] - e0) for k in ("phi", "S", "T2", "J", "stress")),
            "descendant_gaps_scaled" => o["descendant_gaps_scaled"],
            "C" => Cf(sol.p), "C_a" => Cof(sol.p), "C_desc" => Cdesc(sol.p), "G" => sol.p.F, "energies" => sol.p.E,
            "certified" => sol.p.certified, "estimate" => est, "U1_minus_estimate" => sol.U1 - est)
        R["accepted"] = Dict(
            "root_tolerances" => abs(r.F) <= ftol && r.bracket_width <= xtol,
            "neighbor_continuity" => cont_nb["pass"],
            "successive_iterates_continuity" => all(x["pass"] for x in seq),
            "valley_path_continuity" => all(x["pass"] for x in pchk),
            "reseed" => fin.certified && de <= 1e-7 && abs(Cf(fin)) <= ftol,
            "no_local_crossings" => fails90 == 0,
            "g3" => !haskey(R, "g3_check") || R["g3_check"]["max_abs_difference"] < 1e-8)
        R, sol, lo, hi
    end
    roots = Dict{String,Any}(); sols = Dict{String,Any}()
    Ra, sa, loa, hia = solve_root("a", Cof, cfg["bracket"], Float64(cfg["estimate"]))
    Ra["solution"]["estimates_from_parent"] = get(cfg, "estimates_from_parent", Dict())
    roots["a"] = Ra; sols["a"] = sa
    if haskey(cfg, "desc")
        Rd, sd, _, _ = solve_root("desc", Cdesc, cfg["desc"]["bracket"], Float64(cfg["desc"]["estimate"]))
        Rd["solution"]["estimates_from_parent"] = get(cfg["desc"], "estimates_from_parent", Dict())
        roots["desc"] = Rd; sols["desc"] = sd
        Sof(p, a) = a * (p.E["S"] - p.E["vacuum"])
        S["root_difference"] = Dict("dU1_a_minus_desc" => sa.U1 - sd.U1, "dh1_a_minus_desc" => sa.h1 - sd.h1,
            "dS_alpha_protected_a_minus_desc" => Sof(sa.p, sa.p.obj["alpha_protected"]) - Sof(sd.p, sd.p.obj["alpha_protected"]),
            "dS_own_alpha_a_minus_desc" => Sof(sa.p, sa.p.obj["alpha_protected"]) - Sof(sd.p, alpha_desc(sd.p.E)))
    end
    S["roots"] = roots
    for k in ("bracket", "root", "final_reseed", "valley_path", "valley_slope", "local_crossings", "g3_check", "solution")
        haskey(Ra, k) && (S[k] = Ra[k])           # top-level copies of condition (a), as in the first calibration
    end
    # ---- valley uniqueness on full h1 lines (configured U1 list, default: root a and its bracket ends)
    hb = Float64.(get(cfg, "line_h1", [-0.25, 0.05, 0.001])); hsl = grid_values(hb)
    uniq = Any[]; qratio = Float64(get(cfg, "secondary_q_ratio", 1.5))
    for U in (haskey(cfg, "uniqueness_U1") ? Float64.(cfg["uniqueness_U1"]) : [sa.U1, loa, hia])
        logm("uniqueness line U1=$U ($(length(hsl)) points)")
        ps = eval_many(chans, [(U, h) for h in hsl], "uniqueness_line"); append!(ALL, ps)
        mins = line_minima(ps); gm = ps[argmin(Qof.(ps))]; vh = V(U).h1; vq = Qof(V(U))
        sec = [m for m in mins if abs(m["h1"] - vh) > hb[3] + 1e-12]
        ratio = isempty(sec) ? Inf : minimum(m["Q_protected"] for m in sec) / vq
        isglob = abs(gm.h1 - vh) <= hb[3] + 1e-12
        push!(uniq, Dict("U1" => U, "local_minima" => mins, "n_local_minima" => length(mins),
            "global_min_h1_on_line" => gm.h1, "valley_h1" => vh, "valley_Q" => vq,
            "valley_is_global_min" => isglob, "secondary_minima" => sec, "secondary_Q_over_valley_Q" => ratio,
            "pass" => isglob && ratio >= qratio, "certified_points" => count(p -> p.certified, ps)))
    end
    S["uniqueness"] = uniq
    S["all_points"] = length(ALL); S["certified_points"] = count(p -> p.certified, ALL)
    acc = Dict{String,Any}("all_points_certified" => S["certified_points"] == length(ALL),
        # valley floor is the global minimum of each full h1 line and every secondary minimum has Q >= qratio * Q_valley
        "valley_global_and_isolated" => all(u["pass"] for u in uniq))
    for (lab, R) in roots, (k, v) in R["accepted"]; acc[lab == "a" ? k : "desc_" * k] = v; end
    acc["all"] = all(values(acc)); S["accepted"] = acc
    open(joinpath(outdir, "points.jsonl"), "w") do io
        for p in ALL; println(io, to_json(point_json(p))); end
    end
    S["finished_unix"] = time(); S["memory_end"] = memory()
    chk = copy(sources); for f in (@__FILE__, joinpath(HERE12, "scan.jl"), joinpath(HERE12, "jsonio.jl")); delete!(chk, normpath(abspath(f))); end
    scientific_sources() == chk || error("scientific sources changed during the run")
    write_json(joinpath(outdir, "calib_summary.json"), S)
    o = sa.p.obj
    logm("done: U1*=$(sa.U1) h1*=$(sa.h1) Q=$(o["Q_protected"])" * (haskey(sols, "desc") ? " | desc U1*=$(sols["desc"].U1)" : "") *
         " accepted=$(acc["all"]) points=$(length(ALL))")
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: calib.jl config.toml outdir")
    calib_main(ARGS[1], ARGS[2])
end
