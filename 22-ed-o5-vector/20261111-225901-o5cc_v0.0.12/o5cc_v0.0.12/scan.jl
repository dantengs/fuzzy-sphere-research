# o5cc_v0.0.12: wide coupling scan of the plain O(5) vector fuzzy sphere, one N per process.
#
# Physics is the frozen H(U1,h1) = D - U1 G + h1 F of o5_v0.0.2/model_222.jl; the nine channels,
# their target sectors and the sector assembly are the frozen o5cc_v0.0.11 worker functions
# (included unchanged).  What is new is only the evaluation strategy:
#   * every channel sector is assembled ONCE, made dense, C2 is diagonalised densely and D, G, F are
#     projected onto the target-C2 subspace P (coupling independent), so a coupling point costs only
#     an m x m eigenproblem (m = target multiplicity in the sector);
#   * every point gets the o5_v0.0.7 certificate on the ORIGINAL sector operators (H residual,
#     C2 residual, orthogonality) plus an independent second solve of the reduced problem
#     (Lanczos from a point-specific random seed, or QR-iteration LAPACK for tiny m);
#   * the lowest `count + 4` target states are kept (reduced coordinates) so that states can be
#     followed between neighbouring couplings; overlaps on all grid edges are written out and the
#     cross-batch identity gate of o5_v0.0.7 (overlap >= 0.9 with the nearest earlier point) is
#     evaluated for every point (recorded, and enforced inside 1D tuning);
#   * 1D fixed-U1 studies: Q_protected minimisation in h1 and the Tcc root
#     F = 2 (E_stress - E0) / (E_J - E0) - 3 = 0 with the frozen Tcc find_root controller logic.
# usage: julia scan.jl config.toml outdir
const HERE12 = @__DIR__
include(joinpath(HERE12, "..", "o5cc_v0.0.11", "worker.jl"))   # frozen, not modified
using KrylovKit
include(joinpath(HERE12, "jsonio.jl"))

const V12 = strip(read(joinpath(HERE12, "VERSION"), String))
const TRACK_EXTRA = 4
const GATES = (hr=1e-8, cr=1e-6, orth=1e-8, err=1e-8, span=1 - 1e-7)

# ---------------------------------------------------------------- objective (port of o5_v0.0.7)
const T_FULL = [3.0, 2.0, 0.516985, 1.7182, 1.162, 1.0, 1.0, 1.0, 2.0]
const T_PROT = [2.0, 3.0, 1.0, 1.0, 1.0, 2.0]
function fitscale(e, t)
    w = 1 ./ t .^ 2
    a = sum(w .* e .* t) / sum(w .* e .* e)
    c = sqrt(sum(w .* (t .- a .* e) .^ 2) / sum(w))
    a, c
end
"""Same numbers as o5_v0.0.7/objective.py (checked in analysis against the Python original)."""
function objective(E)
    e0 = E["vacuum"]
    full = [E["stress"] - e0, E["J"] - e0, E["phi"] - e0, E["S"] - e0, E["T2"] - e0,
            E["dphi"] - E["phi"], E["dS"] - E["S"], E["dT2"] - E["T2"], E["ddphi"] - E["phi"]]
    all(v -> isfinite(v) && v > 0, full) || return nothing
    prot = full[[2, 1, 6, 7, 8, 9]]
    af, cf = fitscale(full, T_FULL); ap, cp = fitscale(prot, T_PROT)
    (isfinite(ap) && ap > 0 && isfinite(af) && af > 0) || return nothing
    res = ap .* prot ./ T_PROT .- 1
    Dict{String,Any}("Q_protected" => sqrt(sum(res .^ 2) / 6), "alpha_protected" => ap, "alpha_full" => af,
        "cost_full_target_informed" => cf, "cost_protected_historical_units" => cp,
        "protected_relative_residuals" => res,
        "dimensions" => Dict(k => ap * (E[k] - e0) for k in ("phi", "S", "T2", "J", "stress")),
        "descendant_gaps_scaled" => Dict("dphi" => ap * full[6], "dS" => ap * full[7], "dT2" => ap * full[8],
                                         "ddphi" => ap * full[9]))
end
tcc_F(E) = 2 * (E["stress"] - E["vacuum"]) / (E["J"] - E["vacuum"]) - 3

# ---------------------------------------------------------------- channel assembly
struct Chan
    name::String; count::Int; kk::Int; c2::Float64
    plan::Any; sec::Any; d::Int; m::Int
    P::Matrix{Float64}; Dr::Matrix{Float64}; Gr::Matrix{Float64}; Fr::Matrix{Float64}
    Dm::Matrix{Float64}; Gm::Matrix{Float64}; Fm::Matrix{Float64}; Cm::Matrix{Float64}
    info::Dict{String,Any}
    vacuum::Bool
end

#   Serial, thread-private application of the frozen sector actions.  The frozen mul! methods spawn
#   one task per worker for every vector; on 64+ threads with sectors of a few thousand states the
#   wake-up overhead dominated (28% system time on epyc7j13).  Here every Julia thread owns its own
#   scratch and applies the SAME chunks in the same order (chunks are destination-disjoint, so the
#   result is bitwise identical to the threaded mul!), and columns are distributed over threads.
function serial_apply!(y, a::O5ccStreaming.StreamAction, x, ws)
    w1, w2, w3 = get!(() -> map(similar, a.scratch[1]), ws, objectid(a))
    fill!(y, 0.0)
    for ch in a.chunks
        @inbounds for k in eachindex(ch.sv)
            y[ch.si[k]] += ch.sv[k] * x[ch.sj[k]]
        end
        for t in ch.tasks
            O5ccStreaming._apply!(y, t, x, a.table, w1, w2, w3)
        end
    end
    y
end
function serial_apply!(out, r::XReducedAction, v, ws)
    xb, yb = get!(() -> (zeros(r.sector.dim), zeros(r.sector.dim)), ws, objectid(r))
    s = r.sector; h = 1 / sqrt(2); fill!(xb, 0.0)
    @inbounds for k in eachindex(s.first)       # = sector_expand! (frozen symmetry.jl), serial
        i = s.first[k]; j = s.second[k]
        if j == 0; xb[i] = v[k]; else; xb[i] = h * v[k]; xb[j] = s.c[k] * h * v[k]; end
    end
    serial_apply!(yb, r.half, xb, ws)
    q = sqrt(2.0)
    @inbounds for k in eachindex(s.first)
        out[k] = s.second[k] == 0 ? yb[s.first[k]] : q * yb[s.first[k]]
    end
    out
end
function serial_apply!(y, a::RootC2, x, ws)
    tin, tout = get!(() -> ([similar(t) for t in a.tin], similar(a.tout)), ws, objectid(a))
    @. y = a.c0 * x
    for b in eachindex(a.fwd)
        serial_apply!(tin[b], a.fwd[b], x, ws); serial_apply!(tout, a.bwd[b], tin[b], ws)
        k = a.kappa[b]
        @inbounds @simd for i in eachindex(y); y[i] += k * tout[i]; end
    end
    y
end
serial_apply!(y, a, x, ws) = error("no serial application for $(typeof(a))")

function dense_raw(A, d)
    M = Matrix{Float64}(undef, d, d)
    nt = Threads.nthreads(); blocks = [j:nt:d for j in 1:min(nt, d)]
    Threads.@threads :static for b in blocks
        x = zeros(d); y = zeros(d); ws = Dict{UInt,Any}()
        for j in b
            x[j] = 1; serial_apply!(y, A, x, ws); M[:, j] = y; x[j] = 0
        end
    end
    asym = norm(M - M') / max(1, norm(M))
    asym < 1e-10 || error("sector operator is not symmetric ($asym)")
    (M + M') / 2, asym
end

function build_channel(n, ch, dims, th, bt, guard)
    name, L, q1, q2, p, c2, count = ch
    # assembly (and the frozen threaded mul! used by the G3 spot checks) runs on bt <= th workers
    cfg = Dict{String,Any}("n" => n, "L" => L, "q1" => q1, "q2" => q2, "p" => p, "c2" => c2, "count" => count,
        "threads" => bt, "native_threads" => bt, "assembly_guard_gib" => guard, "expected_dimension" => dims[name])
    plan = sector_plan(cfg); info = Dict{String,Any}("sector" => Dict(string(k) => v for (k, v) in pairs(plan)))
    t0 = time()
    full = build_pruned_space(build_pruned_segments(n; L, q1, q2, parity=p, num_th=bt))
    full.dim == dims[name] || error("$name: integer dimension differs: $(full.dim) != $(dims[name])")
    info["full_block_dimension"] = full.dim; full = nothing; GC.gc()
    sec = build_sector(cfg, plan, nothing)
    info["assembly"] = sec.assembly; d = sec.d; info["sector_dimension"] = d
    BLAS.set_num_threads(th)
    Cm, a = dense_raw(sec.C, d); info["C2_asymmetry"] = a
    f = eigen(Symmetric(Cm))
    ids = findall(v -> abs(v - c2) < 1e-7, f.values)
    length(ids) >= count + 1 || error("$name: target C2 multiplicity $(length(ids)) too small")
    P = f.vectors[:, ids]; m = length(ids)
    pres = norm(Cm * P - c2 * P); pres < 1e-7 || error("$name: dense C2 projector residual $pres")
    info["C2_projector_residual"] = pres; info["target_multiplicity"] = m
    info["C2_spectrum_counts"] = Dict(string(round(v; digits=6)) => count_ for (v, count_) in
                                      [(u, Base.count(x -> abs(x - u) < 1e-7, f.values)) for u in unique(round.(f.values; digits=6))])
    f = nothing
    mats = Matrix{Float64}[]; reds = Matrix{Float64}[]; leaks = Float64[]
    for (lab, A) in (("D", sec.D), ("G", sec.G), ("F", sec.F))
        M, a = dense_raw(A, d); info["$(lab)_asymmetry"] = a
        MP = M * P; R = P' * MP; R = (R + R') / 2
        leak = norm(MP - P * R) / max(1, norm(MP))
        leak < 1e-9 || error("$name: target C2 space not invariant under $lab ($leak)")
        push!(mats, M); push!(reds, R); push!(leaks, leak)
    end
    info["invariance_leaks"] = leaks; info["build_seconds"] = time() - t0
    info["memory_after_build"] = memory()
    kk = min(m - 1, count + TRACK_EXTRA)
    BLAS.set_num_threads(1)
    Chan(name, count, kk, c2, plan, sec, d, m, P, reds[1], reds[2], reds[3], mats[1], mats[2], mats[3], Cm, info,
         name == "vacuum_S")
end

# ---------------------------------------------------------------- one channel at one coupling
function second_solve(H, k, seed)
    m = size(H, 1)
    if m <= 64
        w, Z = LAPACK.syev!('V', 'U', copy(H))
        return w[1:k], Z[:, 1:k], "lapack_syev_qr"
    end
    alg = KrylovKit.Lanczos(krylovdim=min(m, max(40, 3k + 20)), tol=1e-12, maxiter=800, verbosity=0)
    x0 = normalize(randn(MersenneTwister(seed), m))
    E, V, info = KrylovKit.eigsolve(H, x0, k, :SR, alg)
    info.converged >= k || error("second-solve Lanczos converged $(info.converged) < $k")
    o = sortperm(E)[1:k]
    E[o], hcat(V[o]...), "krylovkit_lanczos_reduced"
end

function eval_channel(ch::Chan, U, h, seed)
    c = ch.count; kk = ch.kk
    H = ch.Dr .- U .* ch.Gr .+ h .* ch.Fr
    W, Z = LAPACK.syevr!('V', 'I', 'U', copy(H), 0.0, 0.0, 1, kk + 1, -1.0)
    gap_next = W[c+1] - W[c]
    V = ch.P * Z[:, 1:c]
    HV = ch.Dm * V .- U .* (ch.Gm * V) .+ h .* (ch.Fm * V); CV = ch.Cm * V
    hr = maximum(norm(HV[:, i] - W[i] * V[:, i]) for i in 1:c)
    cr = maximum(norm(CV[:, i] - ch.c2 * V[:, i]) for i in 1:c)
    orth = norm(V' * V - I)
    # independent second solve of the same reduced problem
    k2 = min(ch.m, c + 2)
    err = Inf; span = 0.0; method2 = "failed"; second_error = ""
    try
        E2, Y2, method2 = second_solve(H, k2, seed)
        err = maximum(abs.(E2[1:c] .- W[1:c]))
        span = minimum(svdvals(Z[:, 1:c]' * Y2[:, 1:c]))
    catch exc
        second_error = sprint(showerror, exc)
    end
    vac_err = NaN
    if ch.vacuum   # the selected singlet must be the ground state of the whole reduced sector
        Hs = ch.Dm .- U .* ch.Gm .+ h .* ch.Fm
        g = LAPACK.syevr!('N', 'I', 'U', Hs, 0.0, 0.0, 1, 1, -1.0)[1][1]
        vac_err = W[1] - g
    end
    split = gap_next < 1e-7
    ok = hr < GATES.hr && cr < GATES.cr && orth < GATES.orth && err < GATES.err && span > GATES.span && !split
    row = Dict{String,Any}("energies" => W[1:c], "tracked_energies" => W[1:kk], "next_energy" => W[kk+1],
        "gap_to_next_target" => gap_next, "max_H_residual" => hr, "max_C2_residual" => cr, "orthogonality" => orth,
        "independent_energy_error" => err, "span_min_singular_value" => span, "second_method" => method2,
        "certified" => ok, "degenerate_split" => split)
    isempty(second_error) || (row["second_error"] = second_error)
    ch.vacuum && (row["sector_ground_minus_selected"] = -vac_err; row["vacuum_is_sector_ground"] = vac_err < 1e-8)
    row, Z[:, 1:kk]
end

struct PointResult
    id::String; U1::Float64; h1::Float64; tag::String
    rows::Dict{String,Any}; Y::Dict{String,Matrix{Float64}}
    E::Dict{String,Float64}; obj::Any; F::Float64; certified::Bool; seconds::Float64
end

pkey(U, h) = "U$(round(U; digits=8))_h$(round(h; digits=8))"

function eval_point(chans, U, h, tag; seed_offset=0)
    t = @elapsed begin
        rows = Dict{String,Any}(); Ys = Dict{String,Matrix{Float64}}(); E = Dict{String,Float64}()
        seed = Int(mod(hash((U, h, seed_offset)), 2^31))
        for ch in chans
            r, Y = eval_channel(ch, U, h, seed + length(ch.name)); rows[ch.name] = r; Ys[ch.name] = Y
            if ch.vacuum
                E["vacuum"] = r["energies"][1]; E["S"] = r["energies"][2]
            else
                E[ch.name] = r["energies"][1]
            end
        end
        obj = objective(E); F = tcc_F(E)
    end
    PointResult(pkey(U, h), U, h, tag, rows, Ys, E, obj, F, all(r["certified"] for r in values(rows)), t)
end

# ---------------------------------------------------------------- identity
"""|Y_a' Y_b| for every channel (reduced coordinates: P is coupling independent)."""
overlaps(a::PointResult, b::PointResult) = Dict(k => abs.(a.Y[k]' * b.Y[k]) for k in keys(a.Y))

function gate(a::PointResult, b::PointResult, chans; threshold=0.9)
    out = Dict{String,Any}(); pass = true
    for ch in chans
        c = ch.count; M = a.Y[ch.name][:, 1:c]' * b.Y[ch.name][:, 1:c]
        dg = abs.([M[i, i] for i in 1:c]); sp = minimum(svdvals(M))
        p = minimum(dg) >= threshold && sp >= threshold; pass &= p
        out[ch.name] = Dict("state_abs_overlaps" => dg, "span_min" => sp, "pass" => p)
    end
    out["pass"] = pass; out["reference_id"] = a.id; out["reference_U1"] = a.U1; out["reference_h1"] = a.h1
    out
end

# ---------------------------------------------------------------- 1D tools
"""Frozen Tcc v0.0.1 find_root logic (tuning.jl), coupling renamed g -> h1."""
function find_root(evaluate, start; bounds, maxpoints=32, ftol=1e-6, xtol=1e-6)
    lo, hi = bounds; points = Dict{Float64,Float64}()
    function record(g)
        g = Float64(g); lo <= g <= hi || error("h1 outside bounds")
        if !haskey(points, g)
            length(points) >= maxpoints && error("Distinct-h1 point budget exhausted")
            f = Float64(evaluate(g)); isfinite(f) || error("Nonfinite root residual")
            points[g] = f
        end
        points[g]
    end
    sgnchange(a, b) = points[a] == 0 || points[b] == 0 || (points[a] < 0) != (points[b] < 0)
    brackets() = (gs = sort(collect(keys(points))); [(a, b) for (a, b) in zip(gs, gs[2:end]) if sgnchange(a, b)])
    record(start)
    trials = Float64[]
    abs(points[start]) <= ftol && append!(trials, (start - 0.49xtol, start + 0.49xtol))
    for step in (0.0025, 0.0075, 0.0175, 0.0375); append!(trials, (start - step, start + step)); end
    append!(trials, (lo, hi))
    for g in trials
        isempty(brackets()) || break
        record(min(hi, max(lo, g)))
    end
    opts = brackets(); isempty(opts) && error("No signed bracket within bounds and point budget")
    a, b = opts[argmin([y - x for (x, y) in opts])]
    best = start
    while true
        inside = [g for g in keys(points) if a <= g <= b]
        best = inside[argmin([(abs(points[g]), g) for g in inside])]
        abs(points[best]) <= ftol && b - a <= xtol && break
        length(points) >= maxpoints && error("Point budget exhausted before F AND width tolerances")
        if abs(points[best]) <= ftol && b - a > xtol && length(points) <= maxpoints - 2
            left = max(a, best - 0.49xtol); right = min(b, best + 0.49xtol)
            record(left); record(right)
            if sgnchange(left, right); a, b = left, right; continue; end
        end
        fa, fb = points[a], points[b]
        trial = fb != fa ? (a * fb - b * fa) / (fb - fa) : (a + b) / 2
        margin = 1e-6 * (b - a); trial = min(b - margin, max(a + margin, trial))
        (haskey(points, trial) || !(a < trial < b)) && (trial = (a + b) / 2)
        fp = record(trial)
        (fa == 0 || fp == 0 || (fa < 0) != (fp < 0)) ? (b = trial) : (a = trial)
    end
    others = [g for g in keys(points) if g != best]
    neighbor = others[argmin([(abs(g - best), g) for g in others])]
    (g=best, F=points[best], bracket=[a, b], bracket_width=b - a, neighbor_g=neighbor, physical_points=length(points))
end

"""Golden-section minimisation of Q on [a, b] (bracket from the 1D scan)."""
function golden(f, a, b; tol=1e-6, maxit=80)
    r = (sqrt(5) - 1) / 2; c = b - r * (b - a); d = a + r * (b - a); fc = f(c); fd = f(d); it = 0
    while b - a > tol && it < maxit
        if fc < fd; b, d, fd = d, c, fc; c = b - r * (b - a); fc = f(c)
        else; a, c, fc = c, d, fd; d = a + r * (b - a); fd = f(d); end
        it += 1
    end
    fc < fd ? (c, fc) : (d, fd)
end

# ---------------------------------------------------------------- output
function point_json(p::PointResult)
    Dict{String,Any}("id" => p.id, "U1" => p.U1, "h1" => p.h1, "tag" => p.tag, "energies" => p.E,
        "objective" => p.obj === nothing ? "invalid_gaps" : p.obj, "tcc_F" => p.F, "certified" => p.certified,
        "seconds" => p.seconds, "channels" => p.rows)
end

grid_values(spec) = (n = round(Int, (spec[2] - spec[1]) / spec[3]); [round(spec[1] + i * spec[3]; digits=10) for i in 0:n])

function write_edges(path, chans, grid, us, hs)
    # binary float32 [edge][channel][kmax][kmax] (NaN padded) + JSON edge list
    kmax = maximum(ch.kk for ch in chans); edges = Tuple{Int,Int,Int,Int}[]
    for i in eachindex(us), j in eachindex(hs)
        i < length(us) && push!(edges, (i, j, i + 1, j))
        j < length(hs) && push!(edges, (i, j, i, j + 1))
    end
    buf = fill(Float32(NaN), kmax, kmax, length(chans), length(edges))
    Threads.@threads for e in eachindex(edges)
        (i, j, k, l) = edges[e]; a = grid[(i, j)]; b = grid[(k, l)]
        for (c, ch) in enumerate(chans)
            O = abs.(a.Y[ch.name]' * b.Y[ch.name]); buf[1:ch.kk, 1:ch.kk, c, e] .= Float32.(O)
        end
    end
    write(path * ".f32", buf)
    write_json(path * ".json", Dict("shape_fortran_order" => [kmax, kmax, length(chans), length(edges)],
        "channels" => [ch.name for ch in chans], "kk" => [ch.kk for ch in chans],
        "edges" => [[us[i], hs[j], us[k], hs[l]] for (i, j, k, l) in edges],
        "layout" => "buf[a_state, b_state, channel, edge] = |<a_state(U,h) | b_state(U',h')>|"))
end

# ---------------------------------------------------------------- main
function main(config_path, outdir)
    cfg = TOML.parsefile(config_path); n = cfg["n"]; th = Int(get(cfg, "threads", Threads.nthreads()))
    mkpath(outdir); isfile(joinpath(outdir, "scan_summary.json")) && error("refusing to overwrite $outdir")
    cc_setup!(th); sources = scientific_sources()
    sources[normpath(abspath(@__FILE__))] = file_sha(@__FILE__)
    sources[normpath(abspath(joinpath(HERE12, "jsonio.jl")))] = file_sha(joinpath(HERE12, "jsonio.jl"))
    dims = JSONIO_parse_dims(joinpath(HERE12, "..", "o5_v0.0.7", "dimensions.json"), n)
    guard = Float64(get(cfg, "assembly_guard_gib", 200.0)); bt = Int(get(cfg, "build_threads", min(th, 16)))
    logm(s) = (println("[$(round(time() - T0; digits=1)) s] ", s); flush(stdout))
    summary = Dict{String,Any}("version" => V12, "N" => n, "config" => cfg, "julia_version" => string(VERSION),
        "threads" => Threads.nthreads(), "build_threads" => bt, "fuzzified_version" => string(pkgversion(FuzzifiED)),
        "gates" => Dict(string(k) => v for (k, v) in pairs(GATES)), "source_sha256" => sources,
        "hostname" => gethostname(), "started_unix" => time())
    # ---- build
    chans = Chan[]
    for ch in CHANNELS
        logm("build $(ch[1])")
        c = build_channel(n, ch, dims, th, bt, guard); push!(chans, c)
        logm("  d=$(c.d) m=$(c.m) kk=$(c.kk) $(round(c.info["build_seconds"]; digits=1)) s  rss=$(round(memory()["peak_rss_bytes"] / 2^30; digits=2)) GiB")
    end
    summary["channels"] = Dict(c.name => merge(c.info, Dict("count" => c.count, "kk" => c.kk)) for c in chans)
    summary["memory_after_build"] = memory()
    allpts = PointResult[]
    push_points!(ps) = append!(allpts, ps)
    # ---- dual G3 spot checks on the full sector actions (v0.0.11 iterative route, independent of P)
    spots = Any[]
    for (k, sp) in enumerate(get(cfg, "spot_g3", Any[]))
        U, h = Float64(sp[1]), Float64(sp[2]); logm("spot g3 $(pkey(U, h))")
        ref = eval_point(chans, U, h, "spot")
        rec = Dict{String,Any}("id" => ref.id, "U1" => U, "h1" => h)
        for ch in chans
            ch.d <= 3 * (ch.count + 2) && (rec[ch.name] = "sector too small for Lanczos"; continue)
            Hp = Affine(ch.sec.D, ch.sec.G, ch.sec.F, U, h, zeros(ch.d))
            ccfg = Dict{String,Any}("count" => ch.count)
            try
                row, _ = point_iterative(Hp, ch.sec.C, ch.d, ccfg, ch.plan, k)
                rec[ch.name] = Dict("g3_energies" => row["energies"], "dense_energies" => ref.rows[ch.name]["energies"],
                    "abs_difference" => maximum(abs.(row["energies"] .- ref.rows[ch.name]["energies"])),
                    "g3_span" => row["span_min_singular_value"], "g3_independent_error" => row["independent_energy_error"])
            catch exc
                rec[ch.name] = "g3 failed: " * sprint(showerror, exc)
            end
        end
        push!(spots, rec); push_points!([ref])
    end
    summary["spot_g3"] = spots
    # ---- explicit points (regression against earlier versions)
    ex = get(cfg, "points", Any[])
    if !isempty(ex)
        logm("explicit points: $(length(ex))")
        ps = Vector{PointResult}(undef, length(ex))
        Threads.@threads for i in eachindex(ex); ps[i] = eval_point(chans, Float64(ex[i][1]), Float64(ex[i][2]), "explicit"); end
        push_points!(ps)
    end
    # ---- grids
    summary["grids"] = Any[]
    for g in get(cfg, "grids", Any[])
        us = grid_values(g["U1"]); hs = grid_values(g["h1"]); logm("grid $(g["name"]) $(length(us)) x $(length(hs))")
        idx = [(i, j) for i in eachindex(us) for j in eachindex(hs)]
        ps = Vector{PointResult}(undef, length(idx))
        tg = @elapsed Threads.@threads :dynamic for q in eachindex(idx)
            (i, j) = idx[q]; ps[q] = eval_point(chans, us[i], hs[j], "grid:" * g["name"])
        end
        grid = Dict(idx[q] => ps[q] for q in eachindex(idx))
        write_edges(joinpath(outdir, "edges_" * g["name"]), chans, grid, us, hs)
        push_points!(ps)
        push!(summary["grids"], Dict("name" => g["name"], "U1" => us, "h1" => hs, "seconds" => tg,
            "certified_points" => count(p -> p.certified, ps), "points" => length(ps)))
        logm("  done $(round(tg; digits=1)) s, certified $(count(p -> p.certified, ps))/$(length(ps))")
    end
    # ---- 1D fixed-U1 studies
    tune = get(cfg, "tune", nothing); lines = Any[]
    if tune !== nothing
        hb = Float64.(tune["h1_bounds"]); step = Float64(tune["scan_step"]); hsc = grid_values([hb[1], hb[2], step])
        Ulist = Float64.(tune["U1"]); logm("tune lines: $(length(Ulist)) x $(length(hsc))")
        idx = [(i, j) for i in eachindex(Ulist) for j in eachindex(hsc)]
        ps = Vector{PointResult}(undef, length(idx))
        Threads.@threads :dynamic for q in eachindex(idx)
            (i, j) = idx[q]; ps[q] = eval_point(chans, Ulist[i], hsc[j], "line_scan")
        end
        push_points!(ps)
        res = Vector{Any}(undef, length(Ulist))
        Threads.@threads :dynamic for i in eachindex(Ulist)
            res[i] = tune_line(chans, Ulist[i], hsc, ps[[q for q in eachindex(idx) if idx[q][1] == i]], hb, tune)
        end
        for r in res; push!(lines, r.json); push_points!(r.points); end
    end
    summary["lines"] = lines
    # ---- identity gate vs nearest earlier point (o5_v0.0.7 rule, scaled metric), all points
    logm("identity gates for $(length(allpts)) points")
    sU = 0.01; sH = 0.005
    gates = Vector{Any}(undef, length(allpts))
    Threads.@threads :dynamic for i in eachindex(allpts)
        i == 1 && (gates[i] = nothing; continue)
        dist = [((allpts[j].U1 - allpts[i].U1) / sU)^2 + ((allpts[j].h1 - allpts[i].h1) / sH)^2 for j in 1:i-1]
        # identical couplings evaluated twice (e.g. spot and grid) are not neighbours
        for j in 1:i-1; dist[j] == 0 && (dist[j] = Inf); end
        j = argmin(dist); gates[i] = isfinite(dist[j]) ? gate(allpts[j], allpts[i], chans) : nothing
    end
    open(joinpath(outdir, "points.jsonl"), "w") do io
        for (i, p) in enumerate(allpts)
            d = point_json(p); gates[i] === nothing || (d["identity_gate_nearest_earlier"] = gates[i])
            println(io, to_json(d))
        end
    end
    summary["points"] = length(allpts); summary["certified_points"] = count(p -> p.certified, allpts)
    summary["finished_unix"] = time(); summary["memory_end"] = memory()
    scientific_sources() == delete!(delete!(copy(sources), normpath(abspath(@__FILE__))), normpath(abspath(joinpath(HERE12, "jsonio.jl")))) ||
        error("scientific sources changed during the run")
    write_json(joinpath(outdir, "scan_summary.json"), summary)
    logm("done: $(length(allpts)) points, certified $(summary["certified_points"])")
end

function tune_line(chans, U, hsc, scanpts, hb, tune)
    pts = PointResult[]; ev(h, tag) = (p = eval_point(chans, U, h, tag); push!(pts, p); p)
    sort!(scanpts; by=p -> p.h1)
    Q = [p.obj === nothing ? Inf : p.obj["Q_protected"] for p in scanpts]
    cont = [gate(scanpts[j], scanpts[j+1], chans)["pass"] for j in 1:length(scanpts)-1]
    out = Dict{String,Any}("U1" => U, "scan_h1" => [p.h1 for p in scanpts], "scan_Q" => Q,
        "scan_F" => [p.F for p in scanpts], "scan_continuity_pass" => cont)
    # local minima of Q on the scan, refined by golden section inside [h_{j-1}, h_{j+1}]
    mins = Any[]
    for j in 2:length(Q)-1
        (isfinite(Q[j]) && Q[j] <= Q[j-1] && Q[j] <= Q[j+1]) || continue
        qf(h) = (p = ev(h, "line_qmin"); p.obj === nothing ? Inf : p.obj["Q_protected"])
        hmin, qmin = golden(qf, scanpts[j-1].h1, scanpts[j+1].h1; tol=Float64(get(tune, "qmin_tol", 1e-6)))
        p = pts[end]; best = abs(p.h1 - hmin) < 1e-12 ? p : ev(hmin, "line_qmin")
        g = gate(scanpts[j], best, chans)
        push!(mins, Dict("h1" => hmin, "Q_protected" => qmin, "objective" => best.obj, "energies" => best.E,
            "certified" => best.certified, "identity_vs_scan_point" => g,
            "scan_continuity_left" => cont[j-1], "scan_continuity_right" => cont[j]))
    end
    out["Q_local_minima"] = mins
    # Tcc root: every sign change of F on the scan is a bracket; find_root from its midpoint
    roots = Any[]
    for j in 1:length(scanpts)-1
        a, b = scanpts[j], scanpts[j+1]
        (isfinite(a.F) && isfinite(b.F) && sign(a.F) != sign(b.F)) || continue
        cache = Dict{Float64,PointResult}()
        fF(h) = (p = ev(h, "line_root"); cache[h] = p; p.F)
        rec = Dict{String,Any}("scan_bracket" => [a.h1, b.h1], "scan_continuity" => cont[j])
        try
            r = find_root(fF, (a.h1 + b.h1) / 2; bounds=(a.h1, b.h1), ftol=Float64(get(tune, "ftol", 1e-6)),
                          xtol=Float64(get(tune, "xtol", 1e-6)))
            best = cache[r.g]; nb = cache[r.neighbor_g]
            cont95 = gate(nb, best, chans; threshold=0.95)
            fin = eval_point(chans, U, r.g, "line_root_final"; seed_offset=7919); push!(pts, fin)
            de = maximum(abs(fin.E[k] - best.E[k]) for k in keys(best.E))
            merge!(rec, Dict("h1" => r.g, "F" => r.F, "bracket" => r.bracket, "bracket_width" => r.bracket_width,
                "physical_points" => r.physical_points, "continuity_0p95" => cont95, "final_F" => fin.F,
                "final_energy_difference" => de, "objective" => best.obj, "energies" => best.E,
                "certified" => best.certified && fin.certified,
                "accepted" => best.certified && fin.certified && cont95["pass"] && de <= 1e-7 &&
                              abs(fin.F) <= Float64(get(tune, "ftol", 1e-6))))
        catch exc
            rec["error"] = sprint(showerror, exc)
        end
        push!(roots, rec)
    end
    out["tcc_roots"] = roots
    (json=out, points=pts)
end

const T0 = time()
if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: scan.jl config.toml outdir")
    main(ARGS[1], ARGS[2])
end
