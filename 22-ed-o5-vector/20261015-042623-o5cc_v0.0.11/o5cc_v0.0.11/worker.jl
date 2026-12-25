# o5cc_v0.0.11: drop-in channel worker for the o5_v0.0.7 independent-N fit (same CLI, same config,
# same receipt fields).  Physics, couplings, model and frozen o5 code are unchanged; only the
# numerical route differs:
#   * reflection / exchange sector of the target (o5cc v0.0.1, G1/G2), zero-weight placement for the
#     phi family and J (v0.0.3, v0.0.9),
#   * streaming assembly of D, G, F and C2 (v0.0.6) with the X half built directly (v0.0.4),
#   * C2 through root operators for sectors without X, assembled for X sectors (v0.0.10 measurements),
#   * G3 penalty Lanczos run twice from independent seeds (method "dual_g3_certified"), or a dense
#     C2-projected solve of the reduced sector for small sectors (method "dense_exact_irrep_sector").
# usage: julia worker.jl config.toml out.toml        (called by o5cc_v0.0.11/fit_driver.py)
const ROOT = normpath(joinpath(@__DIR__, ".."))
const V1 = joinpath(ROOT, "o5cc_v0.0.1")
const V10 = joinpath(ROOT, "o5cc_v0.0.10")
include(joinpath(V1, "common_cc.jl"))
include(joinpath(V1, "xhalf.jl"))
include(joinpath(V1, "streaming.jl"))
include(joinpath(V1, "zeroweight.jl"))
using .O5ccStreaming
include(joinpath(V10, "root_c2.jl"))

const O5CC_FILES = [joinpath(V1, f) for f in ("common_cc.jl", "symmetry.jl", "xhalf.jl", "streaming.jl", "zeroweight.jl")]

function scientific_sources()
    repo = ROOT; v6 = joinpath(repo, "o5_v0.0.6"); project = dirname(Base.active_project())
    files = [joinpath(v6, f) for f in ("common.jl", "worker.jl", "ope_worker.jl", "observables_222.jl",
                                       "cached_rectangular.jl", "serial_controller.py")]
    append!(files, [joinpath(repo, "o5_v0.0.4", f) for f in ("basis_pruned.jl", "threaded_action.jl", "couplings.toml", "coupling_audit.json")])
    append!(files, [joinpath(repo, "o5_v0.0.2", f) for f in ("run_so3lver.jl", "basis_222.jl", "model_222.jl", "prepared_action.jl")])
    append!(files, [joinpath(project, "Project.toml"), joinpath(project, "Manifest.toml"), @__FILE__, joinpath(V10, "root_c2.jl")])
    append!(files, O5CC_FILES)
    for (directory, _, names) in walkdir(joinpath(project, "vendor")), name in names
        (endswith(name, ".jl") || name == "Project.toml") && push!(files, joinpath(directory, name))
    end
    all(isfile, files) || error("scientific source snapshot is incomplete")
    Dict((Sys.iswindows() ? normpath(abspath(f)) : realpath(f)) => file_sha(f) for f in sort!(unique(files)))
end

"""Target sector of a channel (validated mappings: o5cc v0.0.1 N4-N7, v0.0.3 / v0.0.9 zero weight)."""
function sector_plan(cfg)
    L, q1, q2, p = cfg["L"], cfg["q1"], cfg["q2"], cfg["p"]; c = Float64(cfg["c2"])
    zw = get(cfg, "zero_weight", true)
    if zw && (q1, q2, p) == (1, 0, 1) && c == 2.0
        return (L=L, q1=0, q2=0, p=1, y1=1, y2=1, X=true, c=c, origin="zero_weight_vector")
    elseif zw && (q1, q2, p) == (1, 1, 0) && c == 3.0
        return (L=L, q1=0, q2=0, p=0, y1=-1, y2=1, X=false, c=c, origin="zero_weight_antisymmetric")
    end
    (L=L, q1=q1, q2=q2, p=p, y1=q1 == 0 ? 1 : 0, y2=q2 == 0 ? 1 : 0, X=(q1 == 0 && q2 == 0), c=c, origin="highest_weight")
end

mutable struct Affine{A}
    D::A; G::A; F::A
    U1::Float64; h1::Float64
    t::Vector{Float64}
end
function LinearAlgebra.mul!(y::AbstractVector{Float64}, a::Affine, x::AbstractVector{Float64})
    mul!(y, a.D, x); mul!(a.t, a.G, x); @. y -= a.U1 * a.t
    mul!(a.t, a.F, x); @. y += a.h1 * a.t
    y
end
(a::Affine)(x) = mul!(similar(x), a, x)
Base.size(a::Affine) = size(a.D); Base.size(a::Affine, k::Int) = size(a.D, k)

function build_sector(cfg, plan, r)
    n = cfg["n"]; th = Int(get(cfg, "native_threads", cfg["threads"]))
    guard = Float64(get(cfg, "assembly_guard_gib", 320.0)) * 2.0^30
    seg = build_reflected_segments(n; L=plan.L, q1=plan.q1, q2=plan.q2, parity=plan.p,
                                   y1=plan.y1 == 0 ? nothing : plan.y1, y2=plan.y2 == 0 ? nothing : plan.y2, num_th=th)
    space = build_reflected_space(seg)
    keep = nothing; sec = nothing
    if plan.X
        space.sgsp[1] === space.sgsp[2] || error("X sector needs identical A/B segment spaces")
        perm, sgn = exchange_map(space); sec = ExchangeSector(perm, sgn, 1)
        keep = (isec, ich) -> (i = space.ptr_st[isec][ich]; perm[i] >= i)
    end
    ident = space.sgsp[1] === space.sgsp[2] ? [1, 1, 2] : [1, 2, 3]
    # C2 first: the root-operator build (intermediate segment bases) peaks before the H components exist
    mode = get(cfg, "c2_mode", "auto")
    mode == "auto" && (mode = plan.X ? "assembled" : "root")   # v0.0.10: root C2 wins only without X
    t = @elapsed C = if mode == "root"
        build_root_c2(n, plan.L, plan.q1, plan.q2, plan.p, plan.y1, plan.y2, seg, space; keep, th)
    else
        cpd = build_casimir(n).couplings
        sg = BuildSegOperators(space.sgsp, cpd; ident_seg=ident, num_th=th, disp_std=false)
        A = build_streaming_action(space, space, cpd, sg; keep); sg = nothing; GC.gc(); A
    end
    asm = Dict{String,Any}(); asm["C2"] = Dict("seconds" => t, "mode" => mode, "bytes" => Base.summarysize(C))
    memory()["peak_rss_bytes"] < guard || error("RSS guard exceeded after C2")
    model = build_model(n)
    comps = Any[]
    for (name, cpd) in (("D", model.density), ("G", model.gradient), ("F", model.field))
        t = @elapsed begin
            sg = BuildSegOperators(space.sgsp, cpd; ident_seg=ident, num_th=th, disp_std=false)
            A = build_streaming_action(space, space, cpd, sg; keep); sg = nothing; GC.gc()
        end
        push!(comps, A); asm[name] = Dict("seconds" => t, "tasks" => A.stats["tasks"], "bytes" => Base.summarysize(A))
        memory()["peak_rss_bytes"] < guard || error("RSS guard exceeded after $name")
    end
    wrap(A) = plan.X ? XReducedAction(A, sec) : A
    d = plan.X ? length(sec) : space.dim
    (; space, sec, d, D=wrap(comps[1]), G=wrap(comps[2]), F=wrap(comps[3]), C=wrap(C), assembly=asm)
end

function dense_of(A, d)
    M = Matrix{Float64}(undef, d, d); x = zeros(d)
    for j in 1:d
        x[j] = 1; M[:, j] = A(x); x[j] = 0
    end
    (M + M') / 2
end

function certify(Hp, C, V, E, c)
    hv = hcat((Hp(Vector(v)) for v in eachcol(V))...); cv = hcat((C(Vector(v)) for v in eachcol(V))...)
    hr = maximum(norm(hv[:, i] - E[i] * V[:, i]) for i in eachindex(E))
    cr = maximum(norm(cv[:, i] - c * V[:, i]) for i in eachindex(E))
    (hr=hr, cr=cr, orth=norm(V' * V - I))
end

function g3_run(Hp, C, d, k, c, lambda, seed)
    pen = PenaltyAction(Hp, C, lambda, c)
    s = cc_lanczos(pen, d, k; seed)
    c2 = [dot(view(s.V, :, i), C(Vector(s.V[:, i]))) for i in 1:k]
    minimum(c2) > c - 1e-6 || error("a state with C2 below the target appeared (one-sided penalty invalid in this sector)")
    (; s, c2)
end

function point_iterative(Hp, C, d, cfg, plan, index)
    count = cfg["count"]; c = plan.c; lambda = Float64(get(cfg, "penalty_lambda", 1.0))
    k = count + 2
    runs = [g3_run(Hp, C, d, k, c, lambda, 20261014 + 1000s + index) for s in 1:2]
    sel = Any[]
    for run in runs
        ids = findall(i -> abs(run.c2[i] - c) < 1e-6, 1:k)
        length(ids) >= count || error("Lanczos window lacks target states")
        push!(sel, ids[1:count])
    end
    V1 = runs[1].s.V[:, sel[1]]; V2 = runs[2].s.V[:, sel[2]]
    E1 = [dot(view(V1, :, i), Hp(Vector(V1[:, i]))) for i in 1:count]
    E2 = [dot(view(V2, :, i), Hp(Vector(V2[:, i]))) for i in 1:count]
    if count < k && length(findall(i -> abs(runs[1].c2[i] - c) < 1e-6, 1:k)) > count
        nxt = findall(i -> abs(runs[1].c2[i] - c) < 1e-6, 1:k)[count+1]
        abs(runs[1].s.E[nxt] - E1[end]) < 1e-7 && error("target selection splits a degenerate cluster")
    end
    cert = certify(Hp, C, V1, E1, c)
    cert.hr < 1e-8 && cert.cr < 1e-6 && cert.orth < 1e-8 || error("H/C2 certificate failed: $cert")
    span = minimum(svdvals(V1' * V2)); err = maximum(abs.(E1 - E2))
    err < 1e-8 && span > 1 - 1e-7 || error("independent G3 runs disagree: dE=$err span=$span")
    row = Dict{String,Any}("energies" => E1, "method" => "dual_g3_certified", "max_H_residual" => cert.hr,
        "max_C2_residual" => cert.cr, "orthogonality" => cert.orth, "independent_energy_error" => err,
        "span_min_singular_value" => span, "solver_attempts" => Any[Dict("calls" => r.s.calls, "seconds" => r.s.seconds,
        "penalised" => r.s.E, "C2" => r.c2) for r in runs], "penalty_lambda" => lambda,
        "certificate_scope" => "two independent G3 Lanczos runs in the target symmetry sector")
    row, V1
end

function dense_projection(sec, cfg, plan)
    Cm = dense_of(sec.C, sec.d); f = eigen(Symmetric(Cm))
    ids = findall(v -> abs(v - plan.c) < 1e-7, f.values)
    length(ids) >= cfg["count"] || error("target C2 multiplicity too small in sector")
    P = f.vectors[:, ids]
    norm(Cm * P - plan.c * P) < 1e-7 || error("dense C2 projector residual")
    red = [P' * dense_of(A, sec.d) * P for A in (sec.D, sec.G, sec.F)]
    (; P, red)
end

function point_dense(proj, Hp, C, cfg, plan)
    small = proj.red[1] - Hp.U1 * proj.red[2] + Hp.h1 * proj.red[3]
    f = eigen(Symmetric((small + small') / 2)); count = cfg["count"]
    count < length(f.values) && abs(f.values[count+1] - f.values[count]) < 1e-7 && error("degenerate cluster split")
    V = proj.P * f.vectors[:, 1:count]; E = f.values[1:count]
    cert = certify(Hp, C, V, E, plan.c)
    cert.hr < 1e-8 && cert.cr < 1e-6 && cert.orth < 1e-8 || error("dense certificate failed")
    Dict{String,Any}("energies" => E, "method" => "dense_exact_irrep_sector", "max_H_residual" => cert.hr,
        "max_C2_residual" => cert.cr, "orthogonality" => cert.orth, "independent_energy_error" => 0.0,
        "span_min_singular_value" => 1.0, "target_irrep_dimension_in_sector" => size(proj.P, 2),
        "certificate_scope" => "complete dense C2 eigensystem of the reduced sector plus residuals"), V
end

function run_worker(config_path, out)
    isfile(out) && error("refusing to overwrite existing batch receipt: $out")
    cfg = TOML.parsefile(config_path)
    all(haskey(cfg, k) for k in ("n", "L", "q1", "q2", "p", "c2", "count", "threads", "points")) || error("missing channel config")
    3 <= cfg["n"] <= 10 && cfg["L"] >= 0 && cfg["p"] in (0, 1) && cfg["count"] >= 1 || error("invalid physical config")
    1 <= cfg["threads"] <= Threads.nthreads() || error("invalid thread count")
    1 <= length(cfg["points"]) <= 9 || error("batch must contain 1..9 points")
    limit = Int(get(cfg, "dense_limit", 2500))
    th = Int(get(cfg, "native_threads", cfg["threads"])); cc_setup!(th)
    sources = scientific_sources(); start = time_ns()
    plan = sector_plan(cfg)
    r = Dict{String,Any}("version" => "o5cc_v0.0.11", "status" => "running", "config" => cfg, "source_sha256" => sources,
        "stages" => Dict{String,Any}(), "points" => Any[], "process_cpu_start_seconds" => cpu_seconds(),
        "baseline_memory" => memory(), "julia_version" => string(VERSION), "fuzzified_version" => string(pkgversion(FuzzifiED)),
        "o5cc" => Dict{String,Any}("sector" => Dict(string(k) => v for (k, v) in pairs(plan)),
                                   "c2_mode" => get(cfg, "c2_mode", "auto"), "zero_weight" => get(cfg, "zero_weight", true)),
        "scope" => "one N and one channel; no cross-N objective or common-coupling constraint")
    try
        save_atomic(out, r)
        # full (unreduced) block dimension, checked against the o5_v0.0.7 integer table
        full = build_pruned_space(build_pruned_segments(cfg["n"]; L=cfg["L"], q1=cfg["q1"], q2=cfg["q2"], parity=cfg["p"], num_th=th))
        haskey(cfg, "expected_dimension") && full.dim != cfg["expected_dimension"] &&
            error("independent integer dimension differs: $(full.dim) != $(cfg["expected_dimension"])")
        r["dimension"] = full.dim; full = nothing; GC.gc()
        t = @elapsed sec = build_sector(cfg, plan, r)
        r["sector_dimension"] = sec.d; r["assembly"] = sec.assembly; r["assembly_seconds"] = t
        r["memory_after_assembly"] = memory()
        proj = sec.d <= limit ? dense_projection(sec, cfg, plan) : nothing
        prevV = nothing
        for (index, point) in enumerate(cfg["points"])
            Hp = Affine(sec.D, sec.G, sec.F, Float64(point["U1"]), Float64(point["h1"]), zeros(sec.d))
            tp = @elapsed (row, V) = proj === nothing ? point_iterative(Hp, sec.C, sec.d, cfg, plan, index) :
                                                       point_dense(proj, Hp, sec.C, cfg, plan)
            merge!(row, Dict("id" => point["id"], "U1" => point["U1"], "h1" => point["h1"], "seconds" => tp))
            if prevV !== nothing
                row["previous_point_overlap"] = Dict("span_min" => minimum(svdvals(prevV' * V)))
            end
            prevV = V
            row["status"] = "accepted"; push!(r["points"], row); save_atomic(out, r)
        end
        scientific_sources() == sources || error("scientific source changed while worker was running")
        r["status"] = "complete"
    catch exc
        r["status"] = "failed"; r["error"] = sprint(showerror, exc); rethrow()
    finally
        finish!(r, out, start)
    end
    r
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 2 || error("usage: worker.jl config.toml out.toml")
    run_worker(ARGS[1], ARGS[2])
end
