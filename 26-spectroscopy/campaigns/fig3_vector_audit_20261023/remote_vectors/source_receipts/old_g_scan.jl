module ZhouGScan

include(joinpath(@__DIR__, "so5_c2_density_phase.jl"))
using .SO5C2DensityPhase: cross_density_coefficient
include(joinpath(@__DIR__, "so5_g_checkpoint.jl"))
using .SO5GCheckpoint: CheckpointStore, open_store, load_point, save_point!,
                       write_toml_atomic, read_previous_output

using FuzzifiED
using FuzzifiED.SO3lver
include(joinpath(@__DIR__, "segment_operator_row_cache.jl"))
using LinearAlgebra
using Random
using TOML

export prepare_scan, evaluate!, scan!, run_config, build_terms, target_from_dict

FuzzifiED.ElementType = Float64

"""An SO(5) label is identified inside a fixed (L,sA,sB) block by C₂."""
struct Target
    name::String
    l::Int
    sa::Int
    sb::Int
    c2::Float64
    rank::Int
    delta::Float64
    weight::Float64
end

struct CoverageError <: Exception
    detail::Dict{String,Any}
end
Base.showerror(io::IO, err::CoverageError) =
    print(io, "SO(5) target not covered: ", err.detail)

target_from_dict(d) = Target(
    String(d["name"]), Int(d["l"]), Int(d["sa"]), Int(d["sb"]),
    Float64(d["c2"]), Int(get(d, "rank", 1)),
    Float64(get(d, "delta", NaN)), Float64(get(d, "weight", 1.0)),
)

const GROUND = Target("ground", 0, 0, 0, 0.0, 1, NaN, 1.0)
const CURRENT = Target("current", 1, 0, 1, 3.0, 1, 2.0, 1.0)
const STRESS = Target("stress", 2, 0, 0, 0.0, 1, 3.0, 1.0)

"""Reproduce the pinned Zhou density, pairing, and global SO(5) Casimir terms."""
function build_terms(nm::Int)
    nf = 4
    s = (nm - 1) / 2
    pair = GetPairingMod(nm, 2, [0 1; 0 0])
    den = GetDensityMod(nm, 2, [1 0; 0 1])
    nn = SingleSegCouple(2, 1, GetDenIntTerms(nm, 2), [0, 0, 0]) +
         SingleSegCouple(2, 2, GetDenIntTerms(nm, 2), [0, 0, 0]) +
         2 * CoupleDecomps([den, den], ConvPsPot(RecoupleAngMom(s, [1]))..., [0 0; 0 0; 0 0])
    dd = SingleSegCouple(2, 1, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
         SingleSegCouple(2, 2, GetPairIntTerms(nm, 2, [0 1; 0 0]), [0, 0, 0]) +
         CoupleDecomps([pair', pair], ConvPsPot(s, [1])..., [2 -2; 0 0; 0 0]) +
         CoupleDecomps([pair, pair'], ConvPsPot(s, [1])..., [-2 2; 0 0; 0 0])
    c2sg = GetC2Terms(nm, 2, :SU) + (nf - 2) / 4 * GetPolTerms(nm, 2)
    c2 = SingleSegCouple(2, 1, c2sg, [0, 0, 0]) +
         SingleSegCouple(2, 2, c2sg, [0, 0, 0]) +
         CoupleDecomps([den, den], ConvPsPot(Dict([2s - l => cross_density_coefficient(nm) for l = 0:2s]))..., [0 0; 0 0; 0 0]) +
         CoupleDecomps([pair', pair], ConvPsPot(Dict([2s - l => -1 for l = 0:2:2s]))..., [2 -2; 0 0; 0 0]) +
         CoupleDecomps([pair, pair'], ConvPsPot(Dict([2s - l => -1 for l = 0:2:2s]))..., [-2 2; 0 0; 0 0])
    return nn, dd, c2
end

mutable struct PreparedBlock
    key::NTuple{3,Int}
    h::Any
    c2::Any
end

mutable struct PreparedScan
    nm::Int
    blocks::Dict{NTuple{3,Int},PreparedBlock}
    targets::Vector{Target}
    density_coeff::Vector{Float64}
    pairing_coeff::Vector{Float64}
    n_density::Int
    previous::Dict{String,Tuple{Float64,Vector{Float64}}}
    restored_points::Int
    new_points::Int
    row_cache_stats::Dict{String,Any}
end

function real_coeff(cpd)
    z = [d.coeff for d in cpd]
    maximum(abs, imag.(z); init=0.0) < 1e-11 || error("Complex channel coefficient in real SO(5) scan")
    return real.(z)
end

"""Build fixed-N spaces, segment operators, composite geometry, and C₂ once."""
function prepare_scan(nm::Int, targets::Vector{Target}; row_cache_mib::Int=256)
    nm >= 3 || error("N must be at least 3")
    row_cache_mib >= 0 || error("row_cache_mib must be nonnegative")
    isempty(targets) && error("At least one target is required")
    all(t -> 0 <= t.sa <= t.sb <= 2 && t.l >= 0 && t.rank >= 1, targets) ||
        error("Targets require 0 ≤ sA ≤ sB ≤ 2, L ≥ 0, rank ≥ 1")
    qnd = [GetNeQNDiag(nm * 2), GetLz2QNDiag(nm, 2), GetFlavQNDiag(nm, 2, [1, -1])]
    sec_pt = stack([[ne1, ((nm + 1) * ne1) % 2, 0] for ne1 = 0:(2 * nm)])
    sec_tot = [2 * nm, 0, 0]
    sgsp = BuildSegSpaces(nm * 2, sec_pt, qnd, GetLzLpTerms(nm, 2),
                          GetC2Terms(nm, 2, :SU), [Float64[s * (s + 1)] for s = 0:2])
    nn, dd, c2 = build_terms(nm)
    # `+` concatenates channels. No channel or geometry depends on g.
    template = nn + dd
    n_density = length(nn)
    density_coeff = real_coeff(nn)
    pairing_coeff = real_coeff(dd)
    sgop_h = Dict{Tuple{Int,Int},Any}()
    sgop_c2 = Dict{Tuple{Int,Int},Any}()
    row_cache = row_cache_mib == 0 ? nothing :
                SegmentOperatorRowCache(row_cache_mib * 1024^2)
    blocks = Dict{NTuple{3,Int},PreparedBlock}()
    for t in targets
        key = (t.sa, t.sb, t.l)
        haskey(blocks, key) && continue
        pair = (t.sa, t.sb)
        spaces = [sgsp[t.sa + 1], sgsp[t.sb + 1]]
        if !haskey(sgop_h, pair)
            sgop_h[pair] = build_segment_operators_with_optional_cache!(
                row_cache, spaces[1], spaces[2], template)
            sgop_c2[pair] = build_segment_operators_with_optional_cache!(
                row_cache, spaces[1], spaces[2], c2)
        end
        cpsp = BuildCompSpace(spaces, sec_tot, 2 * t.l)
        cpsp.dim > 0 || error("Empty target block $key")
        h = BuildCompOperator(cpsp, template, sgop_h[pair])
        cc = BuildCompOperator(cpsp, c2, sgop_c2[pair])
        blocks[key] = PreparedBlock(key, h, cc)
    end
    stats = Dict{String,Any}("enabled"=>row_cache !== nothing,
                             "budget_mib"=>row_cache_mib,
                             "unique_pairs"=>length(sgop_h),
                             "direct_row_requests"=>4*length(sgop_h))
    if row_cache !== nothing
        measured = segment_operator_cache_stats(row_cache)
        for name in propertynames(measured)
            stats[string(name)] = getproperty(measured, name)
        end
    end
    return PreparedScan(nm, blocks, targets, density_coeff, pairing_coeff,
                        n_density, Dict{String,Tuple{Float64,Vector{Float64}}}(),
                        0, 0, stats)
end

function set_g!(scan::PreparedScan, g::Float64)
    isfinite(g) || error("g must be finite")
    for block in values(scan.blocks)
        @views block.h.coeff[1:scan.n_density] .= scan.density_coeff
        @views block.h.coeff[scan.n_density+1:end] .= -g .* scan.pairing_coeff
    end
end

function classify_block(block::PreparedBlock, needed::Vector{Target};
                        nev::Int=10, max_nev::Int=64, eig_tol::Float64=1e-9,
                        c2_tol::Float64=1e-5,
                        cluster_abs_tol::Float64=1e-7,
                        cluster_rel_tol::Float64=1e-8,
                        boundary_residual_tol::Float64=1e-5)
    dim = block.h.cpspd.dim
    n = min(max(nev, maximum(t.rank for t in needed) + 1), dim)
    nlimit = min(max_nev, dim)
    n <= nlimit || error("Initial nev exceeds max_nev in block $(block.key)")
    while true
        # A fixed seed makes independent rebuilding and scan points comparable.
        Random.seed!(0x50_5A + 1000 * block.key[1] + 100 * block.key[2] + block.key[3])
        energies, states = if dim <= 64
            full = eigen(Symmetric(Matrix(block.h; disp_std=false)))
            full.values[1:n], full.vectors[:, 1:n]
        else
            GetEigensystem(block.h, n; issymmetric=true, tol=eig_tol,
                           disp_std=false)
        end
        if !issorted(energies)
            order = sortperm(energies)
            energies = energies[order]
            states = states[:, order]
        end
        k = length(energies)
        k == size(states, 2) || error("Eigensolver energy/vector count mismatch in block $(block.key)")
        k >= 1 || error("Eigensolver returned no states in block $(block.key)")
        labels = Vector{Float64}(undef, length(energies))
        c2res = similar(labels)
        for j in eachindex(energies)
            psi = @view states[:, j]
            w = block.c2 * Vector(psi)
            labels[j] = dot(psi, w)
            # Reuse w; do not allocate w - c*psi or retain every C₂ psi.
            residual_sq = 0.0
            @inbounds for k in eachindex(w)
                residual_sq += abs2(w[k] - labels[j] * psi[k])
            end
            c2res[j] = sqrt(residual_sq) / max(1.0, norm(w))
        end
        selected = Dict{String,Any}()
        for t in needed
            ids = findall(j -> abs(labels[j] - t.c2) <= c2_tol &&
                                c2res[j] <= c2_tol, eachindex(labels))
            if length(ids) >= t.rank
                j = ids[t.rank]
                psi = Vector(@view states[:, j])
                hpsi = block.h * psi
                hres = norm(hpsi - energies[j] * psi) / max(1.0, norm(hpsi))
                selected[t.name] = Dict("energy" => energies[j], "c2" => labels[j],
                                        "c2_residual" => c2res[j],
                                        "h_residual" => hres, "index" => j,
                                        "vector" => psi)
            end
        end
        gap = k >= 2 ? energies[end] - energies[end-1] : Inf
        gap_tolerance = max(cluster_abs_tol,
                            cluster_rel_tol * max(1.0, abs(energies[end])))
        boundary_psi = Vector(@view states[:, end])
        boundary_hpsi = block.h * boundary_psi
        boundary_hres = norm(boundary_hpsi - energies[end] * boundary_psi) /
                        max(1.0, norm(boundary_hpsi))
        solver_shortfall = k < n
        boundary_cluster_open = k < dim &&
                                (k < 2 || !isfinite(gap) || gap <= gap_tolerance)
        boundary_unconverged = !isfinite(boundary_hres) ||
                               boundary_hres > boundary_residual_tol
        selected_at_edge = [t.name for t in needed if k < dim && haskey(selected, t.name) &&
                            selected[t.name]["index"] >= k]
        if length(selected) == length(needed) && !solver_shortfall &&
           isempty(selected_at_edge) && !boundary_cluster_open &&
           !boundary_unconverged
            return selected, Dict("block" => string(block.key), "dim" => dim,
                                  "requested_nev" => n, "returned_nev" => k,
                                  "boundary_gap" => isfinite(gap) ? gap : -1.0,
                                  "boundary_gap_tolerance" => gap_tolerance,
                                  "boundary_h_residual" => boundary_hres,
                                  "boundary_h_residual_tolerance" => boundary_residual_tol,
                                  "boundary_cluster_closed" => true,
                                  "energies" => energies, "c2_values" => labels,
                                  "c2_residuals" => c2res)
        end
        if solver_shortfall || n == nlimit
            missing = [t.name for t in needed if !haskey(selected, t.name)]
            throw(CoverageError(Dict(
                "block" => string(block.key), "dimension" => dim,
                "requested_nev" => n, "returned_nev" => k,
                "solver_shortfall" => solver_shortfall,
                "boundary_gap" => isfinite(gap) ? gap : -1.0,
                "boundary_gap_tolerance" => gap_tolerance,
                "boundary_cluster_open" => boundary_cluster_open,
                "boundary_h_residual" => boundary_hres,
                "boundary_h_residual_tolerance" => boundary_residual_tol,
                "boundary_unconverged" => boundary_unconverged,
                "missing_targets" => missing,
                "edge_targets" => selected_at_edge,
                "raw_energies" => collect(energies),
                "raw_c2_expectations" => collect(labels),
                "raw_c2_residuals" => collect(c2res))))
        end
        n = min(nlimit, max(n + 2, 2 * n))
    end
end

"""Evaluate physical scale targets. H/C₂ residuals are diagnostic gates only."""
function evaluate!(scan::PreparedScan, g::Real; mode::String="paper_stress",
                   nev::Int=10, max_nev::Int=64, eig_tol::Float64=1e-9,
                   c2_tol::Float64=1e-5, residual_tol::Float64=1e-5,
                   overlap_warn::Float64=0.7,
                   cluster_abs_tol::Float64=1e-7,
                   cluster_rel_tol::Float64=1e-8)
    gg = Float64(g)
    set_g!(scan, gg)
    states = Dict{String,Any}()
    windows = Any[]
    for (key, block) in sort(collect(scan.blocks); by=first)
        needed = filter(t -> (t.sa, t.sb, t.l) == key, scan.targets)
        got, window = classify_block(block, needed; nev, max_nev, eig_tol,
                                     c2_tol, cluster_abs_tol, cluster_rel_tol,
                                     boundary_residual_tol=residual_tol)
        merge!(states, got)
        push!(windows, window)
    end
    warnings = String[
        "Within one SO(5) label, rank is reassigned by energy at each g; a same-label branch crossing is not ruled out",
        "Ground energy is from (sA,sB,L)=(0,0,0); all 18 blocks were not compared here",
    ]
    rows = Dict{String,Any}()
    for t in scan.targets
        st = states[t.name]
        st["h_residual"] <= residual_tol ||
            error("H residual exceeds tolerance for $(t.name) at g=$gg")
        st["c2_residual"] <= residual_tol ||
            error("C2 residual exceeds tolerance for $(t.name) at g=$gg")
        psi = st["vector"]
        previous = get(scan.previous, t.name, nothing)
        overlap = previous === nothing ? NaN : abs(dot(previous[2], psi)) /
                  (norm(previous[2]) * norm(psi))
        if isfinite(overlap) && overlap < overlap_warn
            push!(warnings, "Low overlap with previously evaluated g=$(previous[1]) for $(t.name): $overlap; rank-by-energy may switch at a crossing")
        end
        scan.previous[t.name] = (gg, psi)
        rows[t.name] = Dict("energy" => st["energy"], "c2" => st["c2"],
                            "c2_residual" => st["c2_residual"],
                            "h_residual" => st["h_residual"],
                            "eigensolver_index" => st["index"],
                            "overlap_previous_evaluation" => overlap,
                            "previous_evaluated_g" => previous === nothing ? NaN : previous[1])
    end
    if scan.restored_points > 0
        push!(warnings, "Overlap with restored points is unavailable because eigenvectors are not checkpointed; state identity across the restart is unverified")
    end
    e0 = rows["ground"]["energy"]
    ej = rows["current"]["energy"]
    scale_gap = ej - e0
    scale_gap > 0 || error("Current gap is nonpositive at g=$gg")
    for t in scan.targets
        rows[t.name]["delta_from_current"] = 2 * (rows[t.name]["energy"] - e0) / scale_gap
    end
    if mode == "paper_stress"
        objective = rows["stress"]["delta_from_current"] - 3.0
    elseif mode == "weighted_spectrum"
        fit = filter(t -> t.name != "current" && isfinite(t.delta), scan.targets)
        isempty(fit) && error("weighted_spectrum needs finite target dimensions")
        total_weight = sum(t.weight for t in fit)
        total_weight > 0 || error("Fit weights must have positive sum")
        objective = sqrt(sum(t.weight * (rows[t.name]["delta_from_current"] - t.delta)^2
                             for t in fit) / total_weight)
    else
        error("Unknown mode: $mode")
    end
    return Dict("g" => gg, "mode" => mode, "objective" => objective,
                "current_gap" => scale_gap, "states" => rows,
                "windows" => windows, "warnings" => warnings,
                "state_identity_policy" => "lowest energy by SO(5) label and rank; overlap is diagnostic only",
                "global_ground_verified" => false)
end

function scan!(scan::PreparedScan, cfg::AbstractDict;
               store::Union{Nothing,CheckpointStore}=nothing,
               after_new_point::Function=(_ -> nothing))
    mode = String(get(cfg, "mode", "paper_stress"))
    kw = (nev=Int(get(cfg, "nev", 10)), max_nev=Int(get(cfg, "max_nev", 64)),
          eig_tol=Float64(get(cfg, "eig_tol", 1e-9)),
          c2_tol=Float64(get(cfg, "c2_tol", 1e-5)),
          residual_tol=Float64(get(cfg, "residual_tol", 1e-5)),
          overlap_warn=Float64(get(cfg, "overlap_warn", 0.7)),
          cluster_abs_tol=Float64(get(cfg, "cluster_abs_tol", 1e-7)),
          cluster_rel_tol=Float64(get(cfg, "cluster_rel_tol", 1e-8)))
    all(v -> isfinite(v) && v > 0,
        (kw.eig_tol, kw.c2_tol, kw.residual_tol,
         kw.cluster_abs_tol, kw.cluster_rel_tol)) ||
        error("Solver, Casimir, residual, and cluster tolerances must be finite and positive")
    points = Any[]
    current_points = Dict{String,Any}()
    previous_output = store === nothing ? nothing : read_previous_output(store)
    failures = Any[]
    if previous_output !== nothing
        append!(failures, get(previous_output, "previous_failures", Any[]))
        if get(previous_output, "status", "") == "failed" &&
           haskey(previous_output, "failure")
            push!(failures, previous_output["failure"])
        end
    end
    function progress(status::String; failure=nothing)
        store === nothing && return
        snapshot = Dict{String,Any}(
            "format_version"=>SO5GCheckpoint.FORMAT_VERSION,
            "physics_fingerprint"=>store.physics_fingerprint,
            "plan_fingerprint"=>store.plan_fingerprint,
            "physical_sha256"=>store.physical_sha256,
            "plan_sha256"=>store.plan_sha256,
            "input_config_sha256"=>store.input_config_sha256,
            "source_sha256"=>store.source_sha256,
            "status"=>status, "N"=>scan.nm, "mode"=>mode,
            "experimental"=>true, "global_ground_verified"=>false,
            "row_cache_stats"=>scan.row_cache_stats,
            "restored_point_count"=>scan.restored_points,
            "new_point_count"=>scan.new_points,
            "points"=>points, "previous_failures"=>failures)
        failure === nothing || (snapshot["failure"] = failure)
        write_toml_atomic(store.output, snapshot)
    end
    function record(g)
        gg = Float64(g)
        key = bitstring(gg)
        if haskey(current_points, key)
            point = current_points[key]
            push!(points, point)
            progress("running")
            return point
        end
        try
            point = store === nothing ? nothing : load_point(store, gg)
            restored = point !== nothing
            if point === nothing
                point = evaluate!(scan, gg; mode, kw...)
                store === nothing || save_point!(store, point)
                scan.new_points += 1
            else
                point["mode"] == mode || error("Completed g=$gg checkpoint has the wrong objective mode")
                scan.restored_points += 1
            end
            current_points[key] = point
            push!(points, point)
            progress("running")
            if !restored
                after_new_point(point)
            end
            return point
        catch err
            failure = err isa CoverageError ? copy(err.detail) :
                      Dict{String,Any}("error"=>sprint(showerror,err))
            failure["g"] = gg
            progress("failed"; failure)
            rethrow()
        end
    end
    if haskey(cfg, "g_values")
        isempty(cfg["g_values"]) && error("g_values must not be empty")
        for g in cfg["g_values"]
            record(g)
        end
    elseif haskey(cfg, "g_bracket")
        a, b = Float64.(cfg["g_bracket"])
        a < b || error("g_bracket must be increasing")
        max_evals = Int(get(cfg, "max_evals", 16))
        g_tol = Float64(get(cfg, "g_tolerance", 1e-4))
        max_evals >= (mode == "paper_stress" ? 2 : 4) ||
            error("max_evals is too small for the selected bracket method")
        g_tol > 0 || error("g_tolerance must be positive")
        pa = record(a)
        pb = record(b)
        if mode == "paper_stress"
            if sign(pa["objective"]) == sign(pb["objective"])
                message = "Paper stress root is not bracketed: F(a)=$(pa["objective"]), F(b)=$(pb["objective"])"
                progress("failed"; failure=Dict("error"=>message))
                error(message)
            end
            while length(points) < max_evals && b-a > g_tol
                m = (a+b)/2
                pm = record(m)
                if sign(pa["objective"]) == sign(pm["objective"])
                    a, pa = m, pm
                else
                    b, pb = m, pm
                end
            end
        else
            # Golden-section search for a positive physical fit residual.
            phi = (sqrt(5)-1)/2
            c, d = b-phi*(b-a), a+phi*(b-a)
            pc = record(c)
            pd = record(d)
            while length(points) < max_evals && b-a > g_tol
                if pc["objective"] <= pd["objective"]
                    b, d, pd = d, c, pc
                    c = b-phi*(b-a)
                    pc = record(c)
                else
                    a, c, pc = c, d, pd
                    d = a+phi*(b-a)
                    pd = record(d)
                end
            end
        end
    else
        error("Provide g_values or g_bracket")
    end
    best = argmin([mode == "paper_stress" ? abs(p["objective"]) : p["objective"] for p in points])
    result = Dict{String,Any}(
                "status"=>"complete", "N" => scan.nm, "mode" => mode,
                "experimental"=>true, "global_ground_verified"=>false,
                "row_cache_stats"=>scan.row_cache_stats,
                "ground_scope"=>"lowest SO(5) singlet in (sA,sB,L)=(0,0,0); global lowest among all 18 blocks not independently established",
                "state_identity_policy"=>"rank by energy within C2 label; overlaps only warn and never determine the objective",
                "restored_point_count"=>scan.restored_points,
                "new_point_count"=>scan.new_points,
                "previous_failures"=>failures,
                "objective_definition" => mode == "paper_stress" ?
                    "2*(E_stress-E_ground)/(E_current-E_ground)-3" :
                    "sqrt(sum(weight*(Delta-target)^2)/sum(weight)); Delta=2*(E-E_ground)/(E_current-E_ground)",
                "numerical_residuals_are_not_fit_objectives" => true,
                "best_evaluated_g" => points[best]["g"],
                "points" => points)
    if store !== nothing
        result["format_version"] = SO5GCheckpoint.FORMAT_VERSION
        result["physics_fingerprint"] = store.physics_fingerprint
        result["plan_fingerprint"] = store.plan_fingerprint
        result["physical_sha256"] = store.physical_sha256
        result["plan_sha256"] = store.plan_sha256
        result["input_config_sha256"] = store.input_config_sha256
        result["source_sha256"] = store.source_sha256
    end
    return result
end

function run_config(config_path::AbstractString, output_path::AbstractString)
    cfg = TOML.parsefile(config_path)
    store = open_store(config_path, output_path)
    previous_output = read_previous_output(store)
    if previous_output !== nothing && get(previous_output, "status", "") == "complete"
        haskey(previous_output, "best_evaluated_g") &&
            !isempty(previous_output["points"]) ||
            error("Completed output has no verified scan points")
        if haskey(cfg, "g_values")
            actual = Float64[p["g"] for p in previous_output["points"]]
            expected = Float64.(cfg["g_values"])
            actual == expected || error("Completed output does not cover the configured g grid")
        end
        for point in previous_output["points"]
            saved = load_point(store, Float64(point["g"]))
            saved === nothing && error("Completed output has a missing per-g checkpoint")
            saved["objective"] == point["objective"] ||
                error("Completed output differs from its per-g checkpoint")
        end
        any(p -> p["g"] == previous_output["best_evaluated_g"],
            previous_output["points"]) ||
            error("Completed output best g is absent from its point list")
        return previous_output
    end
    mode = String(get(cfg, "mode", "paper_stress"))
    targets = Target[GROUND, CURRENT]
    if mode == "paper_stress"
        push!(targets, STRESS)
    elseif mode == "weighted_spectrum"
        fit_targets = get(cfg, "fit_targets", Any[])
        isempty(fit_targets) && error("weighted_spectrum requires fit_targets")
        append!(targets, target_from_dict.(fit_targets))
        all(t -> isfinite(t.delta) && isfinite(t.weight) && t.weight >= 0,
            targets[3:end]) || error("Fit target dimensions and weights must be finite; weights must be nonnegative")
    else
        error("Unknown mode: $mode")
    end
    length(unique(t.name for t in targets)) == length(targets) ||
        error("Target names must be unique")
    cache_mib = Int(get(cfg, "segment_cache_mib", 256))
    scan = prepare_scan(Int(cfg["N"]), targets; row_cache_mib=cache_mib)
    result = scan!(scan, cfg; store)
    write_toml_atomic(output_path, result)
    return result
end

end # module
