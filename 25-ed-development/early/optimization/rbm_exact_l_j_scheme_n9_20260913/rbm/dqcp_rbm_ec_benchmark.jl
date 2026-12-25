#!/usr/bin/env julia

# Certified N=9 reduced-basis / eigenvector-continuation benchmark for the
# four-flavour, half-filled SO(5) DQCP Hamiltonian. Full-space matrices remain
# sparse FuzzifiED OpMat objects; Matrix(...) is never called on them.

using FuzzifiED
using LinearAlgebra
using Printf
using Random
using Serialization
using SHA
using Statistics
using TOML

include(joinpath(@__DIR__, "RBMCore.jl"))
using .RBMCore

const DQCP_SOURCE = get(
    ENV, "DQCP_KPROJ_SOURCE",
    normpath(joinpath(
        @__DIR__, "..", "..", "science_first_repo_20260910",
        "dqcp_reproduction", "dqcp_k_projection", "dqcp_k_projection.jl",
    )),
)
isfile(DQCP_SOURCE) || error("missing authoritative DQCP source: $DQCP_SOURCE")
include(DQCP_SOURCE)

FuzzifiED.ElementType = Float64
FuzzifiED.SilentStd = true

const BENCHMARK_SCHEMA = "dqcp-rbm-ec-benchmark/v1"
const CACHE_SCHEMA = "dqcp-full-spectrum-kk/v1"
const EXPECTED_N9_DIMENSION = 942_277
const EXPECTED_N9_CONFIGURATIONS = 29_549_824
const EXPECTED_N9_TUNED_V = -0.9150
const EXPECTED_SECTOR_LABELS = [1, 1, 1, 1, 1]
const EXPECTED_SECTOR_TAG = "q00_P+_W+++_Ry+"

mutable struct AffineSparseOperator
    matrix::OpMat{Float64}
    coefficients0::Vector{Float64}
    coefficients1::Vector{Float64}
    active_c0::Float64
    active_c1::Float64
end

function activate!(op::AffineSparseOperator, c0::Real, c1::Real)
    c0f, c1f = Float64(c0), Float64(c1)
    @inbounds @simd for i in eachindex(op.matrix.elval)
        op.matrix.elval[i] = c0f * op.coefficients0[i] + c1f * op.coefficients1[i]
    end
    op.active_c0 = c0f
    op.active_c1 = c1f
    return op
end

apply0(op::AffineSparseOperator, states) = (activate!(op, 1.0, 0.0); op.matrix * states)
apply1(op::AffineSparseOperator, states) = (activate!(op, 0.0, 1.0); op.matrix * states)
applyat(op::AffineSparseOperator, coupling, states) =
    (activate!(op, 1.0, coupling); op.matrix * states)

"""Merge two lower-triangle CSC OpMat structures into one mutable affine OpMat."""
function merge_affine_matrices(h0::OpMat{Float64}, h1::OpMat{Float64})
    h0.dimd == h1.dimd && h0.dimf == h1.dimf || error("affine matrix dimension mismatch")
    h0.sym_q == h1.sym_q || error("affine matrix symmetry-storage mismatch")
    columns = h0.dimd
    colptr = Vector{Int64}(undef, columns + 1)
    rowid = Int64[]
    coefficients0 = Float64[]
    coefficients1 = Float64[]
    sizehint!(rowid, h0.nel + h1.nel)
    sizehint!(coefficients0, h0.nel + h1.nel)
    sizehint!(coefficients1, h0.nel + h1.nel)
    colptr[1] = 1
    for column in 1:columns
        i, iend = h0.colptr[column], h0.colptr[column + 1] - 1
        j, jend = h1.colptr[column], h1.colptr[column + 1] - 1
        while i <= iend || j <= jend
            row0 = i <= iend ? h0.rowid[i] : typemax(Int64)
            row1 = j <= jend ? h1.rowid[j] : typemax(Int64)
            row = min(row0, row1)
            value0 = row0 == row ? h0.elval[i] : 0.0
            value1 = row1 == row ? h1.elval[j] : 0.0
            row0 == row && (i += 1)
            row1 == row && (j += 1)
            if value0 != 0.0 || value1 != 0.0
                push!(rowid, row)
                push!(coefficients0, value0)
                push!(coefficients1, value1)
            end
        end
        colptr[column + 1] = length(rowid) + 1
    end
    matrix = OpMat{Float64}(
        h0.dimd, h0.dimf, h0.sym_q, length(rowid), colptr, rowid,
        copy(coefficients0),
    )
    return AffineSparseOperator(matrix, coefficients0, coefficients1, 1.0, 0.0)
end

function sha256_file(path::AbstractString)
    context = SHA2_256_CTX()
    open(path, "r") do stream
        while !eof(stream)
            update!(context, read(stream, 1024 * 1024))
        end
    end
    return bytes2hex(digest!(context))
end

peak_rss_bytes() = Int(Sys.maxrss())

function require_keys(table, names, label)
    for name in names
        haskey(table, name) || error("$label lacks required key '$name'")
    end
end

function parse_bool(name, raw)
    value = lowercase(strip(raw))
    value in ("1", "true", "yes") && return true
    value in ("0", "false", "no") && return false
    error("$name must be true or false")
end

function parse_cli(args)
    opts = Dict(
        "config" => joinpath(@__DIR__, "benchmark_n9.toml"),
        "outdir" => "",
        "initial-cache" => "",
        "skip-cache" => "false",
        "dry-run" => "false",
        "full-ed-scan" => "",
    )
    for arg in args
        startswith(arg, "--") || error("unknown positional argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("use --name=value syntax: $arg")
        haskey(opts, pair[1]) || error("unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    return (
        config=abspath(opts["config"]),
        outdir=isempty(opts["outdir"]) ? nothing : abspath(opts["outdir"]),
        initial_cache=isempty(opts["initial-cache"]) ? nothing : abspath(opts["initial-cache"]),
        skip_cache=parse_bool("--skip-cache", opts["skip-cache"]),
        dry_run=parse_bool("--dry-run", opts["dry-run"]),
        full_ed_scan=isempty(opts["full-ed-scan"]) ? nothing :
            parse_bool("--full-ed-scan", opts["full-ed-scan"]),
    )
end

function load_config(cli)
    isfile(cli.config) || error("missing config: $(cli.config)")
    raw = TOML.parsefile(cli.config)
    require_keys(raw, [
        "schema", "nm", "nf", "ne", "sector_tag", "sector_labels",
        "expected_basis_dimension", "expected_configuration_count", "initial_v",
        "query_grid", "candidate_grid", "holdout_grid", "ec_target_states",
        "ec_snapshot_states", "ground_max_blocks", "ec_max_blocks", "eig_tol",
        "residual_tol", "affine_tol", "orthogonality_tol", "condition_limit",
        "rank_drop_tol", "ncv_padding", "ncv_factor", "num_threads",
        "online_timing_repeats", "run_full_ed_scan", "seed", "outdir", "cache",
    ], "benchmark config")
    raw["schema"] == BENCHMARK_SCHEMA || error("wrong benchmark schema")
    nm, nf, ne = Int(raw["nm"]), Int(raw["nf"]), Int(raw["ne"])
    nf == 4 && ne == 2nm || error("benchmark must be four-flavour and half-filled")
    labels = Int.(raw["sector_labels"])
    labels == EXPECTED_SECTOR_LABELS || error("wrong discrete symmetry sector labels")
    String(raw["sector_tag"]) == EXPECTED_SECTOR_TAG || error("wrong sector tag")
    query = Float64.(raw["query_grid"])
    candidates = Float64.(raw["candidate_grid"])
    holdouts = Float64.(raw["holdout_grid"])
    issorted(query) && length(unique(query)) == length(query) || error("query grid must be sorted and unique")
    all(v -> any(isapprox(v, q; atol=1e-13, rtol=0) for q in query), candidates) ||
        error("candidate grid must be a subset of the query grid")
    all(v -> first(query) < v < last(query), holdouts) ||
        error("holdouts must lie strictly inside the query interval")
    all(v -> all(!isapprox(v, h; atol=1e-13, rtol=0) for h in holdouts), candidates) ||
        error("holdouts must be off the greedy candidate grid")
    initial_v = Float64(raw["initial_v"])
    any(isapprox(initial_v, v; atol=1e-13, rtol=0) for v in candidates) ||
        error("initial_v must be on the candidate grid")
    cache = raw["cache"]
    require_keys(cache, [
        "required_for_n9", "path", "sha256", "basis_sha256", "state_count",
        "coupling",
    ], "cache config")
    outdir = isnothing(cli.outdir) ? abspath(String(raw["outdir"])) : cli.outdir
    cache_path = isnothing(cli.initial_cache) ? String(cache["path"]) : cli.initial_cache
    full_ed_scan = isnothing(cli.full_ed_scan) ? Bool(raw["run_full_ed_scan"]) : cli.full_ed_scan
    result = (
        source_path=cli.config, raw=raw, nm=nm, nf=nf, ne=ne,
        sector_tag=String(raw["sector_tag"]), sector_labels=labels,
        expected_basis_dimension=Int(raw["expected_basis_dimension"]),
        expected_configuration_count=Int(raw["expected_configuration_count"]),
        initial_v=initial_v, query_grid=query, candidate_grid=candidates,
        holdout_grid=holdouts, ec_target_states=Int(raw["ec_target_states"]),
        ec_snapshot_states=Int(raw["ec_snapshot_states"]),
        ground_max_blocks=Int(raw["ground_max_blocks"]),
        ec_max_blocks=Int(raw["ec_max_blocks"]), eig_tol=Float64(raw["eig_tol"]),
        residual_tol=Float64(raw["residual_tol"]),
        affine_tol=Float64(raw["affine_tol"]),
        orthogonality_tol=Float64(raw["orthogonality_tol"]),
        condition_limit=Float64(raw["condition_limit"]),
        rank_drop_tol=Float64(raw["rank_drop_tol"]),
        ncv_padding=Int(raw["ncv_padding"]), ncv_factor=Int(raw["ncv_factor"]),
        num_threads=Int(raw["num_threads"]),
        online_timing_repeats=Int(raw["online_timing_repeats"]),
        run_full_ed_scan=full_ed_scan, seed=Int(raw["seed"]), outdir=outdir,
        cache_required=Bool(cache["required_for_n9"]) && !cli.skip_cache,
        cache_enabled=!cli.skip_cache, cache_path=cache_path,
        cache_sha256=lowercase(String(cache["sha256"])),
        cache_basis_sha256=lowercase(String(cache["basis_sha256"])),
        cache_state_count=Int(cache["state_count"]),
        cache_coupling=Float64(cache["coupling"]), dry_run=cli.dry_run,
    )
    result.ec_target_states >= 2 || error("EC must target at least two states")
    result.ec_snapshot_states >= result.ec_target_states || error("EC snapshot block is too small")
    result.ground_max_blocks >= 2 && result.ec_max_blocks >= 2 || error("too few greedy blocks")
    result.eig_tol > 0 && result.residual_tol > 0 || error("non-positive tolerance")
    result.eig_tol <= result.residual_tol / 10 || error("eigensolver tolerance must be at least 10x tighter than certificate gate")
    result.online_timing_repeats >= 3 || error("timing requires at least three repeats")
    if nm == 9
        result.expected_basis_dimension == EXPECTED_N9_DIMENSION || error("N=9 dimension contract changed")
        result.expected_configuration_count == EXPECTED_N9_CONFIGURATIONS || error("N=9 configuration contract changed")
        isapprox(result.initial_v, EXPECTED_N9_TUNED_V; atol=1e-14, rtol=0) ||
            error("N=9 initial point must be the tuned cache coupling")
    end
    return result
end

function build_workspace(config)
    started = time_ns()
    spec = dqcp_model_spec(config.nm, 1.0, config.initial_v)
    assert_dqcp_model(spec)
    spec.nf == config.nf && spec.ne == config.ne || error("model/config particle contract mismatch")
    qnd = dqcp_qnd(config.nm)
    qnf = dqcp_qnf(config.nm)
    cfs = Confs(4config.nm, [config.ne, 0, 0, 0], qnd)
    basis = Basis(cfs, config.sector_labels, qnf)
    cfs.ncf == config.expected_configuration_count || error(
        "configuration count $(cfs.ncf) != expected $(config.expected_configuration_count)",
    )
    basis.dim == config.expected_basis_dimension || error(
        "basis dimension $(basis.dim) != expected $(config.expected_basis_dimension)",
    )
    density_terms = SimplifyTerms(GetDenIntTerms(config.nm, config.nf, [1.0]))
    pair_terms = SimplifyTerms(GetPairIntTerms(config.nm, config.nf, [1.0], spec.omega))
    h0 = OpMat(Operator(basis, density_terms); num_th=config.num_threads, disp_std=false)
    h1 = OpMat(Operator(basis, pair_terms); num_th=config.num_threads, disp_std=false)
    affine = merge_affine_matrices(h0, h1)
    nnz0, nnz1 = h0.nel, h1.nel
    h0 = nothing
    h1 = nothing
    GC.gc()
    return (
        spec=spec, cfs=cfs, basis=basis, density_terms=density_terms,
        pair_terms=pair_terms, affine=affine, nnz0=nnz0, nnz1=nnz1,
        setup_seconds=(time_ns() - started) / 1e9,
        peak_rss_bytes=peak_rss_bytes(),
    )
end

function basis_digest(nm, labels, dimension)
    return bytes2hex(sha256("$CACHE_SCHEMA|$nm|$(join(labels, ','))|$dimension"))
end

function cache_labels(payload)
    sector = getproperty(payload, :sector)
    required = (:particle_hole, :cartan_x1, :cartan_x2, :exchange_x, :rotation_y)
    all(name -> hasproperty(sector, name), required) || error("cache sector metadata is incomplete")
    return Int[
        sector.particle_hole, sector.cartan_x1, sector.cartan_x2,
        sector.exchange_x, sector.rotation_y,
    ]
end

function load_initial_cache(config, basis_dimension)
    if !config.cache_enabled
        return nothing
    end
    if !isfile(config.cache_path)
        config.cache_required && error("required N=9 initial cache is absent: $(config.cache_path)")
        @warn "optional initial cache absent; midpoint will be recomputed" path=config.cache_path
        return nothing
    end
    digest = sha256_file(config.cache_path)
    digest == config.cache_sha256 || error("initial-cache SHA256 mismatch")
    payload = open(deserialize, config.cache_path)
    required = (
        :schema_version, :model_id, :cache_kind, :nm, :nf, :ne, :u0, :v0,
        :sector, :basis_dim, :state_count, :levels,
    )
    all(name -> hasproperty(payload, name), required) || error("incomplete cache payload")
    payload.schema_version == 1 && payload.model_id == MODEL_ID || error("wrong cache identity")
    payload.cache_kind == "zero_generalized" || error("wrong cache kind")
    payload.nm == config.nm && payload.nf == 4 && payload.ne == 2config.nm ||
        error("cache model/particle mismatch")
    payload.u0 == 1.0 && isapprox(payload.v0, config.cache_coupling; atol=1e-14, rtol=0) ||
        error("cache coupling mismatch")
    labels = cache_labels(payload)
    labels == config.sector_labels || error("cache sector labels do not match benchmark basis")
    payload.basis_dim == basis_dimension || error("cache basis dimension mismatch")
    basis_digest(config.nm, labels, basis_dimension) == config.cache_basis_sha256 ||
        error("cache basis-contract SHA256 mismatch")
    payload.state_count == config.cache_state_count == length(payload.levels) ||
        error("cache state-count mismatch")
    order = sortperm(Float64[getproperty(level, :energy) for level in payload.levels])
    needed = config.ec_snapshot_states
    length(order) >= needed || error("cache has too few states for EC snapshot block")
    chosen = payload.levels[order[1:needed]]
    states = Matrix{Float64}(undef, basis_dimension, needed)
    energies = Float64[]
    metadata = NamedTuple[]
    for (column, level) in enumerate(chosen)
        for name in (:state_index, :energy, :ell, :l2, :c2, :h_residual, :l2_residual, :c2_residual, :state)
            hasproperty(level, name) || error("cache level lacks $name")
        end
        raw = level.state
        length(raw) == basis_dimension || error("cache state length mismatch")
        maximum(abs, imag.(raw)) <= 1e-13 || error("Float64 benchmark received a complex cache state")
        states[:, column] = real.(raw)
        state_norm = norm(states[:, column])
        isfinite(state_norm) && abs(state_norm - 1) <= 1e-8 || error("cache state norm gate failed")
        states[:, column] ./= state_norm
        energy = Float64(level.energy)
        residual = Float64(level.h_residual)
        all(isfinite, states[:, column]) && isfinite(energy) && isfinite(residual) ||
            error("non-finite cache state")
        residual <= config.residual_tol || error("stored cache residual exceeds gate")
        push!(energies, energy)
        push!(metadata, (
            state_index=Int(level.state_index), energy=energy, ell=Int(level.ell),
            l2=Float64(level.l2), c2=Float64(level.c2),
            h_residual=residual, l2_residual=Float64(level.l2_residual),
            c2_residual=Float64(level.c2_residual),
        ))
    end
    payload = nothing
    GC.gc()
    return (
        path=config.cache_path, sha256=digest, basis_sha256=config.cache_basis_sha256,
        coupling=config.cache_coupling, energies=energies, states=states,
        metadata=metadata, state_count=config.cache_state_count,
    )
end

function validate_cache_action(cache, workspace, config)
    isnothing(cache) && return (
        used=false, max_energy_error=0.0, max_residual=0.0,
        max_orthogonality_error=0.0, pass=true,
    )
    image = applyat(workspace.affine, cache.coupling, cache.states)
    rayleigh = [dot(cache.states[:, i], image[:, i]) for i in axes(cache.states, 2)]
    residuals = [
        norm(image[:, i] - rayleigh[i] * cache.states[:, i]) /
        max(norm(image[:, i]), abs(rayleigh[i]), 1.0) for i in axes(cache.states, 2)
    ]
    orthogonality_error = opnorm(cache.states' * cache.states - I, Inf)
    energy_error = maximum(abs.(rayleigh .- cache.energies))
    pass = energy_error <= 1e-9 && maximum(residuals) <= config.residual_tol &&
        orthogonality_error <= 1e-8
    return (
        used=true, max_energy_error=energy_error, max_residual=maximum(residuals),
        max_orthogonality_error=orthogonality_error, pass=pass,
    )
end

function affine_equivalence(workspace, config)
    couplings = [first(config.query_grid), last(config.query_grid)]
    length(unique(couplings)) == 2 || error("affine validation needs two distinct couplings")
    rng = MersenneTwister(config.seed)
    errors = Float64[]
    probe_couplings = Float64[]
    direct_nnz = Int[]
    for coupling in couplings
        direct = OpMat(
            Operator(
                workspace.basis,
                SimplifyTerms(workspace.density_terms + coupling * workspace.pair_terms),
            ); num_th=config.num_threads, disp_std=false,
        )
        push!(direct_nnz, direct.nel)
        for _ in 1:2
            probe = randn(rng, workspace.basis.dim)
            probe ./= norm(probe)
            direct_image = direct * probe
            affine_image = applyat(workspace.affine, coupling, probe)
            push!(errors, norm(direct_image - affine_image) / max(norm(direct_image), eps()))
            push!(probe_couplings, coupling)
        end
        direct = nothing
        GC.gc()
    end
    maximum(errors) <= config.affine_tol || error(
        "affine-action equivalence failed: $(maximum(errors)) > $(config.affine_tol)",
    )
    return (
        couplings=couplings, probe_couplings=probe_couplings,
        probe_count=length(errors), errors=errors,
        max_relative_error=maximum(errors), direct_nnz=direct_nnz,
        peak_rss_bytes=peak_rss_bytes(),
    )
end

function solve_exact(workspace, coupling, nstates, config; initvec=nothing)
    started = time_ns()
    activate!(workspace.affine, 1.0, coupling)
    ncv = min(
        max(config.ncv_factor * nstates, nstates + config.ncv_padding),
        workspace.basis.dim,
    )
    values, vectors = if isnothing(initvec)
        GetEigensystem(
            workspace.affine.matrix, nstates; tol=config.eig_tol, ncv=ncv,
            num_th=config.num_threads, disp_std=false,
        )
    else
        guess = Vector{Float64}(initvec)
        guess ./= norm(guess)
        GetEigensystem(
            workspace.affine.matrix, nstates; tol=config.eig_tol, ncv=ncv,
            initvec=guess, num_th=config.num_threads, disp_std=false,
        )
    end
    order = sortperm(real.(values))
    energies = Float64.(real.(values[order]))
    states = Matrix{Float64}(real.(vectors[:, order]))
    for column in eachcol(states)
        column ./= norm(column)
    end
    all(isfinite, energies) && all(isfinite, states) || error("non-finite exact eigensystem")
    image = workspace.affine.matrix * states
    residual_absolute = [
        norm(image[:, i] - energies[i] * states[:, i]) for i in eachindex(energies)
    ]
    residual_normalized = [
        residual_absolute[i] / max(norm(image[:, i]), abs(energies[i]), 1.0)
        for i in eachindex(energies)
    ]
    orthogonality_error = opnorm(states' * states - I, Inf)
    maximum(residual_normalized) <= config.residual_tol || error(
        "exact residual $(maximum(residual_normalized)) exceeds $(config.residual_tol)",
    )
    orthogonality_error <= 1e-8 || error("exact eigenspace lost orthogonality")
    return (
        coupling=Float64(coupling), energies=energies, states=states,
        residual_absolute=residual_absolute, residual_normalized=residual_normalized,
        orthogonality_error=orthogonality_error, ncv=ncv,
        seconds=(time_ns() - started) / 1e9, peak_rss_bytes=peak_rss_bytes(),
    )
end

function snapshot_block(cache, workspace, coupling, snapshot_states, config; initvec=nothing)
    if !isnothing(cache) && isapprox(coupling, cache.coupling; atol=1e-13, rtol=0)
        return (
            coupling=cache.coupling, energies=cache.energies[1:snapshot_states],
            states=cache.states[:, 1:snapshot_states],
            residual_normalized=[row.h_residual for row in cache.metadata[1:snapshot_states]],
            source="validated_cache", seconds=0.0, peak_rss_bytes=peak_rss_bytes(),
        )
    end
    exact = solve_exact(workspace, coupling, snapshot_states, config; initvec=initvec)
    return merge(exact, (source="full_ed",))
end

function train_greedy(
    method, workspace, cache, config; target_states, snapshot_states, max_blocks,
)
    started = time_ns()
    Q = zeros(Float64, workspace.basis.dim, 0)
    snapshots = NamedTuple[]
    history = NamedTuple[]
    block = snapshot_block(cache, workspace, config.initial_v, snapshot_states, config)
    Q, accepted, innovations = append_orthonormal_block(
        Q, block.states; drop_tol=config.rank_drop_tol,
    )
    for i in eachindex(accepted)
        push!(snapshots, (
            method=method, block=1, coupling=config.initial_v, state_index=i,
            source=block.source, energy=block.energies[i], accepted=accepted[i],
            relative_innovation=innovations[i], exact_residual=block.residual_normalized[i],
            exact_seconds=block.seconds, peak_rss_bytes=block.peak_rss_bytes,
        ))
    end
    snapshot_points = [config.initial_v]
    exact_seconds = block.seconds
    final_model = nothing
    converged = false
    for iteration in 1:max_blocks
        model = build_reduced_model(
            states -> apply0(workspace.affine, states),
            states -> apply1(workspace.affine, states), Q,
        )
        worst_v = config.initial_v
        worst_residual = -Inf
        for coupling in config.candidate_grid
            prediction = ritz(model, coupling, target_states)
            metric = maximum(prediction.residual_normalized)
            if metric > worst_residual
                worst_v, worst_residual = coupling, metric
            end
        end
        push!(history, (
            method=method, iteration=iteration, rank=size(Q, 2),
            snapshot_blocks=length(snapshot_points), worst_coupling=worst_v,
            max_certified_residual=worst_residual,
        ))
        final_model = model
        if worst_residual <= config.residual_tol
            converged = true
            break
        end
        length(snapshot_points) >= max_blocks && break
        any(isapprox(worst_v, point; atol=1e-13, rtol=0) for point in snapshot_points) && break
        prediction = ritz(model, worst_v, target_states)
        block = snapshot_block(
            cache, workspace, worst_v, snapshot_states, config;
            initvec=prediction.states[:, 1],
        )
        old_rank = size(Q, 2)
        Q, accepted, innovations = append_orthonormal_block(
            Q, block.states; drop_tol=config.rank_drop_tol,
        )
        exact_seconds += block.seconds
        push!(snapshot_points, worst_v)
        for i in eachindex(accepted)
            push!(snapshots, (
                method=method, block=length(snapshot_points), coupling=worst_v,
                state_index=i, source=block.source, energy=block.energies[i],
                accepted=accepted[i], relative_innovation=innovations[i],
                exact_residual=block.residual_normalized[i],
                exact_seconds=block.seconds, peak_rss_bytes=block.peak_rss_bytes,
            ))
        end
        size(Q, 2) > old_rank || break
    end
    final_model = build_reduced_model(
        states -> apply0(workspace.affine, states),
        states -> apply1(workspace.affine, states), Q,
    )
    worst_query_residual = maximum(
        maximum(ritz(final_model, coupling, target_states).residual_normalized)
        for coupling in config.query_grid
    )
    diagnostics = orthogonality_diagnostics(Q)
    return (
        method=method, model=final_model, snapshots=snapshots, history=history,
        snapshot_points=snapshot_points, exact_seconds=exact_seconds,
        training_seconds=(time_ns() - started) / 1e9,
        target_states=target_states, snapshot_states=snapshot_states,
        rank=size(Q, 2), converged=converged,
        worst_query_residual=worst_query_residual,
        orthogonality=diagnostics, peak_rss_bytes=peak_rss_bytes(),
    )
end

function reduced_scan(training, config)
    rows = NamedTuple[]
    for coupling in config.query_grid
        prediction = ritz(training.model, coupling, training.target_states)
        for index in eachindex(prediction.energies)
            push!(rows, (
                method=training.method, coupling=coupling, state_index=index,
                energy=prediction.energies[index],
                residual_absolute=prediction.residual_absolute[index],
                residual_normalized=prediction.residual_normalized[index],
            ))
        end
    end
    timing = online_timing(config.online_timing_repeats) do
        checksum = 0.0
        for coupling in config.query_grid
            prediction = ritz(training.model, coupling, training.target_states)
            checksum += sum(prediction.energies) + sum(prediction.residual_normalized)
        end
        checksum
    end
    return rows, timing
end

function exact_ground_scan(workspace, config)
    rows = NamedTuple[]
    timings = NamedTuple[]
    guess = nothing
    for coupling in config.query_grid
        exact = solve_exact(workspace, coupling, 1, config; initvec=guess)
        push!(rows, (
            method="sparse_full_ed_ground_scan", coupling=coupling,
            state_index=1, energy=exact.energies[1],
            residual_absolute=exact.residual_absolute[1],
            residual_normalized=exact.residual_normalized[1],
        ))
        push!(timings, (
            method="sparse_full_ed_ground_scan", phase="query_solve", coupling=coupling,
            state_count=1, seconds=exact.seconds, peak_rss_bytes=exact.peak_rss_bytes,
        ))
        guess = exact.states[:, 1]
    end
    return rows, timings
end

function validate_holdouts(workspace, ground, ec, config)
    rows = NamedTuple[]
    timings = NamedTuple[]
    for coupling in config.holdout_grid
        validation_states = config.ec_target_states + 1
        exact = solve_exact(workspace, coupling, validation_states, config)
        boundary_gap = exact.energies[validation_states] -
            exact.energies[config.ec_target_states]
        isfinite(boundary_gap) && boundary_gap > 0 || error(
            "non-positive EC target-boundary gap at V0=$coupling",
        )
        push!(timings, (
            method="full_ed_multistate_holdout", phase="holdout_solve", coupling=coupling,
            state_count=validation_states, seconds=exact.seconds,
            peak_rss_bytes=exact.peak_rss_bytes,
        ))
        ground_prediction = ritz(ground.model, coupling, 1)
        ground_direct_abs, ground_direct_norm = direct_residuals(
            states -> applyat(workspace.affine, coupling, states),
            ground_prediction.energies, ground_prediction.states,
        )
        push!(rows, (
            method="ground_rbm", coupling=coupling, state_index=1,
            exact_energy=exact.energies[1], rb_energy=ground_prediction.energies[1],
            energy_error=ground_prediction.energies[1] - exact.energies[1],
            ritz_upper_bound=ground_prediction.energies[1] + 1e-9 >= exact.energies[1],
            exact_residual=exact.residual_normalized[1],
            certified_residual=ground_prediction.residual_normalized[1],
            direct_residual=ground_direct_norm[1],
            certificate_abs_error=abs(ground_prediction.residual_absolute[1] - ground_direct_abs[1]),
            target_boundary_gap=boundary_gap,
            state_or_subspace_fidelity=abs(dot(exact.states[:, 1], ground_prediction.states[:, 1]))^2,
        ))
        ec_prediction = ritz(ec.model, coupling, config.ec_target_states)
        ec_direct_abs, ec_direct_norm = direct_residuals(
            states -> applyat(workspace.affine, coupling, states),
            ec_prediction.energies, ec_prediction.states,
        )
        subspace_fidelity, _ = principal_subspace_fidelity(
            exact.states[:, 1:config.ec_target_states], ec_prediction.states,
        )
        for index in 1:config.ec_target_states
            push!(rows, (
                method="multistate_ec", coupling=coupling, state_index=index,
                exact_energy=exact.energies[index], rb_energy=ec_prediction.energies[index],
                energy_error=ec_prediction.energies[index] - exact.energies[index],
                ritz_upper_bound=ec_prediction.energies[index] + 1e-9 >= exact.energies[index],
                exact_residual=exact.residual_normalized[index],
                certified_residual=ec_prediction.residual_normalized[index],
                direct_residual=ec_direct_norm[index],
                certificate_abs_error=abs(ec_prediction.residual_absolute[index] - ec_direct_abs[index]),
                target_boundary_gap=boundary_gap,
                state_or_subspace_fidelity=subspace_fidelity,
            ))
        end
    end
    return rows, timings
end

function csv_escape(value)
    text = string(value)
    if occursin(',', text) || occursin('"', text) || occursin('\n', text)
        return "\"" * replace(text, "\"" => "\"\"") * "\""
    end
    return text
end

function write_csv(path, rows)
    isempty(rows) && return
    columns = propertynames(first(rows))
    open(path, "w") do io
        println(io, join(string.(columns), ','))
        for row in rows
            println(io, join((csv_escape(getproperty(row, column)) for column in columns), ','))
        end
    end
end

function timing_summary(samples)
    isempty(samples) && return Dict("count" => 0)
    values = Float64.(samples)
    return Dict(
        "count" => length(values), "minimum" => minimum(values),
        "median" => median(values), "maximum" => maximum(values),
    )
end

function dense_comparison(ground_rows, exact_rows)
    isempty(exact_rows) && return NamedTuple[]
    exact_by_coupling = Dict(row.coupling => row for row in exact_rows)
    rows = NamedTuple[]
    for ground in ground_rows
        exact = exact_by_coupling[ground.coupling]
        push!(rows, (
            coupling=ground.coupling, exact_energy=exact.energy,
            rb_energy=ground.energy, energy_error=ground.energy - exact.energy,
            ritz_upper_bound=ground.energy + 1e-9 >= exact.energy,
            exact_residual=exact.residual_normalized,
            certified_residual=ground.residual_normalized,
        ))
    end
    return rows
end

function write_artifacts(
    config, workspace, cache, cache_validation, affine_check, ground, ec,
    ground_rows, ec_rows, exact_rows, validation_rows, timing_rows,
    ground_online, ec_online,
)
    mkpath(config.outdir)
    dense_rows = dense_comparison(ground_rows, exact_rows)
    gates = Dict(
        "model_four_flavour_half_filled" => workspace.spec.nf == 4 && workspace.spec.ne == 2config.nm,
        "sector_identity" => workspace.basis.dim == config.expected_basis_dimension &&
            workspace.cfs.ncf == config.expected_configuration_count,
        "affine_action_equivalence" => affine_check.max_relative_error <= config.affine_tol,
        "cache_action_equivalence" => cache_validation.pass,
        "ground_query_residual" => ground.worst_query_residual <= config.residual_tol,
        "ec_query_residual" => ec.worst_query_residual <= config.residual_tol,
        "ground_orthogonality" => ground.orthogonality.error_inf <= config.orthogonality_tol,
        "ec_orthogonality" => ec.orthogonality.error_inf <= config.orthogonality_tol,
        "ground_conditioning" => ground.orthogonality.condition <= config.condition_limit,
        "ec_conditioning" => ec.orthogonality.condition <= config.condition_limit,
        "holdout_exact_residual" => maximum(row.exact_residual for row in validation_rows) <= config.residual_tol,
        "holdout_ritz_upper_bounds" => all(row.ritz_upper_bound for row in validation_rows),
        "holdout_certificate_crosscheck" => maximum(row.certificate_abs_error for row in validation_rows) <= 1e-8,
        "holdout_energy_error" => maximum(abs(row.energy_error) for row in validation_rows) <= 1e-7,
        "holdout_target_boundary_gap" => minimum(row.target_boundary_gap for row in validation_rows) >= 1e-6,
        "holdout_state_or_subspace_fidelity" => minimum(row.state_or_subspace_fidelity for row in validation_rows) >= 1 - 1e-8,
        "all_reported_values_finite" => all(row -> all(isfinite, (
            row.exact_energy, row.rb_energy, row.energy_error, row.exact_residual,
            row.certified_residual, row.direct_residual, row.certificate_abs_error,
            row.target_boundary_gap, row.state_or_subspace_fidelity,
        )), validation_rows),
        "sparse_full_ed_scan_equivalence" => isempty(dense_rows) || (
            maximum(abs(row.energy_error) for row in dense_rows) <= 1e-7 &&
            maximum(row.exact_residual for row in dense_rows) <= config.residual_tol &&
            all(row.ritz_upper_bound for row in dense_rows)
        ),
    )
    physics_pass = all(values(gates))
    exact_scan_seconds = sum(
        (row.seconds for row in timing_rows if row.method == "sparse_full_ed_ground_scan");
        init=0.0,
    )
    ground_production_seconds = ground.training_seconds + ground_online.median
    performance_pass = config.run_full_ed_scan && exact_scan_seconds > 0 &&
        exact_scan_seconds / ground_production_seconds >= 2.0
    summary = Dict(
        "schema" => BENCHMARK_SCHEMA,
        "provenance" => Dict(
            "benchmark_source" => abspath(@__FILE__),
            "benchmark_source_sha256" => sha256_file(abspath(@__FILE__)),
            "core_source_sha256" => sha256_file(joinpath(@__DIR__, "RBMCore.jl")),
            "config" => config.source_path,
            "config_sha256" => sha256_file(config.source_path),
            "dqcp_source" => DQCP_SOURCE,
            "dqcp_source_sha256" => sha256_file(DQCP_SOURCE),
            "julia_version" => string(VERSION),
            "fuzzified_version" => string(Base.pkgversion(FuzzifiED)),
            "threads" => config.num_threads,
            "seed" => config.seed,
        ),
        "model" => Dict(
            "model_id" => MODEL_ID, "family" => MODEL_FAMILY, "nm" => config.nm,
            "nf" => config.nf, "ne" => config.ne, "u0" => 1.0,
            "hamiltonian" => "H_density + V0*H_pair",
            "sector" => config.sector_tag, "sector_labels" => config.sector_labels,
            "basis_dimension" => workspace.basis.dim,
            "configuration_count" => workspace.cfs.ncf,
            "h0_nnz" => workspace.nnz0, "h1_nnz" => workspace.nnz1,
            "affine_union_nnz" => workspace.affine.matrix.nel,
            "query_grid" => config.query_grid,
            "candidate_grid" => config.candidate_grid,
            "holdout_grid" => config.holdout_grid,
        ),
        "cache" => Dict(
            "used" => cache_validation.used,
            "path" => isnothing(cache) ? "" : cache.path,
            "sha256" => isnothing(cache) ? "" : cache.sha256,
            "basis_sha256" => isnothing(cache) ? "" : cache.basis_sha256,
            "state_count" => isnothing(cache) ? 0 : cache.state_count,
            "max_energy_replay_error" => cache_validation.max_energy_error,
            "max_action_residual" => cache_validation.max_residual,
            "max_orthogonality_error" => cache_validation.max_orthogonality_error,
        ),
        "affine_validation" => Dict(
            "couplings" => affine_check.couplings,
            "probe_couplings" => affine_check.probe_couplings,
            "probe_count" => affine_check.probe_count,
            "relative_errors" => affine_check.errors,
            "max_relative_error" => affine_check.max_relative_error,
            "independent_direct_nnz" => affine_check.direct_nnz,
        ),
        "ground_rbm" => Dict(
            "target_states" => ground.target_states, "rank" => ground.rank,
            "snapshot_couplings" => ground.snapshot_points,
            "worst_query_residual" => ground.worst_query_residual,
            "orthogonality_error" => ground.orthogonality.error_inf,
            "overlap_condition" => ground.orthogonality.condition,
            "converged" => ground.converged,
        ),
        "multistate_ec" => Dict(
            "target_states" => ec.target_states,
            "states_per_snapshot" => ec.snapshot_states, "rank" => ec.rank,
            "snapshot_couplings" => ec.snapshot_points,
            "worst_query_residual" => ec.worst_query_residual,
            "orthogonality_error" => ec.orthogonality.error_inf,
            "overlap_condition" => ec.orthogonality.condition,
            "converged" => ec.converged,
        ),
        "accuracy" => Dict(
            "holdout_count" => length(config.holdout_grid),
            "max_energy_abs_error" => maximum(abs(row.energy_error) for row in validation_rows),
            "max_certificate_abs_error" => maximum(row.certificate_abs_error for row in validation_rows),
            "max_certified_residual" => maximum(row.certified_residual for row in validation_rows),
            "min_target_boundary_gap" => minimum(row.target_boundary_gap for row in validation_rows),
            "min_state_or_subspace_fidelity" => minimum(row.state_or_subspace_fidelity for row in validation_rows),
        ),
        "timing_seconds" => Dict(
            "shared_sparse_setup" => workspace.setup_seconds,
            "ground_training" => ground.training_seconds,
            "ground_exact_snapshot_component" => ground.exact_seconds,
            "ground_online_scan" => Dict(
                "samples" => ground_online.samples, "minimum" => ground_online.minimum,
                "median" => ground_online.median, "maximum" => ground_online.maximum,
            ),
            "ec_training" => ec.training_seconds,
            "ec_exact_snapshot_component" => ec.exact_seconds,
            "ec_online_scan" => Dict(
                "samples" => ec_online.samples, "minimum" => ec_online.minimum,
                "median" => ec_online.median, "maximum" => ec_online.maximum,
            ),
            "sparse_full_ed_ground_scan" => timing_summary(
                [row.seconds for row in timing_rows if row.method == "sparse_full_ed_ground_scan"],
            ),
            "exact_multistate_holdouts" => timing_summary(
                [row.seconds for row in timing_rows if row.method == "full_ed_multistate_holdout"],
            ),
        ),
        "memory" => Dict(
            "julia_process_peak_rss_bytes" => peak_rss_bytes(),
            "shared_setup_peak_rss_bytes" => workspace.peak_rss_bytes,
            "affine_validation_peak_rss_bytes" => affine_check.peak_rss_bytes,
            "ground_peak_rss_bytes" => ground.peak_rss_bytes,
            "ec_peak_rss_bytes" => ec.peak_rss_bytes,
            "external_confirmation" => "Use /usr/bin/time -v Maximum resident set size and Slurm sacct MaxRSS.",
        ),
        "gates" => gates,
        "decision" => Dict(
            "physics_pass" => physics_pass,
            "performance_pass" => performance_pass,
            "overall" => physics_pass ?
                (performance_pass ? "CERTIFIED_PHYSICS_AND_SPARSE_FULL_ED_SCAN_SPEEDUP" : "CERTIFIED_PHYSICS_PERFORMANCE_NOT_ESTABLISHED") :
                "NOT_CERTIFIED",
            "scope" => "lowest-state Ritz data in one fixed q00 symmetry block",
            "not_certified" => "OPE, K-dagger-K, other sectors, continuum extrapolation, or an exact L/J-coupled basis transformation",
        ),
        "artifact_schema" => Dict(
            "summary.toml" => "run identity, gates, timings, memory, decision",
            "ground_scan.csv" => "one-state RBM query values and certificates",
            "ec_scan.csv" => "multistate EC query values and certificates",
            "exact_ground_scan.csv" => "optional sparse full-ED ground baseline",
            "sparse_full_ed_scan_comparison.csv" => "pointwise sparse full-ED versus single-state RBM",
            "holdout_validation.csv" => "off-snapshot full-ED equivalence checks",
            "snapshots.csv" => "cache/full-ED snapshot provenance and rank decisions",
            "greedy_history.csv" => "deterministic residual-greedy decisions",
            "timing.csv" => "per-solve timing and peak RSS observations",
            "SHA256SUMS" => "SHA256 for every result artifact except itself",
        ),
    )
    write_csv(joinpath(config.outdir, "ground_scan.csv"), ground_rows)
    write_csv(joinpath(config.outdir, "ec_scan.csv"), ec_rows)
    write_csv(joinpath(config.outdir, "exact_ground_scan.csv"), exact_rows)
    write_csv(joinpath(config.outdir, "sparse_full_ed_scan_comparison.csv"), dense_rows)
    write_csv(joinpath(config.outdir, "holdout_validation.csv"), validation_rows)
    write_csv(joinpath(config.outdir, "snapshots.csv"), vcat(ground.snapshots, ec.snapshots))
    write_csv(joinpath(config.outdir, "greedy_history.csv"), vcat(ground.history, ec.history))
    write_csv(joinpath(config.outdir, "timing.csv"), timing_rows)
    open(joinpath(config.outdir, "summary.toml"), "w") do io
        TOML.print(io, summary; sorted=true)
    end
    artifacts = sort(filter(name -> name != "SHA256SUMS", readdir(config.outdir)))
    open(joinpath(config.outdir, "SHA256SUMS"), "w") do io
        for name in artifacts
            path = joinpath(config.outdir, name)
            isfile(path) && println(io, "$(sha256_file(path))  $name")
        end
    end
    return summary
end

function dry_run(config)
    println("PASS config schema=$(BENCHMARK_SCHEMA)")
    println("model=$MODEL_ID N=$(config.nm) Nf=$(config.nf) Ne=$(config.ne)")
    println("sector=$(config.sector_tag) labels=$(join(config.sector_labels, ','))")
    println("expected dim=$(config.expected_basis_dimension) configurations=$(config.expected_configuration_count)")
    println("query=$(join(config.query_grid, ','))")
    println("candidates=$(join(config.candidate_grid, ','))")
    println("holdouts=$(join(config.holdout_grid, ','))")
    println("cache=$(config.cache_path) exists=$(isfile(config.cache_path)) required=$(config.cache_required)")
    println("No basis, sparse operator, eigensolve, cache read, or result artifact was created.")
end

function main(args=ARGS)
    cli = parse_cli(args)
    config = load_config(cli)
    config.dry_run && return dry_run(config)
    mkpath(config.outdir)
    Random.seed!(config.seed)
    FuzzifiED.NumThreads = config.num_threads
    println("Certified SO(5) DQCP RBM / multistate EC benchmark")
    println("N=$(config.nm) Nf=4 Ne=$(config.ne) sector=$(config.sector_tag)")
    println("All full-space Hamiltonians use sparse FuzzifiED OpMat storage.")

    workspace = build_workspace(config)
    @printf(
        "basis dim=%d configurations=%d union_nnz=%d setup=%.3fs peakRSS=%d\n",
        workspace.basis.dim, workspace.cfs.ncf, workspace.affine.matrix.nel,
        workspace.setup_seconds, workspace.peak_rss_bytes,
    )
    cache = load_initial_cache(config, workspace.basis.dim)
    cache_validation = validate_cache_action(cache, workspace, config)
    cache_validation.pass || error("cache replay against affine Hamiltonian failed")
    affine_check = affine_equivalence(workspace, config)
    @printf("affine action mismatch %.3e\n", affine_check.max_relative_error)

    println("training single-state residual-greedy RBM ...")
    ground = train_greedy(
        "ground_rbm", workspace, cache, config; target_states=1, snapshot_states=1,
        max_blocks=config.ground_max_blocks,
    )
    println("training multistate residual-greedy EC ...")
    ec = train_greedy(
        "multistate_ec", workspace, cache, config;
        target_states=config.ec_target_states,
        snapshot_states=config.ec_snapshot_states, max_blocks=config.ec_max_blocks,
    )
    ground_rows, ground_online = reduced_scan(ground, config)
    ec_rows, ec_online = reduced_scan(ec, config)
    exact_rows, exact_timings = config.run_full_ed_scan ?
        exact_ground_scan(workspace, config) : (NamedTuple[], NamedTuple[])
    validation_rows, holdout_timings = validate_holdouts(workspace, ground, ec, config)
    training_timings = NamedTuple[]
    for training in (ground, ec), row in training.snapshots
        if row.state_index == 1
            push!(training_timings, (
                method=training.method, phase="snapshot_block", coupling=row.coupling,
                state_count=training.snapshot_states, seconds=row.exact_seconds,
                peak_rss_bytes=row.peak_rss_bytes,
            ))
        end
    end
    timing_rows = vcat(training_timings, exact_timings, holdout_timings)
    summary = write_artifacts(
        config, workspace, cache, cache_validation, affine_check, ground, ec,
        ground_rows, ec_rows, exact_rows, validation_rows, timing_rows,
        ground_online, ec_online,
    )
    decision = summary["decision"]["overall"]
    summary_path = joinpath(config.outdir, "summary.toml")
    println("decision=$decision")
    println("summary=$summary_path")
    summary["decision"]["physics_pass"] || error("physics gate failed; artifacts were preserved")
    return summary
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
