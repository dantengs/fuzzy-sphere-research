#!/usr/bin/env julia

# Isolated production-path multi-sector affine reduced-basis benchmark.
# The production O(5) basis, operators, labels, deduplication, and CFT-cost
# functions are included read-only from the adjacent source file.

const PILOT_PRODUCTION_SOURCE = get(
    ENV,
    "O5_PRODUCTION_SOURCE",
    normpath(joinpath(@__DIR__, "..", "o5_vector_scan.jl")),
)
isfile(PILOT_PRODUCTION_SOURCE) || error(
    "missing production O(5) source: $PILOT_PRODUCTION_SOURCE",
)
include(PILOT_PRODUCTION_SOURCE)

using LinearAlgebra
using Printf
using Random
using SHA

const PILOT_RUN_ID = "o5_rbm_n6_20260912T082250Z_v3"
const PILOT_SCHEMA = "o5-rbm-n6-results-v1"
const EIG_TOL = 1.0e-8
const SVD_RELATIVE_CUTOFF = 1.0e-12
const AFFINE_TOL = 1.0e-12
const RITZ_UPPER_TOL = 5.0e-8
const RITZ_RESIDUAL_ABS_TOL = 1.0e-4
const RITZ_RESIDUAL_REL_TOL = 1.0e-4
const PHYSICS_ABS_TOL = 5.0e-4
const LABEL_RESIDUAL_TOL = 5.0e-5
const CUTOFF_GAP_TOL = 1.0e-6
const PRINCIPAL_ANGLE_TOL = 1.0e-2
const CONDITION_LIMIT = 1.0e12
const EXACT_RESIDUAL_TOL = 1.0e-7
const TIMING_SEED = 260911675
const FD_STEP = 2.5e-4

const CLUSTER_SNAPSHOTS = [
    (0.241, -0.122),
    (0.241, -0.110),
    (0.253, -0.122),
    (0.253, -0.110),
    (0.247, -0.116),
]
const CLUSTER_TIMING_U = [0.242, 0.2445, 0.247, 0.2495, 0.252]
const CLUSTER_TIMING_H = [-0.121, -0.1185, -0.1155, -0.113, -0.111]
const CLUSTER_TIMING_POINTS = [(u1, h1) for u1 in CLUSTER_TIMING_U for h1 in CLUSTER_TIMING_H]
const CLUSTER_HOLDOUTS = [
    (0.2416, -0.1207), (0.2428, -0.1174), (0.2433, -0.1116),
    (0.2451, -0.1211), (0.2457, -0.1142), (0.2464, -0.1108),
    (0.2476, -0.1202), (0.2482, -0.1171), (0.2491, -0.1119),
    (0.2504, -0.1214), (0.2511, -0.1147), (0.2524, -0.1106),
]

function parse_pilot_cli(args)
    opts = Dict(
        "mode" => "cluster",
        "outdir" => joinpath(@__DIR__, "results"),
        "num-th" => "32",
    )
    for arg in args
        startswith(arg, "--") || error("unknown argument: $arg")
        pair = split(arg[3:end], '='; limit=2)
        length(pair) == 2 || error("use --name=value syntax: $arg")
        haskey(opts, pair[1]) || error("unknown option --$(pair[1])")
        opts[pair[1]] = pair[2]
    end
    mode = Symbol(opts["mode"])
    mode in (:cluster, :smoke) || error("--mode must be cluster or smoke")
    num_th = parse(Int, opts["num-th"])
    num_th >= 1 || error("--num-th must be positive")
    return (mode=mode, outdir=abspath(opts["outdir"]), num_th=num_th)
end

function pilot_config(opt)
    if opt.mode == :cluster
        snapshots = copy(CLUSTER_SNAPSHOTS)
        timing_points = copy(CLUSTER_TIMING_POINTS)
        holdouts = copy(CLUSTER_HOLDOUTS)
        published_states = 14
        guard_states = 2
        timing_blocks = 5
        nm = 6
    else
        snapshots = [(0.241, -0.122), (0.253, -0.110), (0.247, -0.116)]
        timing_points = [
            (0.242, -0.121), (0.2445, -0.1185), (0.247, -0.1155),
            (0.2495, -0.113), (0.252, -0.111),
        ]
        holdouts = [(0.2433, -0.1116), (0.2504, -0.1214)]
        published_states = 8
        guard_states = 1
        timing_blocks = 1
        nm = 4
    end
    all(length(unique(points)) == length(points) for points in (snapshots, timing_points, holdouts)) ||
        error("duplicate point inside a query set")
    isempty(intersect(Set(snapshots), Set(timing_points))) || error("snapshot/timing overlap")
    isempty(intersect(Set(snapshots), Set(holdouts))) || error("snapshot/holdout overlap")
    isempty(intersect(Set(timing_points), Set(holdouts))) || error("timing/holdout overlap")
    return (
        mode=opt.mode,
        nm=nm,
        num_th=opt.num_th,
        published_states=published_states,
        guard_states=guard_states,
        snapshots=snapshots,
        timing_points=timing_points,
        holdouts=holdouts,
        timing_blocks=timing_blocks,
        outdir=opt.outdir,
    )
end

function csv_value_pilot(value)
    text = string(value)
    if occursin(',', text) || occursin('"', text) || occursin('\n', text)
        return '"' * replace(text, '"' => "\"\"") * '"'
    end
    return text
end

function write_csv_pilot(path, rows)
    isempty(rows) && error("refusing to write empty CSV: $path")
    columns = propertynames(first(rows))
    open(path, "w") do io
        println(io, join(string.(columns), ','))
        for row in rows
            println(io, join((csv_value_pilot(getproperty(row, column)) for column in columns), ','))
        end
    end
end

json_escape(text) = replace(
    string(text),
    '\\' => "\\\\",
    '"' => "\\\"",
    '\n' => "\\n",
    '\r' => "\\r",
    '\t' => "\\t",
)
pilot_json(value::Nothing) = "null"
pilot_json(value::Missing) = "null"
pilot_json(value::Bool) = value ? "true" : "false"
pilot_json(value::Integer) = string(value)
pilot_json(value::AbstractFloat) = isfinite(value) ? string(value) : "null"
pilot_json(value::AbstractString) = "\"" * json_escape(value) * "\""
pilot_json(value::Symbol) = pilot_json(string(value))
pilot_json(value::Tuple) = "[" * join(pilot_json.(collect(value)), ',') * "]"
pilot_json(value::AbstractVector) = "[" * join(pilot_json.(value), ',') * "]"
pilot_json(value::NamedTuple) = pilot_json(Dict(string(key) => getproperty(value, key) for key in keys(value)))
function pilot_json(value::AbstractDict)
    entries = [pilot_json(string(key)) * ":" * pilot_json(value[key]) for key in sort(collect(keys(value)); by=string)]
    return "{" * join(entries, ',') * "}"
end

function write_json_pilot(path, value)
    open(path, "w") do io
        println(io, pilot_json(value))
    end
end

function raw_hermiticity(matrix::OpMat; num_th=1)
    # Measure the logical matrix emitted by OpMat before any pilot-side
    # symmetrization. Matrix(OpMat) expands FuzzifiED's triangular storage and
    # is used only transiently for this audit.
    dense = Matrix(matrix; num_th=num_th)
    absolute = norm(dense - dense')
    relative = absolute / max(norm(dense), 1.0)
    return absolute, relative
end

function scaled_opmat(matrix::OpMat{T}, factor::Real) where T
    values = copy(matrix.elval)
    values .*= T(factor)
    return OpMat{T}(
        matrix.dimd,
        matrix.dimf,
        matrix.sym_q,
        matrix.nel,
        copy(matrix.colptr),
        copy(matrix.rowid),
        values,
    )
end

sector_id(index, sector) = @sprintf(
    "%02d_q1%d_q2%d_p%d_ry%+d", index, sector.q1, sector.q2,
    sector.parity, sector.ry,
)

function build_affine_model(config)
    started = time_ns()
    workspace = build_workspace(config.nm; sector_mode=:highest)
    sectors = Any[]
    manifest_rows = NamedTuple[]
    hermiticity_rows = NamedTuple[]
    for (index, source_sector) in enumerate(workspace.sectors)
        source_sector.basis.dim >= 3 || continue
        dense_operator(terms) = OpMat(
            Operator(source_sector.basis, terms);
            num_th=config.num_th,
            disp_std=false,
        )
        raw_a0 = dense_operator(workspace.density_terms)
        raw_au = scaled_opmat(dense_operator(workspace.gradient_terms), -1.0)
        raw_ah = dense_operator(workspace.field_terms)
        a0_abs, a0_rel = raw_hermiticity(raw_a0; num_th=config.num_th)
        au_abs, au_rel = raw_hermiticity(raw_au; num_th=config.num_th)
        ah_abs, ah_rel = raw_hermiticity(raw_ah; num_th=config.num_th)
        maximum_available = source_sector.basis.dim - 2
        solve_count = min(
            config.published_states + config.guard_states,
            maximum_available,
        )
        publish_count = min(config.published_states, solve_count - config.guard_states)
        publish_count >= 1 || continue
        id = sector_id(index, source_sector)
        sector = merge(source_sector, (
            index=index,
            id=id,
            a0=raw_a0,
            au=raw_au,
            ah=raw_ah,
            density_terms=workspace.density_terms,
            gradient_terms=workspace.gradient_terms,
            field_terms=workspace.field_terms,
            num_th=config.num_th,
            solve_count=solve_count,
            publish_count=publish_count,
        ))
        push!(sectors, sector)
        push!(manifest_rows, (
            sector_index=index,
            sector_id=id,
            q1=source_sector.q1,
            q2=source_sector.q2,
            vector_parity=source_sector.parity,
            ry=source_sector.ry,
            basis_dimension=source_sector.basis.dim,
            published_states=publish_count,
            guard_states=solve_count - publish_count,
            solved_states=solve_count,
        ))
        for (component, absolute, relative) in (
            ("density", a0_abs, a0_rel),
            ("minus_gradient", au_abs, au_rel),
            ("field", ah_abs, ah_rel),
        )
            push!(hermiticity_rows, (
                sector_index=index,
                sector_id=id,
                component=component,
                raw_absolute_error=absolute,
                raw_relative_error=relative,
            ))
        end
    end
    config.mode == :cluster && length(sectors) != 10 &&
        error("cluster mode expected 10 active sectors, got $(length(sectors))")
    return (
        workspace=workspace,
        sectors=sectors,
        manifest_rows=manifest_rows,
        hermiticity_rows=hermiticity_rows,
        setup_seconds=(time_ns() - started) / 1.0e9,
    )
end

function hamiltonian(sector, u1, h1)
    terms = SimplifyTerms(
        sector.density_terms - u1 * sector.gradient_terms +
        h1 * sector.field_terms,
    )
    return OpMat(
        Operator(sector.basis, terms);
        num_th=sector.num_th,
        disp_std=false,
    )
end

affine_action(sector, vector, u1, h1) =
    sector.a0 * vector + u1 * (sector.au * vector) +
    h1 * (sector.ah * vector)

function eigensystem_exact(sector, u1, h1, config; residuals=false, count=sector.solve_count)
    hmat = hamiltonian(sector, u1, h1)
    if config.mode == :smoke || sector.basis.dim <= count + 2
        decomposition = eigen(Hermitian(Matrix(hmat)))
        energies = decomposition.values[1:count]
        states = decomposition.vectors[:, 1:count]
    else
        # Match FuzzifiED's production default Krylov envelope.  Resolve the
        # returned span with a small Rayleigh--Ritz step because exactly
        # degenerate ARPACK vectors need not arrive mutually orthogonal.
        ncv = min(max(2count, count + 10), sector.basis.dim)
        candidate_energies, candidate_states = GetEigensystem(
            hmat, count;
            tol=EIG_TOL,
            ncv=ncv,
            num_th=config.num_th,
            disp_std=false,
        )
        all(isfinite, candidate_energies) && all(isfinite, candidate_states) ||
            error("nonfinite GetEigensystem result in $(sector.id) at ($u1,$h1)")
        span_decomposition = svd(candidate_states; full=false)
        first(span_decomposition.S) > 0 &&
            minimum(span_decomposition.S) / first(span_decomposition.S) >= 1.0e-8 ||
            error("deficient GetEigensystem span in $(sector.id) at ($u1,$h1)")
        span = span_decomposition.U
        refined = eigen(Hermitian(span' * (hmat * span)))
        energies = refined.values
        states = span * refined.vectors
    end
    real_energies = real.(energies)
    all(isfinite, real_energies) || error(
        "nonfinite exact energy in $(sector.id) at ($u1,$h1)",
    )
    all(isfinite, states) || error(
        "nonfinite exact state in $(sector.id) at ($u1,$h1)",
    )
    orthogonality_error = norm(states' * states - I)
    orthogonality_error <= 1.0e-6 || error(
        "nonorthogonal exact states in $(sector.id) at ($u1,$h1): " *
        "$orthogonality_error",
    )
    measured_h_residuals = [
        norm(hmat * states[:, index] - real_energies[index] * states[:, index])
        for index in eachindex(real_energies)
    ]
    maximum(measured_h_residuals) <= EXACT_RESIDUAL_TOL || error(
        "exact residual exceeded $(EXACT_RESIDUAL_TOL) in $(sector.id) " *
        "at ($u1,$h1): $(maximum(measured_h_residuals))",
    )
    h_residuals = residuals ? measured_h_residuals : fill(NaN, length(real_energies))
    return (energies=real_energies, states=states, h_residuals=h_residuals)
end

function state_observable(operator, state)
    image = operator * state
    value = real(dot(state, image))
    residual = norm(image - value * state)
    return value, residual
end

function exact_sector_rows(sector, result; diagnostics=false)
    rows = NamedTuple[]
    for state_index in 1:sector.publish_count
        state = result.states[:, state_index]
        l2, l2_residual = state_observable(sector.l2mat, state)
        c2, c2_residual = state_observable(sector.c2mat, state)
        push!(rows, (
            source="direct",
            sector_index=sector.index,
            sector_id=sector.id,
            state_index=state_index,
            energy=result.energies[state_index],
            l2=l2,
            ell=spin_from_l2(l2),
            c2=c2,
            representation=casimir_label(c2),
            l2_residual=diagnostics ? l2_residual : NaN,
            c2_residual=diagnostics ? c2_residual : NaN,
            h_residual=diagnostics ? result.h_residuals[state_index] : NaN,
            vector_parity=sector.parity,
            ry=sector.ry,
            charge_q1=sector.q1,
            charge_q2=sector.q2,
            weyl_z1=sector.z1,
            weyl_z2=sector.z2,
            weyl_x=sector.x,
            basis_dimension=sector.basis.dim,
        ))
    end
    return rows
end

function affine_checks(model, config)
    rng = MersenneTwister(TIMING_SEED)
    u1, h1 = 0.2483, -0.1146
    rows = NamedTuple[]
    workspace = model.workspace
    terms = SimplifyTerms(
        workspace.density_terms - u1 * workspace.gradient_terms +
        h1 * workspace.field_terms,
    )
    for sector in model.sectors
        direct = OpMat(Operator(sector.basis, terms); disp_std=false)
        for vector_index in 1:2
            vector = randn(rng, sector.basis.dim)
            vector ./= norm(vector)
            direct_action = direct * vector
            relative = norm(direct_action - affine_action(sector, vector, u1, h1)) /
                max(norm(direct_action), 1.0)
            push!(rows, (
                sector_index=sector.index,
                sector_id=sector.id,
                vector_index=vector_index,
                u1=u1,
                h1=h1,
                action_relative_error=relative,
            ))
        end
    end
    return rows
end

function select_publish_count(snapshot_results, target_count, solve_count)
    minimum_gap(boundary) = minimum(
        result.energies[boundary + 1] - result.energies[boundary]
        for result in snapshot_results
    )
    target_gap = minimum_gap(target_count)
    target_gap >= CUTOFF_GAP_TOL && return (
        count=target_count,
        minimum_gap=target_gap,
        rule="target_gap_clear",
    )
    # First close a multiplet upward using only the frozen guard states, while
    # retaining one solved state above the selected publication boundary.
    for boundary in (target_count + 1):(solve_count - 1)
        gap = minimum_gap(boundary)
        gap >= CUTOFF_GAP_TOL && return (
            count=boundary,
            minimum_gap=gap,
            rule="closed_upward_with_guard",
        )
    end
    # If the guard is exhausted, retreat to the highest clear lower boundary. Six
    # states per sector is the minimum allowed here; downstream CFT validity
    # remains a separate hard gate.
    minimum_count = min(6, target_count)
    candidates = [
        (boundary=boundary, gap=minimum_gap(boundary))
        for boundary in minimum_count:(target_count - 1)
        if minimum_gap(boundary) >= CUTOFF_GAP_TOL
    ]
    isempty(candidates) && error(
        "no clear publication boundary in solved snapshot window",
    )
    selected = last(candidates)
    return (
        count=selected.boundary,
        minimum_gap=selected.gap,
        rule="highest_clear_lower_boundary",
    )
end

function build_reduced_model(model, config)
    started = time_ns()
    reduced_sectors = Any[]
    rows = NamedTuple[]
    for (sector_position, sector) in enumerate(model.sectors)
        column_count = length(config.snapshots) * sector.solve_count
        snapshots = Matrix{Float64}(undef, sector.basis.dim, column_count)
        snapshot_results = Any[]
        column = 1
        for (u1, h1) in config.snapshots
            result = eigensystem_exact(sector, u1, h1, config)
            push!(snapshot_results, result)
            columns = column:(column + sector.solve_count - 1)
            snapshots[:, columns] = real.(result.states)
            column += sector.solve_count
        end
        selection = select_publish_count(
            snapshot_results,
            config.published_states,
            sector.solve_count,
        )
        sector = merge(sector, (publish_count=selection.count,))
        model.sectors[sector_position] = sector
        model.manifest_rows[sector_position] = merge(
            model.manifest_rows[sector_position],
            (
                target_published_states=config.published_states,
                published_states=selection.count,
                configured_guard_states=config.guard_states,
                guard_states=sector.solve_count - selection.count,
                snapshot_cutoff_rule=selection.rule,
                minimum_snapshot_cutoff_gap=selection.minimum_gap,
            ),
        )
        decomposition = svd(snapshots; full=false)
        cutoff = SVD_RELATIVE_CUTOFF * first(decomposition.S)
        rank = count(value -> value >= cutoff, decomposition.S)
        rank >= sector.solve_count || error(
            "reduced rank $rank below solve count $(sector.solve_count) in $(sector.id)",
        )
        basis = decomposition.U[:, 1:rank]
        a0v = sector.a0 * basis
        auv = sector.au * basis
        ahv = sector.ah * basis
        reduced = (
            source=sector,
            basis=basis,
            rank=rank,
            a0=basis' * a0v,
            au=basis' * auv,
            ah=basis' * ahv,
            l2=basis' * sector.l2mat * basis,
            c2=basis' * sector.c2mat * basis,
            singular_values=decomposition.S,
        )
        push!(reduced_sectors, reduced)
        retained_condition = first(decomposition.S) / decomposition.S[rank]
        raw_condition = last(decomposition.S) == 0 ? Inf :
            first(decomposition.S) / last(decomposition.S)
        relative_leakage(image) = norm(image - basis * (basis' * image)) /
            max(norm(image), 1.0)
        push!(rows, (
            sector_index=sector.index,
            sector_id=sector.id,
            basis_dimension=sector.basis.dim,
            snapshot_count=length(config.snapshots),
            snapshot_columns=column_count,
            retained_rank=rank,
            retained_condition=retained_condition,
            raw_condition=raw_condition,
            orthogonality_error=norm(basis' * basis - I, Inf),
            target_published_states=config.published_states,
            published_states=sector.publish_count,
            cutoff_selection_rule=selection.rule,
            minimum_snapshot_cutoff_gap=selection.minimum_gap,
            a0_invariance_relative=relative_leakage(a0v),
            au_invariance_relative=relative_leakage(auv),
            ah_invariance_relative=relative_leakage(ahv),
        ))
    end
    return (
        sectors=reduced_sectors,
        rows=rows,
        offline_seconds=(time_ns() - started) / 1.0e9,
    )
end

function eigensystem_rb(reduced, u1, h1)
    sector = reduced.source
    hred = Hermitian(reduced.a0 + u1 * reduced.au + h1 * reduced.ah)
    decomposition = eigen(hred, 1:sector.solve_count)
    return (energies=real.(decomposition.values), states=decomposition.vectors)
end

function rb_sector_rows(reduced, result, u1, h1; diagnostics=false)
    sector = reduced.source
    rows = NamedTuple[]
    full_hmat = diagnostics ? hamiltonian(sector, u1, h1) : nothing
    for state_index in 1:sector.publish_count
        reduced_state = result.states[:, state_index]
        if diagnostics
            state = reduced.basis * reduced_state
            l2, l2_residual = state_observable(sector.l2mat, state)
            c2, c2_residual = state_observable(sector.c2mat, state)
            h_residual = norm(
                full_hmat * state - result.energies[state_index] * state,
            )
        else
            l2, _ = state_observable(reduced.l2, reduced_state)
            c2, _ = state_observable(reduced.c2, reduced_state)
            l2_residual = NaN
            c2_residual = NaN
            h_residual = NaN
        end
        push!(rows, (
            source="rb",
            sector_index=sector.index,
            sector_id=sector.id,
            state_index=state_index,
            energy=result.energies[state_index],
            l2=l2,
            ell=spin_from_l2(l2),
            c2=c2,
            representation=casimir_label(c2),
            l2_residual=l2_residual,
            c2_residual=c2_residual,
            h_residual=h_residual,
            vector_parity=sector.parity,
            ry=sector.ry,
            charge_q1=sector.q1,
            charge_q2=sector.q2,
            weyl_z1=sector.z1,
            weyl_z2=sector.z2,
            weyl_x=sector.x,
            basis_dimension=sector.basis.dim,
        ))
    end
    return rows
end

function solve_exact_point(model, u1, h1, config; diagnostics=false)
    sector_results = Any[]
    raw_rows = NamedTuple[]
    for sector in model.sectors
        result = eigensystem_exact(sector, u1, h1, config; residuals=diagnostics)
        push!(sector_results, result)
        append!(raw_rows, exact_sector_rows(sector, result; diagnostics=diagnostics))
    end
    levels = deduplicate_levels(raw_rows)
    data = identify_cft_data(levels)
    return (sector_results=sector_results, raw_rows=raw_rows, levels=levels, data=data)
end

function solve_rb_point(reduced_model, u1, h1; diagnostics=false)
    sector_results = Any[]
    raw_rows = NamedTuple[]
    for reduced in reduced_model.sectors
        result = eigensystem_rb(reduced, u1, h1)
        push!(sector_results, result)
        append!(raw_rows, rb_sector_rows(reduced, result, u1, h1; diagnostics=diagnostics))
    end
    levels = deduplicate_levels(raw_rows)
    data = identify_cft_data(levels)
    return (sector_results=sector_results, raw_rows=raw_rows, levels=levels, data=data)
end

function cft_cost(data)
    data.valid || return NaN
    return data.full_valid ? data.cost_full : data.cost_core
end

const PROTECTED_KEYS = (
    :delta_phi, :delta_s, :delta_t2, :delta_j, :delta_stress, :delta_t4,
)

function compare_cft(exact, rb)
    both_valid = exact.valid && rb.valid
    full_valid = both_valid && exact.full_valid && rb.full_valid
    protected_complete = both_valid && all(
        key -> isfinite(getproperty(exact, key)) &&
            isfinite(getproperty(rb, key)),
        PROTECTED_KEYS,
    )
    dimension_errors = protected_complete ? [
        abs(getproperty(exact, key) - getproperty(rb, key)) for key in PROTECTED_KEYS
    ] : Float64[]
    max_dimension_error = isempty(dimension_errors) ? Inf : maximum(dimension_errors)
    cost_error = full_valid ? abs(exact.cost_full - rb.cost_full) : Inf
    return (
        exact_valid=exact.valid,
        rb_valid=rb.valid,
        full_valid=full_valid,
        protected_complete=protected_complete,
        max_protected_dimension_error=max_dimension_error,
        tuning_cost_error=cost_error,
    )
end

function run_timing_blocks(model, reduced_model, config)
    rng = MersenneTwister(TIMING_SEED)
    permutation = randperm(rng, length(config.timing_points))
    block_size = length(config.timing_points) ÷ config.timing_blocks
    block_size * config.timing_blocks == length(config.timing_points) ||
        error("timing points do not divide evenly into blocks")
    exact_results = Dict{Int,Any}()
    rb_results = Dict{Int,Any}()
    block_rows = NamedTuple[]
    for block in 1:config.timing_blocks
        indices = permutation[((block - 1) * block_size + 1):(block * block_size)]
        direct_first = rand(rng, Bool)
        direct_seconds = 0.0
        rb_seconds = 0.0
        methods = direct_first ? (:direct, :rb) : (:rb, :direct)
        for method in methods
            GC.gc()
            started = time_ns()
            for point_index in indices
                u1, h1 = config.timing_points[point_index]
                if method == :direct
                    exact_results[point_index] = solve_exact_point(model, u1, h1, config)
                else
                    rb_results[point_index] = solve_rb_point(reduced_model, u1, h1)
                end
            end
            elapsed = (time_ns() - started) / 1.0e9
            if method == :direct
                direct_seconds = elapsed
            else
                rb_seconds = elapsed
            end
        end
        push!(block_rows, (
            block=block,
            first_method=direct_first ? "direct" : "rb",
            point_indices=join(indices, ';'),
            point_count=length(indices),
            direct_seconds=direct_seconds,
            rb_seconds=rb_seconds,
            block_speedup=direct_seconds / rb_seconds,
        ))
    end
    query_rows = NamedTuple[]
    spectra_rows = NamedTuple[]
    for point_index in eachindex(config.timing_points)
        u1, h1 = config.timing_points[point_index]
        exact = exact_results[point_index]
        rb = rb_results[point_index]
        comparison = compare_cft(exact.data, rb.data)
        push!(query_rows, merge((point_index=point_index, u1=u1, h1=h1), comparison))
        for level in exact.levels
            push!(spectra_rows, merge((point_index=point_index, u1=u1, h1=h1, method="direct"), level))
        end
        for level in rb.levels
            push!(spectra_rows, merge((point_index=point_index, u1=u1, h1=h1, method="rb"), level))
        end
    end
    return (
        block_rows=block_rows,
        query_rows=query_rows,
        spectra_rows=spectra_rows,
        direct_seconds=sum(row.direct_seconds for row in block_rows),
        rb_seconds=sum(row.rb_seconds for row in block_rows),
    )
end

function validation_holdouts(model, reduced_model, config)
    started = time_ns()
    state_rows = NamedTuple[]
    holdout_rows = NamedTuple[]
    spectra_rows = NamedTuple[]
    for (holdout_index, (u1, h1)) in enumerate(config.holdouts)
        exact = solve_exact_point(model, u1, h1, config; diagnostics=true)
        rb = solve_rb_point(reduced_model, u1, h1; diagnostics=true)
        comparison = compare_cft(exact.data, rb.data)
        max_energy_error = 0.0
        min_ritz_minus_exact = Inf
        max_ritz_residual_absolute = 0.0
        max_ritz_residual_relative = 0.0
        max_l2_residual = 0.0
        max_c2_residual = 0.0
        all_upper = true
        all_residual = true
        all_labels = true
        all_cutoff_clear = true
        angle_values = Float64[]
        for sector_position in eachindex(model.sectors)
            sector = model.sectors[sector_position]
            reduced = reduced_model.sectors[sector_position]
            exact_result = exact.sector_results[sector_position]
            rb_result = rb.sector_results[sector_position]
            exact_rows = exact.raw_rows[
                [row.sector_index == sector.index for row in exact.raw_rows]
            ]
            rb_rows = rb.raw_rows[
                [row.sector_index == sector.index for row in rb.raw_rows]
            ]
            cutoff_gap = exact_result.energies[sector.publish_count + 1] -
                exact_result.energies[sector.publish_count]
            cutoff_clear = cutoff_gap >= CUTOFF_GAP_TOL
            all_cutoff_clear &= cutoff_clear
            cluster_label_matches = fill(false, sector.publish_count)
            cluster_angles = fill(NaN, sector.publish_count)
            cluster_start = 1
            while cluster_start <= sector.publish_count
                cluster_stop = cluster_start
                while cluster_stop < sector.publish_count &&
                        exact_result.energies[cluster_stop + 1] -
                        exact_result.energies[cluster_stop] < CUTOFF_GAP_TOL
                    cluster_stop += 1
                end
                cluster_range = cluster_start:cluster_stop
                exact_labels = sort([
                    (exact_rows[index].ell, exact_rows[index].representation)
                    for index in cluster_range
                ])
                rb_labels = sort([
                    (rb_rows[index].ell, rb_rows[index].representation)
                    for index in cluster_range
                ])
                label_match = exact_labels == rb_labels
                exact_cluster = exact_result.states[:, cluster_range]
                rb_cluster = reduced.basis * rb_result.states[:, cluster_range]
                minimum_cosine = minimum(svdvals(exact_cluster' * rb_cluster))
                cluster_angle = acos(clamp(real(minimum_cosine), 0.0, 1.0))
                cluster_label_matches[cluster_range] .= label_match
                cluster_angles[cluster_range] .= cluster_angle
                cutoff_clear && push!(angle_values, cluster_angle)
                cluster_start = cluster_stop + 1
            end
            for state_index in 1:sector.publish_count
                exact_row = exact_rows[state_index]
                rb_row = rb_rows[state_index]
                energy_error = rb_row.energy - exact_row.energy
                residual_relative = rb_row.h_residual /
                    max(abs(rb_row.energy), 1.0)
                residual_ok = rb_row.h_residual <= RITZ_RESIDUAL_ABS_TOL &&
                    residual_relative <= RITZ_RESIDUAL_REL_TOL
                upper_ok = energy_error >= -RITZ_UPPER_TOL
                labels_ok = cluster_label_matches[state_index]
                principal_angle = cluster_angles[state_index]
                all_upper &= upper_ok
                all_residual &= residual_ok
                all_labels &= labels_ok
                max_energy_error = max(max_energy_error, abs(energy_error))
                min_ritz_minus_exact = min(min_ritz_minus_exact, energy_error)
                max_ritz_residual_absolute = max(
                    max_ritz_residual_absolute,
                    rb_row.h_residual,
                )
                max_ritz_residual_relative = max(
                    max_ritz_residual_relative,
                    residual_relative,
                )
                max_l2_residual = max(max_l2_residual, exact_row.l2_residual, rb_row.l2_residual)
                max_c2_residual = max(max_c2_residual, exact_row.c2_residual, rb_row.c2_residual)
                push!(state_rows, (
                    holdout_index=holdout_index,
                    u1=u1,
                    h1=h1,
                    sector_index=sector.index,
                    sector_id=sector.id,
                    state_index=state_index,
                    exact_energy=exact_row.energy,
                    ritz_energy=rb_row.energy,
                    ritz_minus_exact=energy_error,
                    exact_h_residual=exact_result.h_residuals[state_index],
                    ritz_h_residual=rb_row.h_residual,
                    residual_absolute_threshold=RITZ_RESIDUAL_ABS_TOL,
                    residual_relative=residual_relative,
                    residual_relative_threshold=RITZ_RESIDUAL_REL_TOL,
                    residual_ok=residual_ok,
                    upper_bound_ok=upper_ok,
                    exact_l2=exact_row.l2,
                    ritz_l2=rb_row.l2,
                    exact_l2_residual=exact_row.l2_residual,
                    ritz_l2_residual=rb_row.l2_residual,
                    exact_c2=exact_row.c2,
                    ritz_c2=rb_row.c2,
                    exact_c2_residual=exact_row.c2_residual,
                    ritz_c2_residual=rb_row.c2_residual,
                    exact_label=exact_row.representation,
                    ritz_label=rb_row.representation,
                    label_match=labels_ok,
                    cutoff_gap=cutoff_gap,
                    cutoff_clear=cutoff_clear,
                    principal_angle_radians=principal_angle,
                    principal_angle_applicable=cutoff_clear,
                ))
            end
        end
        for level in exact.levels
            push!(spectra_rows, merge((holdout_index=holdout_index, u1=u1, h1=h1, method="direct"), level))
        end
        for level in rb.levels
            push!(spectra_rows, merge((holdout_index=holdout_index, u1=u1, h1=h1, method="rb"), level))
        end
        max_angle = isempty(angle_values) ? NaN : maximum(angle_values)
        push!(holdout_rows, merge((
            holdout_index=holdout_index,
            u1=u1,
            h1=h1,
            max_state_energy_absolute_error=max_energy_error,
            min_ritz_minus_exact=min_ritz_minus_exact,
            max_ritz_residual_absolute=max_ritz_residual_absolute,
            max_ritz_residual_relative=max_ritz_residual_relative,
            max_l2_residual=max_l2_residual,
            max_c2_residual=max_c2_residual,
            max_applicable_principal_angle=max_angle,
            ordered_upper_bounds_ok=all_upper,
            ritz_residuals_ok=all_residual,
            labels_ok=all_labels,
            publication_cutoff_clear=all_cutoff_clear,
        ), comparison))
    end
    return (
        state_rows=state_rows,
        holdout_rows=holdout_rows,
        spectra_rows=spectra_rows,
        validation_seconds=(time_ns() - started) / 1.0e9,
    )
end

function five_point_derivative(f, x, step)
    return (-f(x + 2step) + 8f(x + step) - 8f(x - step) + f(x - 2step)) /
        (12step)
end

function stable_fd_derivative(f, x)
    coarse = five_point_derivative(f, x, FD_STEP)
    fine = five_point_derivative(f, x, FD_STEP / 2)
    return (16fine - coarse) / 15, abs(fine - coarse)
end

mixed_tolerance(value, reference) = abs(value - reference) <= 1.0e-9 ||
    abs(value - reference) / max(abs(reference), 1.0e-30) <= 1.0e-7

function ground_slope_check(model, reduced_model, config)
    u1, h1 = config.holdouts[1]
    sector = model.sectors[1]
    reduced = reduced_model.sectors[1]
    exact = eigensystem_exact(sector, u1, h1, config; residuals=true, count=2)
    rb = eigensystem_rb(reduced, u1, h1)
    gap = exact.energies[2] - exact.energies[1]
    exact_state = exact.states[:, 1]
    rb_state = rb.states[:, 1]
    exact_hf_u = real(dot(exact_state, sector.au * exact_state))
    exact_hf_h = real(dot(exact_state, sector.ah * exact_state))
    rb_u = real(dot(rb_state, reduced.au * rb_state))
    rb_h = real(dot(rb_state, reduced.ah * rb_state))
    energy_u(value) = eigensystem_exact(sector, value, h1, config; count=1).energies[1]
    energy_h(value) = eigensystem_exact(sector, u1, value, config; count=1).energies[1]
    fd_u, fd_u_stability = stable_fd_derivative(energy_u, u1)
    fd_h, fd_h_stability = stable_fd_derivative(energy_h, h1)
    applicable = gap >= CUTOFF_GAP_TOL
    passed = !applicable || (
        mixed_tolerance(rb_u, exact_hf_u) && mixed_tolerance(exact_hf_u, fd_u) &&
        mixed_tolerance(rb_h, exact_hf_h) && mixed_tolerance(exact_hf_h, fd_h)
    )
    return [(
        u1=u1,
        h1=h1,
        exact_ground_gap=gap,
        applicable=applicable,
        exact_hf_u=exact_hf_u,
        rb_analytic_u=rb_u,
        finite_difference_u=fd_u,
        fd_u_stability=fd_u_stability,
        rb_vs_exact_u_absolute=abs(rb_u - exact_hf_u),
        exact_vs_fd_u_absolute=abs(exact_hf_u - fd_u),
        exact_hf_h=exact_hf_h,
        rb_analytic_h=rb_h,
        finite_difference_h=fd_h,
        fd_h_stability=fd_h_stability,
        rb_vs_exact_h_absolute=abs(rb_h - exact_hf_h),
        exact_vs_fd_h_absolute=abs(exact_hf_h - fd_h),
        passed=passed,
    )]
end

function proc_status_kib(key)
    Sys.islinux() || return nothing
    for line in eachline("/proc/self/status")
        startswith(line, key * ":") || continue
        fields = split(line)
        length(fields) >= 2 || return nothing
        return parse(Int, fields[2])
    end
    return nothing
end

function build_summary(model, reduced_model, timing, validation, slope_rows, affine_rows, config, total_seconds)
    maximum_affine = maximum(row.action_relative_error for row in affine_rows)
    maximum_raw_hermiticity = maximum(row.raw_relative_error for row in model.hermiticity_rows)
    maximum_energy_error = maximum(row.max_state_energy_absolute_error for row in validation.holdout_rows)
    minimum_ritz_difference = minimum(row.min_ritz_minus_exact for row in validation.holdout_rows)
    maximum_protected_error = maximum(row.max_protected_dimension_error for row in validation.holdout_rows)
    protected_complete = all(row.protected_complete for row in validation.holdout_rows)
    maximum_cost_error = maximum(row.tuning_cost_error for row in validation.holdout_rows)
    maximum_l2 = maximum(row.max_l2_residual for row in validation.holdout_rows)
    maximum_c2 = maximum(row.max_c2_residual for row in validation.holdout_rows)
    maximum_ritz_residual_absolute = maximum(
        row.max_ritz_residual_absolute for row in validation.holdout_rows
    )
    maximum_ritz_residual_relative = maximum(
        row.max_ritz_residual_relative for row in validation.holdout_rows
    )
    applicable_angles = [row.max_applicable_principal_angle for row in validation.holdout_rows if isfinite(row.max_applicable_principal_angle)]
    maximum_angle = isempty(applicable_angles) ? NaN : maximum(applicable_angles)
    total_rank = sum(row.retained_rank for row in reduced_model.rows)
    total_columns = sum(row.snapshot_columns for row in reduced_model.rows)
    maximum_condition = maximum(row.retained_condition for row in reduced_model.rows)
    direct_per_query = timing.direct_seconds / length(config.timing_points)
    rb_per_query = timing.rb_seconds / length(config.timing_points)
    savings = direct_per_query - rb_per_query
    break_even = savings > 0 ? reduced_model.offline_seconds / savings : Inf
    gates = Dict{String,Any}(
        "raw_hermiticity" => Dict("status" => maximum_raw_hermiticity <= AFFINE_TOL ? "pass" : "fail", "value" => maximum_raw_hermiticity, "threshold" => AFFINE_TOL),
        "affine_action" => Dict("status" => maximum_affine <= AFFINE_TOL ? "pass" : "fail", "value" => maximum_affine, "threshold" => AFFINE_TOL),
        "holdout_count" => Dict("status" => length(config.holdouts) >= (config.mode == :cluster ? 10 : 2) ? "pass" : "fail", "value" => length(config.holdouts)),
        "finite_full_cft" => Dict("status" => all(row.full_valid for row in validation.holdout_rows) ? "pass" : "fail"),
        "ritz_upper_bound" => Dict("status" => all(row.ordered_upper_bounds_ok for row in validation.holdout_rows) ? "pass" : "fail", "minimum_ritz_minus_exact" => minimum_ritz_difference, "tolerance" => RITZ_UPPER_TOL),
        "ritz_residual" => Dict(
            "status" => all(row.ritz_residuals_ok for row in validation.holdout_rows) ? "pass" : "fail",
            "max_absolute" => maximum_ritz_residual_absolute,
            "absolute_threshold" => RITZ_RESIDUAL_ABS_TOL,
            "max_relative" => maximum_ritz_residual_relative,
            "relative_threshold" => RITZ_RESIDUAL_REL_TOL,
        ),
        "state_energy" => Dict("status" => maximum_energy_error <= PHYSICS_ABS_TOL ? "pass" : "fail", "value" => maximum_energy_error, "threshold" => PHYSICS_ABS_TOL),
        "protected_dimensions" => Dict(
            "status" => protected_complete && maximum_protected_error <= PHYSICS_ABS_TOL ? "pass" : "fail",
            "complete" => protected_complete,
            "value" => maximum_protected_error,
            "threshold" => PHYSICS_ABS_TOL,
        ),
        "tuning_cost" => Dict("status" => maximum_cost_error <= PHYSICS_ABS_TOL ? "pass" : "fail", "value" => maximum_cost_error, "threshold" => PHYSICS_ABS_TOL),
        "l2_c2_labels" => Dict("status" => max(maximum_l2, maximum_c2) <= LABEL_RESIDUAL_TOL && all(row.labels_ok for row in validation.holdout_rows) ? "pass" : "fail", "max_l2_residual" => maximum_l2, "max_c2_residual" => maximum_c2, "threshold" => LABEL_RESIDUAL_TOL),
        "principal_angles" => Dict("status" => isempty(applicable_angles) ? "unmeasured" : (maximum_angle <= PRINCIPAL_ANGLE_TOL ? "pass" : "fail"), "value" => maximum_angle, "threshold" => PRINCIPAL_ANGLE_TOL),
        "publication_cutoff" => Dict("status" => all(row.publication_cutoff_clear for row in validation.holdout_rows) ? "pass" : "fail", "threshold_gap" => CUTOFF_GAP_TOL),
        "rank_condition" => Dict("status" => total_rank < total_columns && maximum_condition <= CONDITION_LIMIT ? "pass" : "fail", "total_rank" => total_rank, "snapshot_columns" => total_columns, "max_condition" => maximum_condition),
        "ground_slopes" => Dict("status" => slope_rows[1].applicable ? (slope_rows[1].passed ? "pass" : "fail") : "conditional_unmeasured"),
    )
    required_statuses = [entry["status"] for entry in values(gates) if entry["status"] != "conditional_unmeasured" && entry["status"] != "unmeasured"]
    validation_pass = !in("fail", required_statuses)
    return Dict{String,Any}(
        "schema_version" => PILOT_SCHEMA,
        "run_id" => PILOT_RUN_ID,
        "mode" => string(config.mode),
        "scope" => Dict(
            "nm" => config.nm,
            "sector_count" => length(model.sectors),
            "published_states_per_full_sector" => config.published_states,
            "guard_states" => config.guard_states,
            "snapshots" => length(config.snapshots),
            "timing_queries" => length(config.timing_points),
            "holdouts" => length(config.holdouts),
        ),
        "timing_seconds" => Dict(
            "common_setup" => model.setup_seconds,
            "offline_snapshots_svd_projection" => reduced_model.offline_seconds,
            "matched_direct_queries" => timing.direct_seconds,
            "matched_rb_queries" => timing.rb_seconds,
            "matched_online_speedup" => timing.direct_seconds / timing.rb_seconds,
            "holdout_validation" => validation.validation_seconds,
            "total_audited_workflow" => total_seconds,
            "amortized_break_even_queries" => break_even,
            "break_even_definition" => "offline/(direct_per_query-rb_per_query); common setup and RB-only validation excluded",
        ),
        "compression" => Dict(
            "total_rank" => total_rank,
            "total_snapshot_columns" => total_columns,
            "maximum_retained_condition" => maximum_condition,
        ),
        "numerical" => Dict(
            "max_affine_action_relative_error" => maximum_affine,
            "max_raw_hermiticity_relative_error" => maximum_raw_hermiticity,
            "max_state_energy_absolute_error" => maximum_energy_error,
            "min_ritz_minus_exact" => minimum_ritz_difference,
            "max_protected_dimension_absolute_error" => maximum_protected_error,
            "max_tuning_cost_absolute_error" => maximum_cost_error,
            "max_l2_residual" => maximum_l2,
            "max_c2_residual" => maximum_c2,
            "max_ritz_residual_absolute" => maximum_ritz_residual_absolute,
            "max_ritz_residual_relative" => maximum_ritz_residual_relative,
            "max_applicable_principal_angle_radians" => maximum_angle,
        ),
        "runtime" => Dict(
            "julia_version" => string(VERSION),
            "fuzzified_version" => string(Base.pkgversion(FuzzifiED)),
            "julia_threads" => Threads.nthreads(),
            "fuzzified_threads" => FuzzifiED.NumThreads,
            "blas_threads" => BLAS.get_num_threads(),
            "blas_vendor" => string(BLAS.vendor()),
            "process_vmhwm_kib" => proc_status_kib("VmHWM"),
            "process_vmrss_kib_at_end" => proc_status_kib("VmRSS"),
        ),
        "gates" => gates,
        "validation_pass" => validation_pass,
        "result" => config.mode == :cluster ? (validation_pass ? "cluster_multisector_validation_pass" : "cluster_multisector_validation_fail") : (validation_pass ? "smoke_pass" : "smoke_diagnostic_fail"),
    )
end

function main(args=ARGS)
    opt = parse_pilot_cli(args)
    config = pilot_config(opt)
    mkpath(config.outdir)
    BLAS.set_num_threads(1)
    FuzzifiED.NumThreads = config.num_th
    FuzzifiED.ElementType = Float64
    FuzzifiED.SilentStd = true
    total_started = time_ns()
    println("run_id=$(PILOT_RUN_ID) mode=$(config.mode) nm=$(config.nm)")
    println("Julia=$(VERSION) FuzzifiED=$(Base.pkgversion(FuzzifiED)) FuzzifiED_threads=$(FuzzifiED.NumThreads)")
    println("H=H_density-U1*H_gradient+h1*H_field")

    model = build_affine_model(config)
    write_csv_pilot(joinpath(config.outdir, "raw_component_hermiticity.csv"), model.hermiticity_rows)
    affine_rows = affine_checks(model, config)
    write_csv_pilot(joinpath(config.outdir, "affine_checks.csv"), affine_rows)

    reduced_model = build_reduced_model(model, config)
    write_csv_pilot(joinpath(config.outdir, "sector_manifest.csv"), model.manifest_rows)
    write_csv_pilot(joinpath(config.outdir, "reduced_sector_summary.csv"), reduced_model.rows)

    timing = run_timing_blocks(model, reduced_model, config)
    write_csv_pilot(joinpath(config.outdir, "timing_blocks.csv"), timing.block_rows)
    write_csv_pilot(joinpath(config.outdir, "timing_queries.csv"), timing.query_rows)
    write_csv_pilot(joinpath(config.outdir, "timing_spectra.csv"), timing.spectra_rows)

    validation = validation_holdouts(model, reduced_model, config)
    write_csv_pilot(joinpath(config.outdir, "holdouts.csv"), validation.holdout_rows)
    write_csv_pilot(joinpath(config.outdir, "validation_states.csv"), validation.state_rows)
    write_csv_pilot(joinpath(config.outdir, "validation_spectra.csv"), validation.spectra_rows)

    slope_rows = ground_slope_check(model, reduced_model, config)
    write_csv_pilot(joinpath(config.outdir, "ground_slopes.csv"), slope_rows)
    total_seconds = (time_ns() - total_started) / 1.0e9
    summary = build_summary(
        model, reduced_model, timing, validation, slope_rows, affine_rows,
        config, total_seconds,
    )
    write_json_pilot(joinpath(config.outdir, "benchmark_summary.json"), summary)
    result_label = summary["result"]
    validation_pass = summary["validation_pass"]
    println("result=$result_label validation_pass=$validation_pass")
    @printf("setup=%.3fs offline=%.3fs direct=%.3fs rb=%.3fs validation=%.3fs total=%.3fs\n",
        model.setup_seconds, reduced_model.offline_seconds, timing.direct_seconds,
        timing.rb_seconds, validation.validation_seconds, total_seconds)
    println("summary=$(joinpath(config.outdir, "benchmark_summary.json"))")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
