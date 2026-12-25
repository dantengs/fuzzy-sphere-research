#!/usr/bin/env julia

const SCRIPT_STARTED_NS = time_ns()

using LinearAlgebra

include(joinpath(@__DIR__, "FourTowerRBMAdapter.jl"))
using .FourTowerRBMAdapter
using .FourTowerRBMAdapter.RBMCore

const SNAPSHOT_COUPLINGS = [-0.925, -0.915, -0.905]
const QUERY_COUPLINGS = [-0.920, -0.910]
const N_STATES = 4
const ENERGY_TOL = 1.0e-7
const RESIDUAL_TOL = 1.0e-8
const ORTHOGONALITY_TOL = 1.0e-10
const FIDELITY_TOL = 1.0e-8
const ACTION_TOL = 1.0e-12
const RITZ_LOWER_TOL = 1.0e-9
const CERTIFICATE_TOL = 1.0e-8

const KNOWN_TUNED_ENERGIES = Dict(
    6 => [
        7.661140392733615,
        8.851069005643364,
        10.633087815874280,
        10.633087815874308,
    ],
    8 => [
        10.872350335193055,
        11.904361151320778,
        13.445224148872832,
        13.445224148872926,
    ],
)

function arguments(args)
    values = Dict{String,String}(
        "n" => "6",
        "krylov-dim" => "160",
        "online-repeats" => "7",
        "blas-threads" => "1",
    )
    for argument in args
        startswith(argument, "--") || error("expected --key=value, got $argument")
        pieces = split(argument[3:end], "="; limit=2)
        length(pieces) == 2 || error("expected --key=value, got $argument")
        values[lowercase(pieces[1])] = pieces[2]
    end
    N = parse(Int, values["n"])
    outdir = get(values, "outdir", joinpath(@__DIR__, "results", "exact_l_n$(N)"))
    return (
        N=N,
        krylov_dim=parse(Int, values["krylov-dim"]),
        online_repeats=parse(Int, values["online-repeats"]),
        blas_threads=parse(Int, values["blas-threads"]),
        outdir=abspath(outdir),
    )
end

relative_error(x, y) = norm(x - y) / max(norm(y), 1.0)

function action_equivalence(backend)
    x = [sin(0.137 * i) + cos(0.071 * i * i) for i in 1:backend.dimension]
    x ./= norm(x)
    if backend.N == 6
        den_error = relative_error(apply_hden(backend, x), backend.dense_hden * x)
        pair_error = relative_error(apply_hpair(backend, x), backend.dense_hpair * x)
        return max(den_error, pair_error), den_error, pair_error
    elseif backend.N == 8
        native = FourTowerRBMAdapter.FourTowerDQCP.PackedFourOperator(
            backend.native, :H,
        )
        affine_error = relative_error(apply_affine(backend, -0.915, x), native * x)
        return affine_error, NaN, NaN
    end
    error("direct action equivalence is defined for N=6 or N=8")
end

function query_regression(backend, model, coupling, krylov_dim)
    exact = solve_lowest(backend, coupling, N_STATES; krylov_dim=krylov_dim)
    approximate = ritz(model, coupling, N_STATES)
    direct_absolute, direct_normalized = direct_residuals(
        states -> apply_affine(backend, coupling, states),
        approximate.energies, approximate.states,
    )
    energy_errors = abs.(approximate.energies - exact.energies)
    ritz_margins = approximate.energies - exact.energies
    full_fidelity, _ = principal_subspace_fidelity(
        exact.states, approximate.states,
    )
    pair_fidelity, _ = principal_subspace_fidelity(
        exact.states[:, 3:4], approximate.states[:, 3:4],
    )
    state_fidelity = minimum(
        abs2(dot(exact.states[:, index], approximate.states[:, index]))
        for index in 1:2
    )
    approximate_orthogonality = opnorm(
        approximate.states' * approximate.states - I, Inf,
    )
    certificate_discrepancy = maximum(abs.(
        approximate.residual_normalized - direct_normalized
    ))
    finite = all(isfinite, exact.energies) && all(isfinite, exact.states) &&
        all(isfinite, approximate.energies) && all(isfinite, approximate.states) &&
        all(isfinite, direct_absolute) && all(isfinite, direct_normalized)
    return (
        coupling=Float64(coupling),
        exact=exact,
        approximate=approximate,
        direct_normalized=direct_normalized,
        max_energy_error=maximum(energy_errors),
        min_ritz_margin=minimum(ritz_margins),
        full_subspace_fidelity=full_fidelity,
        degenerate_pair_fidelity=pair_fidelity,
        nondegenerate_state_fidelity=state_fidelity,
        exact_pair_splitting=abs(exact.energies[4] - exact.energies[3]),
        approximate_pair_splitting=abs(
            approximate.energies[4] - approximate.energies[3]
        ),
        exact_orthogonality=exact.orthogonality_error,
        approximate_orthogonality=approximate_orthogonality,
        certificate_discrepancy=certificate_discrepancy,
        finite=finite,
    )
end

toml_escape(value::AbstractString) = replace(
    replace(value, "\\" => "\\\\"), "\"" => "\\\"",
)
toml_value(value::AbstractString) = "\"$(toml_escape(value))\""
toml_value(value::Bool) = value ? "true" : "false"
toml_value(value::Real) = isfinite(value) ? string(value) : toml_value(string(value))
toml_value(values::AbstractVector) = "[" * join(toml_value.(values), ", ") * "]"

function write_section(io, name, pairs)
    println(io, "[$name]")
    for (key, value) in pairs
        println(io, key, " = ", toml_value(value))
    end
    println(io)
end

function write_snapshot_csv(path, snapshots)
    open(path, "w") do io
        println(io, "coupling,state_index,energy,normalized_residual,accepted,innovation,eigensolve_wall_seconds,solver_iterations")
        for row in snapshots
            println(io, join((
                row.coupling, row.state_index, row.energy, row.exact_residual,
                row.accepted, row.innovation, row.solve_seconds,
                row.iterations,
            ), ','))
        end
    end
end

function write_query_csv(path, queries)
    open(path, "w") do io
        println(io, join((
            "coupling", "state_index", "exact_energy", "ec_energy",
            "energy_absolute_error", "exact_normalized_residual",
            "ec_certificate_normalized_residual", "ec_direct_normalized_residual",
            "exact_solve_wall_seconds", "full_subspace_fidelity",
            "degenerate_pair_fidelity", "nondegenerate_state_fidelity",
            "exact_orthogonality_inf", "ec_orthogonality_inf",
            "exact_pair_splitting", "ec_pair_splitting", "solver_iterations",
        ), ','))
        for query in queries, state_index in 1:N_STATES
            println(io, join((
                query.coupling, state_index, query.exact.energies[state_index],
                query.approximate.energies[state_index],
                abs(query.approximate.energies[state_index] -
                    query.exact.energies[state_index]),
                query.exact.residual_normalized[state_index],
                query.approximate.residual_normalized[state_index],
                query.direct_normalized[state_index], query.exact.seconds,
                query.full_subspace_fidelity, query.degenerate_pair_fidelity,
                query.nondegenerate_state_fidelity,
                query.exact_orthogonality, query.approximate_orthogonality,
                query.exact_pair_splitting, query.approximate_pair_splitting,
                query.exact.iterations,
            ), ','))
        end
    end
end

function main(args=ARGS)
    config = arguments(args)
    config.N in (6, 8) || error("runner supports the validated N=6/N=8 backends")
    config.online_repeats >= 3 || error("online repeats must be at least three")
    BLAS.set_num_threads(config.blas_threads)
    mkpath(config.outdir)

    workload_started = time_ns()
    rss_at_start = Int(Sys.maxrss())
    backend = nothing
    build_seconds = @elapsed backend = build_four_tower_backend(config.N)
    rss_after_build = Int(Sys.maxrss())
    native_summary_bytes = Base.summarysize(backend.native)
    action_error, den_action_error, pair_action_error = action_equivalence(backend)

    training = train_ec(
        backend, SNAPSHOT_COUPLINGS;
        snapshot_states=N_STATES, krylov_dim=config.krylov_dim,
    )
    rss_after_training = Int(Sys.maxrss())
    model_summary_bytes = Base.summarysize(training.model)
    snapshot_eigensolve_seconds = sum(
        row.solve_seconds for row in training.snapshots if row.state_index == 1
    )
    projection_seconds = max(training.seconds - snapshot_eigensolve_seconds, 0.0)

    queries = [
        query_regression(
            backend, training.model, coupling, config.krylov_dim,
        ) for coupling in QUERY_COUPLINGS
    ]
    rss_after_queries = Int(Sys.maxrss())
    query_eigensolve_seconds = sum(query.exact.seconds for query in queries)

    online = online_timing(config.online_repeats) do
        sum(sum(ritz(training.model, coupling, N_STATES).energies)
            for coupling in QUERY_COUPLINGS)
    end

    tuned_rows = [
        row for row in training.snapshots if row.coupling == -0.915
    ]
    tuned_energies = [row.energy for row in tuned_rows]
    tuned_reference_error = maximum(abs.(
        tuned_energies - KNOWN_TUNED_ENERGIES[config.N]
    ))
    tuned_reference_seconds = first(tuned_rows).solve_seconds
    rss_final = Int(Sys.maxrss())
    workload_seconds = (time_ns() - workload_started) / 1e9
    script_seconds = (time_ns() - SCRIPT_STARTED_NS) / 1e9

    worst_snapshot_residual = maximum(row.exact_residual for row in training.snapshots)
    worst_query_exact_residual = maximum(
        maximum(query.exact.residual_normalized) for query in queries
    )
    worst_query_ec_residual = maximum(
        maximum(query.direct_normalized) for query in queries
    )
    max_energy_error = maximum(query.max_energy_error for query in queries)
    min_ritz_margin = minimum(query.min_ritz_margin for query in queries)
    min_full_fidelity = minimum(query.full_subspace_fidelity for query in queries)
    min_pair_fidelity = minimum(query.degenerate_pair_fidelity for query in queries)
    min_state_fidelity = minimum(
        query.nondegenerate_state_fidelity for query in queries
    )
    worst_exact_orthogonality = maximum(
        query.exact_orthogonality for query in queries
    )
    worst_ec_orthogonality = maximum(
        query.approximate_orthogonality for query in queries
    )
    worst_certificate_discrepancy = maximum(
        query.certificate_discrepancy for query in queries
    )
    finite_pass = all(query.finite for query in queries) &&
        all(isfinite, [
            action_error, tuned_reference_error, worst_snapshot_residual,
            worst_query_exact_residual, worst_query_ec_residual,
            max_energy_error, min_ritz_margin, min_full_fidelity,
            min_pair_fidelity, min_state_fidelity,
            training.orthogonality.error_inf, training.orthogonality.condition,
        ])

    gates = [
        "finite" => finite_pass,
        "affine_action_equivalence" => action_error <= ACTION_TOL,
        "known_tuned_spectrum" => tuned_reference_error <= 1.0e-9,
        "snapshot_exact_residual" => worst_snapshot_residual <= RESIDUAL_TOL,
        "query_exact_residual" => worst_query_exact_residual <= RESIDUAL_TOL,
        "query_ec_direct_residual" => worst_query_ec_residual <= RESIDUAL_TOL,
        "energy" => max_energy_error <= ENERGY_TOL,
        "ritz_upper_bound" => min_ritz_margin >= -RITZ_LOWER_TOL,
        "reduced_basis_orthogonality" =>
            training.orthogonality.error_inf <= ORTHOGONALITY_TOL &&
            training.orthogonality.condition <= 1.0 + ORTHOGONALITY_TOL,
        "query_orthogonality" => max(
            worst_exact_orthogonality, worst_ec_orthogonality,
        ) <= ORTHOGONALITY_TOL,
        "four_state_subspace" => min_full_fidelity >= 1.0 - FIDELITY_TOL,
        "degenerate_pair_subspace" => min_pair_fidelity >= 1.0 - FIDELITY_TOL,
        "nondegenerate_states" => min_state_fidelity >= 1.0 - FIDELITY_TOL,
        "residual_certificate" =>
            worst_certificate_discrepancy <= CERTIFICATE_TOL,
    ]
    physics_pass = all(last, gates)

    summary_path = joinpath(config.outdir, "summary.toml")
    open(summary_path, "w") do io
        write_section(io, "identity", [
            "schema_version" => "exact-l-rbm-ec-v1",
            "N" => config.N,
            "particle_number" => 2config.N,
            "two_L" => 0,
            "q1" => 0,
            "q2" => 0,
            "basis_dimension" => backend.dimension,
            "backend" => backend.label,
            "backend_solver" => string(backend.solver),
        ])
        write_section(io, "grid", [
            "snapshot_couplings" => SNAPSHOT_COUPLINGS,
            "query_couplings" => QUERY_COUPLINGS,
            "snapshot_states" => N_STATES,
            "query_states" => N_STATES,
            "krylov_dimension" => config.krylov_dim,
        ])
        write_section(io, "resources", [
            "julia_version" => string(VERSION),
            "julia_threads" => Threads.nthreads(),
            "blas_threads" => BLAS.get_num_threads(),
            "logical_cpu_threads" => Sys.CPU_THREADS,
            "slurm_cpus_per_task" => get(ENV, "SLURM_CPUS_PER_TASK", "unset"),
            "wall_thread_core_hours_upper_bound" =>
                script_seconds * Threads.nthreads() / 3600,
            "core_hour_note" =>
                "allocated Julia-thread wall product; not measured process CPU time and not a linear-scaling estimate",
        ])
        write_section(io, "timing_seconds", [
            "backend_build_wall" => build_seconds,
            "snapshot_training_wall" => training.seconds,
            "snapshot_eigensolves_wall_sum" => snapshot_eigensolve_seconds,
            "projection_and_basis_wall_derived" => projection_seconds,
            "query_exact_eigensolves_wall_sum" => query_eigensolve_seconds,
            "tuned_reference_eigensolve_wall_in_snapshot" =>
                tuned_reference_seconds,
            "online_warm_excluded_min" => online.minimum,
            "online_warm_excluded_median" => online.median,
            "online_warm_excluded_max" => online.maximum,
            "online_repeats" => config.online_repeats,
            "online_samples" => online.samples,
            "total_workload_wall" => workload_seconds,
            "total_runner_wall_from_script_entry" => script_seconds,
        ])
        write_section(io, "memory_bytes", [
            "peak_rss_at_start" => rss_at_start,
            "peak_rss_after_build" => rss_after_build,
            "peak_rss_after_training" => rss_after_training,
            "peak_rss_after_queries" => rss_after_queries,
            "peak_rss_final" => rss_final,
            "peak_rss_increment_from_start" => max(rss_final - rss_at_start, 0),
            "backend_native_summarysize" => native_summary_bytes,
            "reduced_model_summarysize" => model_summary_bytes,
        ])
        write_section(io, "diagnostics", Any[
            "affine_action_relative_error" => action_error,
            "hden_action_relative_error" => den_action_error,
            "hpair_action_relative_error" => pair_action_error,
            "tuned_reference_max_energy_error" => tuned_reference_error,
            "worst_snapshot_normalized_residual" => worst_snapshot_residual,
            "worst_query_exact_normalized_residual" => worst_query_exact_residual,
            "worst_query_ec_direct_normalized_residual" => worst_query_ec_residual,
            "max_query_energy_absolute_error" => max_energy_error,
            "minimum_ritz_margin" => min_ritz_margin,
            "minimum_four_state_subspace_fidelity" => min_full_fidelity,
            "minimum_degenerate_pair_subspace_fidelity" => min_pair_fidelity,
            "minimum_nondegenerate_state_fidelity" => min_state_fidelity,
            "reduced_rank" => size(training.model.Q, 2),
            "reduced_basis_orthogonality_inf" =>
                training.orthogonality.error_inf,
            "reduced_basis_condition" => training.orthogonality.condition,
            "worst_query_exact_orthogonality_inf" => worst_exact_orthogonality,
            "worst_query_ec_orthogonality_inf" => worst_ec_orthogonality,
            "worst_residual_certificate_discrepancy" =>
                worst_certificate_discrepancy,
        ])
        write_section(io, "thresholds", [
            "action_relative" => ACTION_TOL,
            "energy_absolute" => ENERGY_TOL,
            "normalized_residual" => RESIDUAL_TOL,
            "orthogonality_inf" => ORTHOGONALITY_TOL,
            "fidelity_loss" => FIDELITY_TOL,
            "ritz_lower_slack" => RITZ_LOWER_TOL,
            "certificate_discrepancy" => CERTIFICATE_TOL,
        ])
        write_section(io, "artifact_schema", [
            "summary_toml" =>
                "identity, grid, resources, split timing, memory, diagnostics, thresholds, and pass/fail gates",
            "snapshots_csv" =>
                "per-state exact-L snapshot energy, residual, rank decision, wall time, and iterations",
            "queries_csv" =>
                "independent exact-L versus EC energy, residual, orthogonality, and degenerate-subspace regression",
        ])
        write_section(io, "gates", vcat(gates, ["physics_pass" => physics_pass]))
    end
    write_snapshot_csv(joinpath(config.outdir, "snapshots.csv"), training.snapshots)
    write_query_csv(joinpath(config.outdir, "queries.csv"), queries)

    certification = physics_pass ? "CERTIFIED" : "NOT_CERTIFIED"
    println("exact-L RBM/EC N=$(config.N): $certification")
    println("dimension=$(backend.dimension) reduced_rank=$(size(training.model.Q, 2))")
    println("max_energy_error=$max_energy_error worst_ec_residual=$worst_query_ec_residual")
    println("min_pair_fidelity=$min_pair_fidelity action_error=$action_error")
    println("workload_wall_seconds=$workload_seconds runner_wall_seconds=$script_seconds peak_rss_bytes=$rss_final")
    println("artifact=$summary_path")
    physics_pass || error("exact-L RBM/EC scientific gates failed")
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
