#!/usr/bin/env julia

const SCRIPT_STARTED_NS = time_ns()

using LinearAlgebra

include(joinpath(@__DIR__, "FourTowerCompactRBMAdapter.jl"))
using .FourTowerCompactRBMAdapter
using .FourTowerCompactRBMAdapter.FourTowerRBMAdapter
using .FourTowerCompactRBMAdapter.FourTowerRBMAdapter.RBMCore

const N = 9
const NE = 18
const EXPECTED_DIMENSION = 14_238
const N_STATES = 4
const QUERY_EXACT_STATES = 5
const SNAPSHOT_COUPLINGS = [-0.920, -0.9175, -0.9125, -0.910]
const QUERY_COUPLING = -0.915

const ACTION_TOL = 1.0e-12
const ENERGY_TOL = 1.0e-7
const RESIDUAL_TOL = 1.0e-8
const ORTHOGONALITY_TOL = 1.0e-10
const FIDELITY_TOL = 1.0e-8
const RITZ_LOWER_TOL = 1.0e-9
const CERTIFICATE_TOL = 1.0e-8
const BOUNDARY_GAP_TOL = 1.0e-6
const REFERENCE_SOURCE = "optimization/rbm_exact_l_j_scheme_n9_20260913/exact_l_backend/FourTowerCD8.jl"
const REFERENCE_SOURCE_SHA256 = "fbf3f31b2d5afedc543d3997d5faa6771fb3a07ad2764030070b708e3a495f54"
const REFERENCE_STATUS = "optimization/rbm_exact_l_j_scheme_n9_20260913/exact_l_backend/CD8_STATUS.md"
const REFERENCE_STATUS_SHA256 = "1a1c47e483dea5370a3852a2bea56c95025a10ff39339d2d9fbbd1ab131da4f5"
const REFERENCE_COMMAND = "include(FourTowerCD8.jl); using .FourTowerCD8; FourTowerCD8.n9_compact_matvec() [nev=4, krylov_dim=120]"

struct WindowsFileTime
    low::UInt32
    high::UInt32
end

struct LinuxTimespec
    seconds::Clong
    nanoseconds::Clong
end

function process_cpu_seconds()
    if Sys.iswindows()
        handle = ccall(
            (:GetCurrentProcess, "kernel32"), stdcall, Ptr{Cvoid}, (),
        )
        creation = Ref{WindowsFileTime}()
        exit_time = Ref{WindowsFileTime}()
        kernel = Ref{WindowsFileTime}()
        user = Ref{WindowsFileTime}()
        ok = ccall(
            (:GetProcessTimes, "kernel32"), stdcall, Int32,
            (Ptr{Cvoid}, Ref{WindowsFileTime}, Ref{WindowsFileTime},
             Ref{WindowsFileTime}, Ref{WindowsFileTime}),
            handle, creation, exit_time, kernel, user,
        )
        ok != 0 || error("GetProcessTimes failed")
        ticks(value) = (UInt64(value[].high) << 32) | UInt64(value[].low)
        return (ticks(kernel) + ticks(user)) * 1.0e-7
    elseif Sys.islinux()
        # Linux CLOCK_PROCESS_CPUTIME_ID measures user + system CPU for this
        # Julia process and is unaffected by wall-clock or scheduler delays.
        clock = Ref{LinuxTimespec}()
        ok = ccall(
            :clock_gettime, Cint, (Cint, Ref{LinuxTimespec}), 2, clock,
        )
        ok == 0 || error("clock_gettime(CLOCK_PROCESS_CPUTIME_ID) failed")
        return Float64(clock[].seconds) + 1.0e-9 * clock[].nanoseconds
    end
    return NaN
end

function run_arguments(args)
    outdir = joinpath(@__DIR__, "results", "exact_l_n9_compact_rbm_ec")
    known_energies = nothing
    solve_mode = :serial
    requested_max_concurrent_solves = nothing
    for argument in args
        if startswith(argument, "--outdir=")
            outdir = split(argument, '='; limit=2)[2]
        elseif startswith(argument, "--known-energies=")
            values = split(split(argument, '='; limit=2)[2], ',')
            known_energies = parse.(Float64, values)
            length(known_energies) == N_STATES ||
                error("--known-energies requires four comma-separated values")
        elseif startswith(argument, "--solve-mode=")
            value = split(argument, '='; limit=2)[2]
            value in ("serial", "threads") ||
                error("--solve-mode must be serial or threads")
            solve_mode = Symbol(value)
        elseif startswith(argument, "--max-concurrent-solves=")
            value = split(argument, '='; limit=2)[2]
            requested_max_concurrent_solves = parse(Int, value)
        else
            error(
                "accepted arguments are --outdir=PATH, " *
                "--known-energies=E1,E2,E3,E4, and " *
                "--solve-mode=serial|threads, and " *
                "--max-concurrent-solves=INTEGER",
            )
        end
    end
    solve_mode == :threads && Threads.nthreads() < 2 && error(
        "--solve-mode=threads requires at least two Julia threads",
    )
    max_concurrent_solves = if solve_mode == :serial
        requested_max_concurrent_solves in (nothing, 1) || error(
            "serial mode requires --max-concurrent-solves=1",
        )
        1
    else
        requested_max_concurrent_solves === nothing ?
            min(length(SNAPSHOT_COUPLINGS) + 1, Threads.nthreads()) :
            requested_max_concurrent_solves
    end
    1 <= max_concurrent_solves <= min(
        length(SNAPSHOT_COUPLINGS) + 1, Threads.nthreads(),
    ) || error(
        "--max-concurrent-solves must lie between 1 and " *
        "min(5, Threads.nthreads())",
    )
    return (
        outdir=abspath(outdir), known_energies=known_energies,
        solve_mode=solve_mode,
        max_concurrent_solves=max_concurrent_solves,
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

function solve_adaptive(backend, coupling; nstates=N_STATES, force_120=false)
    started = time_ns()
    if force_120
        result = solve_lowest(backend, coupling, nstates; krylov_dim=120)
        return (
            result=result, initial_80_seconds=0.0,
            initial_80_worst_residual=NaN, used_krylov=120, fallback=false,
            total_seconds=(time_ns() - started) / 1e9,
        )
    end
    initial = solve_lowest(backend, coupling, nstates; krylov_dim=80)
    initial_worst = maximum(initial.residual_normalized)
    if initial_worst <= RESIDUAL_TOL
        return (
            result=initial, initial_80_seconds=initial.seconds,
            initial_80_worst_residual=initial_worst, used_krylov=80,
            fallback=false, total_seconds=(time_ns() - started) / 1e9,
        )
    end
    result = solve_lowest(backend, coupling, nstates; krylov_dim=120)
    return (
        result=result, initial_80_seconds=initial.seconds,
        initial_80_worst_residual=initial_worst, used_krylov=120,
        fallback=true, total_seconds=(time_ns() - started) / 1e9,
    )
end

function solve_job_adaptive(backend, job)
    start_thread = Threads.threadid()
    attempt = solve_adaptive(
        backend, job.coupling; nstates=job.nstates,
    )
    finish_thread = Threads.threadid()
    return merge(attempt, (
        job_index=job.job_index, kind=job.kind,
        coupling=job.coupling, nstates=job.nstates,
        start_thread=start_thread, finish_thread=finish_thread,
    ))
end

"""
Solve the four snapshots and independent five-state query as one fixed batch.

Only this job layer is concurrent.  Each Lanczos solve and each BlockLazy
matrix-vector action remains internally serial; all solve outputs are local to
their task and fetched in the deterministic input order.
"""
function solve_exact_batch(
    backend, solve_mode::Symbol;
    max_concurrent_solves::Int=(
        solve_mode == :threads ?
        min(length(SNAPSHOT_COUPLINGS) + 1, Threads.nthreads()) : 1
    ),
)
    jobs = vcat(
        [(
            job_index=index, kind="snapshot", coupling=Float64(coupling),
            nstates=N_STATES,
        ) for (index, coupling) in enumerate(SNAPSHOT_COUPLINGS)],
        [(
            job_index=length(SNAPSHOT_COUPLINGS) + 1, kind="query",
            coupling=Float64(QUERY_COUPLING), nstates=QUERY_EXACT_STATES,
        )],
    )
    phase_started = time_ns()
    phase_cpu_started = process_cpu_seconds()
    1 <= max_concurrent_solves <= length(jobs) || error(
        "invalid exact-solve concurrency $max_concurrent_solves",
    )
    attempts = if solve_mode == :threads
        max_concurrent_solves <= Threads.nthreads() || error(
            "exact-solve concurrency exceeds available Julia threads",
        )
        # Execute deterministic waves instead of launching every eigensolve at
        # once.  Lanczos/BlockLazy allocate sizable transient workspaces, so
        # this cap trades a small amount of wall time for a predictable RSS
        # ceiling.  Results are fetched into their original fixed-grid order.
        ordered = Vector{Any}(undef, length(jobs))
        for first_index in 1:max_concurrent_solves:length(jobs)
            last_index = min(
                first_index + max_concurrent_solves - 1, length(jobs),
            )
            tasks = map(jobs[first_index:last_index]) do job
                Threads.@spawn solve_job_adaptive(backend, job)
            end
            for (offset, task) in enumerate(tasks)
                ordered[first_index + offset - 1] = fetch(task)
            end
            # Finished Krylov bases are no longer live after each solve.  A
            # bounded collection between waves prevents dead workspaces from
            # overlapping the next wave on memory-constrained nodes.
            last_index < length(jobs) && GC.gc(false)
        end
        ordered
    elseif solve_mode == :serial
        max_concurrent_solves == 1 || error(
            "serial solve mode requires concurrency one",
        )
        solve_job_adaptive.(Ref(backend), jobs)
    else
        error("unknown solve mode $solve_mode")
    end
    phase_seconds = (time_ns() - phase_started) / 1e9
    phase_cpu_seconds = process_cpu_seconds() - phase_cpu_started
    all(attempt.job_index == index for (index, attempt) in enumerate(attempts)) ||
        error("exact solve batch returned out of deterministic order")
    sum_solve_seconds = sum(attempt.total_seconds for attempt in attempts)
    return (
        snapshot_attempts=attempts[1:length(SNAPSHOT_COUPLINGS)],
        query_attempt=attempts[end], attempts=attempts,
        mode=solve_mode, phase_seconds=phase_seconds,
        phase_cpu_seconds=phase_cpu_seconds,
        phase_cpu_to_wall_ratio=
            phase_cpu_seconds / max(phase_seconds, eps(Float64)),
        sum_solve_seconds=sum_solve_seconds,
        sum_solve_to_phase_wall_ratio=
            sum_solve_seconds / max(phase_seconds, eps(Float64)),
        max_concurrent_solves=max_concurrent_solves,
        solve_wave_count=cld(length(jobs), max_concurrent_solves),
        gc_between_waves=(
            solve_mode == :threads && max_concurrent_solves < length(jobs)
        ),
        start_thread_ids=[attempt.start_thread for attempt in attempts],
        finish_thread_ids=[attempt.finish_thread for attempt in attempts],
        unique_start_thread_count=length(unique([
            attempt.start_thread for attempt in attempts
        ])),
    )
end

function train_adaptive_models(backend, attempts)
    started = time_ns()
    Qec = zeros(Float64, backend.dimension, 0)
    Qground = zeros(Float64, backend.dimension, 0)
    snapshots = NamedTuple[]
    length(attempts) == length(SNAPSHOT_COUPLINGS) ||
        error("snapshot attempt count does not match the fixed grid")
    for (grid_index, coupling) in enumerate(SNAPSHOT_COUPLINGS)
        attempt = attempts[grid_index]
        attempt.kind == "snapshot" && attempt.coupling == coupling ||
            error("snapshot attempts are not in fixed grid order")
        exact = attempt.result
        Qec, accepted, innovations = append_orthonormal_block(
            Qec, exact.states; drop_tol=1.0e-10,
        )
        Qground, ground_accepted, ground_innovations = append_orthonormal_block(
            Qground, exact.states[:, 1:1]; drop_tol=1.0e-10,
        )
        for index in 1:N_STATES
            push!(snapshots, (
                coupling=Float64(coupling), state_index=index,
                energy=exact.energies[index],
                exact_residual=exact.residual_normalized[index],
                accepted=accepted[index], innovation=innovations[index],
                used_krylov=attempt.used_krylov, fallback=attempt.fallback,
                initial_80_worst_residual=attempt.initial_80_worst_residual,
                solve_seconds=attempt.total_seconds,
                solve_start_thread=attempt.start_thread,
                solve_finish_thread=attempt.finish_thread,
                ground_accepted=index == 1 ? ground_accepted[1] : false,
                ground_innovation=index == 1 ? ground_innovations[1] : NaN,
            ))
        end
    end
    ec_projection_started = time_ns()
    ec_model = build_reduced_model(
        states -> apply_hden(backend, states),
        states -> apply_hpair(backend, states), Qec,
    )
    ec_projection_seconds = (time_ns() - ec_projection_started) / 1e9
    ground_projection_started = time_ns()
    ground_model = build_reduced_model(
        states -> apply_hden(backend, states),
        states -> apply_hpair(backend, states), Qground,
    )
    ground_projection_seconds = (time_ns() - ground_projection_started) / 1e9
    return (
        ec_model=ec_model, ground_model=ground_model,
        snapshots=snapshots, attempts=attempts,
        ec_orthogonality=orthogonality_diagnostics(Qec),
        ground_orthogonality=orthogonality_diagnostics(Qground),
        ec_projection_seconds=ec_projection_seconds,
        ground_projection_seconds=ground_projection_seconds,
        seconds=(time_ns() - started) / 1e9,
    )
end

function main(args=ARGS)
    config = run_arguments(args)
    outdir = config.outdir
    BLAS.set_num_threads(1)
    mkpath(outdir)

    workload_started = time_ns()
    cpu_at_workload_start = process_cpu_seconds()
    rss_at_start = Int(Sys.maxrss())
    backend = nothing
    build_seconds = @elapsed backend =
        FourTowerCompactRBMAdapter.build_four_tower_compact_backend(N)
    rss_after_build = Int(Sys.maxrss())
    native_summary_bytes = Base.summarysize(backend.native)

    probe = [sin(0.137 * i) + cos(0.071 * i * i) for i in 1:backend.dimension]
    probe ./= norm(probe)
    cd8 = FourTowerCompactRBMAdapter.FourTowerCD8
    native_full_tuned = cd8.FourTowerDQCP.BlockLazyOperator(
        backend.native.sector, :H,
    )
    native_tuned = cd8.CompactOperator(
        native_full_tuned, backend.native.isometry,
    )
    action_started = time_ns()
    affine_probe = apply_affine(backend, QUERY_COUPLING, probe)
    native_probe = native_tuned * probe
    action_seconds = (time_ns() - action_started) / 1e9
    action_error = norm(affine_probe - native_probe) / max(norm(native_probe), 1.0)

    # Measure one warmed affine matvec after compilation.  This is diagnostic
    # telemetry for allocation work; Sys.maxrss remains the cross-process peak
    # receipt used by the scaling campaign.
    allocation_operator = affine_operator(backend, QUERY_COUPLING)
    allocation_destination = similar(probe)
    mul!(allocation_destination, allocation_operator, probe)
    GC.gc()
    matvec_measurement = @timed mul!(
        allocation_destination, allocation_operator, probe,
    )
    matvec_action_error = norm(
        allocation_destination - native_probe,
    ) / max(norm(native_probe), 1.0)

    solve_batch = solve_exact_batch(
        backend, config.solve_mode;
        max_concurrent_solves=config.max_concurrent_solves,
    )
    rss_after_exact_solves = Int(Sys.maxrss())
    training = train_adaptive_models(backend, solve_batch.snapshot_attempts)
    rss_after_training = Int(Sys.maxrss())
    model_summary_bytes = Base.summarysize((
        training.ground_model, training.ec_model,
    ))
    snapshot_eigensolve_seconds = sum(
        attempt.total_seconds for attempt in training.attempts
    )

    query_attempt = solve_batch.query_attempt
    exact = query_attempt.result
    approximate = ritz(training.ec_model, QUERY_COUPLING, N_STATES)
    direct_absolute, direct_normalized = direct_residuals(
        states -> apply_affine(backend, QUERY_COUPLING, states),
        approximate.energies, approximate.states,
    )
    certificate_discrepancy = maximum(abs.(
        approximate.residual_normalized - direct_normalized
    ))
    energy_errors = abs.(approximate.energies - exact.energies[1:N_STATES])
    known_energy_error = config.known_energies === nothing ? NaN :
        maximum(abs.(exact.energies[1:N_STATES] - config.known_energies))
    ritz_margins = approximate.energies - exact.energies[1:N_STATES]
    full_fidelity, full_singular_values = principal_subspace_fidelity(
        exact.states[:, 1:N_STATES], approximate.states,
    )
    pair_fidelity, pair_singular_values = principal_subspace_fidelity(
        exact.states[:, 3:4], approximate.states[:, 3:4],
    )
    nondegenerate_state_fidelities = [
        abs2(dot(exact.states[:, index], approximate.states[:, index]))
        for index in 1:2
    ]
    approximate_orthogonality = opnorm(
        approximate.states' * approximate.states - I, Inf,
    )
    ground = ritz(training.ground_model, QUERY_COUPLING, 1)
    _, ground_direct_normalized = direct_residuals(
        states -> apply_affine(backend, QUERY_COUPLING, states),
        ground.energies, ground.states,
    )
    ground_energy_error = abs(ground.energies[1] - exact.energies[1])
    ground_state_fidelity = abs2(dot(exact.states[:, 1], ground.states[:, 1]))
    ground_orthogonality = opnorm(ground.states' * ground.states - I, Inf)
    ground_certificate_discrepancy = abs(
        ground.residual_normalized[1] - ground_direct_normalized[1]
    )
    ec_online = online_timing(7) do
        sum(ritz(training.ec_model, QUERY_COUPLING, N_STATES).energies)
    end
    ground_online = online_timing(7) do
        ritz(training.ground_model, QUERY_COUPLING, 1).energies[1]
    end
    rss_final = Int(Sys.maxrss())
    workload_seconds = (time_ns() - workload_started) / 1e9
    script_seconds = (time_ns() - SCRIPT_STARTED_NS) / 1e9
    process_cpu_final = process_cpu_seconds()
    workload_cpu_seconds = process_cpu_final - cpu_at_workload_start

    worst_snapshot_residual = maximum(row.exact_residual for row in training.snapshots)
    worst_exact_residual = maximum(exact.residual_normalized)
    worst_ec_residual = maximum(direct_normalized)
    exact_pair_splitting = abs(exact.energies[4] - exact.energies[3])
    ec_pair_splitting = abs(approximate.energies[4] - approximate.energies[3])
    target_boundary_gap = exact.energies[5] - exact.energies[4]
    serial_training_work_seconds = snapshot_eigensolve_seconds + training.seconds
    online_speedup = query_attempt.total_seconds / ec_online.median
    first_query_ratio_excluding_setup = query_attempt.total_seconds /
        (serial_training_work_seconds + ec_online.median)
    first_query_ratio_including_setup = (build_seconds + query_attempt.total_seconds) /
        (build_seconds + serial_training_work_seconds + ec_online.median)
    break_even_queries = ceil(Int, serial_training_work_seconds /
        max(query_attempt.total_seconds - ec_online.median, eps(Float64)))
    finite = all(isfinite, [
        action_error, worst_snapshot_residual,
        worst_exact_residual, worst_ec_residual, certificate_discrepancy,
        full_fidelity, pair_fidelity, approximate_orthogonality,
        ground_direct_normalized[1], ground_energy_error,
        ground_state_fidelity, ground_orthogonality,
        ground_certificate_discrepancy,
        process_cpu_final, workload_cpu_seconds,
    ]) && (config.known_energies === nothing || isfinite(known_energy_error)) &&
        all(isfinite, exact.states) && all(isfinite, approximate.states)

    gates = [
        "finite" => finite,
        "physical_identity" => backend.dimension == EXPECTED_DIMENSION,
        "block_lazy_affine_action" => action_error <= ACTION_TOL,
        "warmed_affine_matvec_action" =>
            matvec_action_error <= ACTION_TOL,
        "independent_known_spectrum_provided" =>
            config.known_energies !== nothing,
        "known_tuned_four_state_spectrum" =>
            config.known_energies !== nothing && known_energy_error <= 1.0e-9,
        "snapshot_exact_residual" => worst_snapshot_residual <= RESIDUAL_TOL,
        "query_exact_residual" => worst_exact_residual <= RESIDUAL_TOL,
        "query_target_boundary_gap" => target_boundary_gap > BOUNDARY_GAP_TOL,
        "query_ec_direct_residual" => worst_ec_residual <= RESIDUAL_TOL,
        "query_ground_rbm_direct_residual" =>
            ground_direct_normalized[1] <= RESIDUAL_TOL,
        "query_energy" => maximum(energy_errors) <= ENERGY_TOL,
        "query_ground_rbm_energy" => ground_energy_error <= ENERGY_TOL,
        "ritz_upper_bound" => minimum(ritz_margins) >= -RITZ_LOWER_TOL,
        "ground_rbm_ritz_upper_bound" =>
            ground.energies[1] - exact.energies[1] >= -RITZ_LOWER_TOL,
        "basis_orthogonality_condition" =>
            training.ec_orthogonality.error_inf <= ORTHOGONALITY_TOL &&
            training.ec_orthogonality.condition <= 1.0 + ORTHOGONALITY_TOL &&
            training.ground_orthogonality.error_inf <= ORTHOGONALITY_TOL &&
            training.ground_orthogonality.condition <= 1.0 + ORTHOGONALITY_TOL,
        "query_orthogonality" => max(
            exact.orthogonality_error, approximate_orthogonality,
            ground_orthogonality,
        ) <= ORTHOGONALITY_TOL,
        "four_state_subspace" => full_fidelity >= 1.0 - FIDELITY_TOL,
        "upper_pair_subspace" => pair_fidelity >= 1.0 - FIDELITY_TOL,
        "nondegenerate_states" =>
            minimum(nondegenerate_state_fidelities) >= 1.0 - FIDELITY_TOL,
        "ground_rbm_state" => ground_state_fidelity >= 1.0 - FIDELITY_TOL,
        "residual_certificate" => certificate_discrepancy <= CERTIFICATE_TOL,
        "ground_rbm_residual_certificate" =>
            ground_certificate_discrepancy <= CERTIFICATE_TOL,
    ]
    physics_pass = all(last, gates)

    summary_path = joinpath(outdir, "summary.toml")
    open(summary_path, "w") do io
        write_section(io, "identity", [
            "schema_version" => "exact-l-n9-compact-rbm-ec-v6",
            "N" => N,
            "particle_number" => NE,
            "two_L" => 0,
            "q1" => 0,
            "q2" => 0,
            "basis_dimension" => backend.dimension,
            "backend" => backend.label,
            "discrete_sector" => "C+ W+++",
            "scope" =>
                "lowest four compact-sector targets with an independently converged fifth-state boundary",
        ])
        write_section(io, "grid", [
            "snapshot_couplings" => SNAPSHOT_COUPLINGS,
            "query_couplings" => [QUERY_COUPLING],
            "states" => N_STATES,
            "query_exact_states" => QUERY_EXACT_STATES,
            "initial_krylov_dimension" => 80,
            "fallback_krylov_dimension" => 120,
        ])
        write_section(io, "resources", [
            "julia_version" => string(VERSION),
            "julia_threads" => Threads.nthreads(),
            "blas_threads" => BLAS.get_num_threads(),
            "logical_cpu_threads" => Sys.CPU_THREADS,
            "wall_thread_core_hours_upper_bound" =>
                script_seconds * Threads.nthreads() / 3600,
            "process_cpu_seconds_from_process_start" => process_cpu_final,
            "workload_process_cpu_seconds" => workload_cpu_seconds,
            "process_cpu_core_hours" => process_cpu_final / 3600,
            "process_cpu_to_runner_wall_ratio" => process_cpu_final / script_seconds,
            "core_hour_note" =>
                "OS process CPU is measured; allocated-thread wall product is retained separately and neither is a linear-scaling estimate",
        ])
        write_section(io, "solve_parallelism", [
            "mode" => String(solve_batch.mode),
            "available_julia_threads" => Threads.nthreads(),
            "blas_threads" => BLAS.get_num_threads(),
            "snapshot_task_count" => length(SNAPSHOT_COUPLINGS),
            "independent_query_task_count" => 1,
            "solve_task_count" => length(solve_batch.attempts),
            "configured_max_concurrent_tasks" => (
                solve_batch.max_concurrent_solves
            ),
            "solve_wave_count" => solve_batch.solve_wave_count,
            "gc_between_waves" => solve_batch.gc_between_waves,
            "unique_start_thread_count" => solve_batch.unique_start_thread_count,
            "start_thread_ids" => solve_batch.start_thread_ids,
            "finish_thread_ids" => solve_batch.finish_thread_ids,
            "inner_block_lazy_threading" => false,
            "deterministic_fetch_order" =>
                "four snapshots in configured coupling order, then independent query",
        ])
        write_section(io, "known_reference", [
            "source" => REFERENCE_SOURCE,
            "source_sha256" => REFERENCE_SOURCE_SHA256,
            "status" => REFERENCE_STATUS,
            "status_sha256" => REFERENCE_STATUS_SHA256,
            "generation_command" => REFERENCE_COMMAND,
            "krylov_dimension" => 120,
            "energies" => (
                config.known_energies === nothing ? Float64[] :
                config.known_energies
            ),
        ])
        write_section(io, "timing_seconds", [
            "backend_build_wall" => build_seconds,
            "two_probe_affine_check_wall" => action_seconds,
            "exact_solve_concurrent_phase_wall" => solve_batch.phase_seconds,
            "exact_solve_phase_process_cpu" => solve_batch.phase_cpu_seconds,
            "exact_solve_phase_cpu_to_wall_ratio" =>
                solve_batch.phase_cpu_to_wall_ratio,
            "exact_solve_attempts_wall_sum" => solve_batch.sum_solve_seconds,
            "exact_solve_sum_to_phase_wall_ratio" =>
                solve_batch.sum_solve_to_phase_wall_ratio,
            "snapshot_eigensolve_attempts_wall_sum" => snapshot_eigensolve_seconds,
            "model_construction_wall_excluding_exact_solves" => training.seconds,
            "ec_projection_and_basis_wall" => training.ec_projection_seconds,
            "ground_rbm_projection_and_basis_wall" =>
                training.ground_projection_seconds,
            "query_exact_eigensolve_wall" => query_attempt.total_seconds,
            "ec_online_warm_excluded_min" => ec_online.minimum,
            "ec_online_warm_excluded_median" => ec_online.median,
            "ec_online_warm_excluded_max" => ec_online.maximum,
            "ec_online_samples" => ec_online.samples,
            "ground_rbm_online_warm_excluded_min" => ground_online.minimum,
            "ground_rbm_online_warm_excluded_median" => ground_online.median,
            "ground_rbm_online_warm_excluded_max" => ground_online.maximum,
            "ground_rbm_online_samples" => ground_online.samples,
            "total_workload_wall" => workload_seconds,
            "total_runner_wall_from_script_entry" => script_seconds,
        ])
        write_section(io, "memory_bytes", [
            "peak_rss_at_start" => rss_at_start,
            "peak_rss_after_build" => rss_after_build,
            "peak_rss_after_exact_solves" => rss_after_exact_solves,
            "peak_rss_after_training" => rss_after_training,
            "peak_rss_final" => rss_final,
            "peak_rss_increment_from_start" => max(rss_final - rss_at_start, 0),
            "backend_native_summarysize" => native_summary_bytes,
            "reduced_model_summarysize" => model_summary_bytes,
            "warmed_affine_matvec_allocated_bytes" =>
                matvec_measurement.bytes,
            "warmed_affine_matvec_wall_seconds" => matvec_measurement.time,
            "warmed_affine_matvec_gc_seconds" => matvec_measurement.gctime,
        ])
        write_section(io, "diagnostics", Any[
            "affine_action_relative_error" => action_error,
            "warmed_affine_matvec_action_relative_error" =>
                matvec_action_error,
            "known_tuned_max_energy_error" => known_energy_error,
            "known_tuned_energies" => (
                config.known_energies === nothing ? Float64[] :
                config.known_energies
            ),
            "worst_snapshot_normalized_residual" => worst_snapshot_residual,
            "query_exact_worst_normalized_residual" => worst_exact_residual,
            "query_ec_worst_direct_normalized_residual" => worst_ec_residual,
            "query_max_energy_absolute_error" => maximum(energy_errors),
            "minimum_ritz_margin" => minimum(ritz_margins),
            "four_state_subspace_fidelity" => full_fidelity,
            "upper_pair_subspace_fidelity" => pair_fidelity,
            "minimum_nondegenerate_state_fidelity" =>
                minimum(nondegenerate_state_fidelities),
            "four_state_principal_singular_values" => full_singular_values,
            "pair_principal_singular_values" => pair_singular_values,
            "exact_pair_splitting" => exact_pair_splitting,
            "ec_pair_splitting" => ec_pair_splitting,
            "query_fifth_energy" => exact.energies[5],
            "query_target_boundary_gap" => target_boundary_gap,
            "ec_basis_rank" => size(training.ec_model.Q, 2),
            "ec_basis_orthogonality_inf" =>
                training.ec_orthogonality.error_inf,
            "ec_basis_condition" => training.ec_orthogonality.condition,
            "ground_rbm_rank" => size(training.ground_model.Q, 2),
            "ground_rbm_basis_orthogonality_inf" =>
                training.ground_orthogonality.error_inf,
            "ground_rbm_basis_condition" =>
                training.ground_orthogonality.condition,
            "query_exact_orthogonality_inf" => exact.orthogonality_error,
            "query_ec_orthogonality_inf" => approximate_orthogonality,
            "residual_certificate_discrepancy" => certificate_discrepancy,
            "query_solver_iterations" => exact.iterations,
        ])
        write_section(io, "ground_rbm", [
            "rank" => size(training.ground_model.Q, 2),
            "query_energy" => ground.energies[1],
            "query_energy_absolute_error" => ground_energy_error,
            "query_direct_normalized_residual" => ground_direct_normalized[1],
            "query_certificate_normalized_residual" =>
                ground.residual_normalized[1],
            "query_state_fidelity" => ground_state_fidelity,
            "query_ritz_margin" => ground.energies[1] - exact.energies[1],
            "query_orthogonality_inf" => ground_orthogonality,
            "certificate_discrepancy" => ground_certificate_discrepancy,
            "online_median_seconds" => ground_online.median,
        ])
        write_section(io, "multistate_ec", [
            "rank" => size(training.ec_model.Q, 2),
            "states" => N_STATES,
            "query_worst_direct_normalized_residual" => worst_ec_residual,
            "query_max_energy_absolute_error" => maximum(energy_errors),
            "full_subspace_fidelity" => full_fidelity,
            "upper_pair_subspace_fidelity" => pair_fidelity,
            "online_median_seconds" => ec_online.median,
        ])
        write_section(io, "performance", [
            "online_only_speedup_vs_one_exact_query" => online_speedup,
            "ground_rbm_online_median_seconds" => ground_online.median,
            "multistate_ec_online_median_seconds" => ec_online.median,
            "first_query_ratio_excluding_shared_setup" =>
                first_query_ratio_excluding_setup,
            "first_query_ratio_including_shared_setup" =>
                first_query_ratio_including_setup,
            "break_even_query_count_derived" => break_even_queries,
            "interpretation" =>
                "native thread counts; exact solve phase uses explicitly bounded outer concurrency, online ratio is after training, and no linear cross-core scaling is inferred",
        ])
        write_section(io, "thresholds", [
            "action_relative" => ACTION_TOL,
            "known_energy_absolute" => 1.0e-9,
            "energy_absolute" => ENERGY_TOL,
            "normalized_residual" => RESIDUAL_TOL,
            "orthogonality_inf" => ORTHOGONALITY_TOL,
            "fidelity_loss" => FIDELITY_TOL,
            "target_boundary_gap" => BOUNDARY_GAP_TOL,
            "ritz_lower_slack" => RITZ_LOWER_TOL,
            "certificate_discrepancy" => CERTIFICATE_TOL,
        ])
        write_section(io, "artifact_schema", [
            "summary_toml" =>
                "identity, fixed grid, resources, solve parallelism, timing, memory, diagnostics, performance, thresholds, and gates",
            "snapshots_csv" =>
                "per-state endpoint spectrum, residual, rank decision, adaptive Krylov choice, task thread ids, and wall time",
            "query_csv" =>
                "five-state exact boundary check plus four-target EC energies, residuals, nondegenerate overlaps, and task thread ids",
            "ground_query_csv" =>
                "single-state RBM energy, residual, fidelity, Ritz, and online regression",
        ])
        write_section(io, "gates", vcat(gates, ["physics_pass" => physics_pass]))
    end

    open(joinpath(outdir, "snapshots.csv"), "w") do io
        println(io, "coupling,state_index,energy,normalized_residual,ec_accepted,ec_innovation,ground_rbm_accepted,ground_rbm_innovation_or_nan,used_krylov,fallback_from_80,initial_80_worst_residual,total_eigensolve_wall_seconds,solve_start_thread,solve_finish_thread")
        for row in training.snapshots
            println(io, join((
                row.coupling, row.state_index, row.energy, row.exact_residual,
                row.accepted, row.innovation, row.ground_accepted,
                row.ground_innovation, row.used_krylov, row.fallback,
                row.initial_80_worst_residual, row.solve_seconds,
                row.solve_start_thread, row.solve_finish_thread,
            ), ','))
        end
    end
    open(joinpath(outdir, "ground_query.csv"), "w") do io
        println(io, "coupling,exact_energy,rbm_energy,energy_absolute_error,rbm_certificate_normalized_residual,rbm_direct_normalized_residual,state_fidelity,ritz_margin,orthogonality_inf,online_median_seconds")
        println(io, join((
            QUERY_COUPLING, exact.energies[1], ground.energies[1],
            ground_energy_error, ground.residual_normalized[1],
            ground_direct_normalized[1], ground_state_fidelity,
            ground.energies[1] - exact.energies[1], ground_orthogonality,
            ground_online.median,
        ), ','))
    end
    open(joinpath(outdir, "query.csv"), "w") do io
        println(io, "coupling,state_index,exact_energy,ec_energy_or_nan,known_energy_or_nan,energy_absolute_error_or_nan,exact_normalized_residual,ec_certificate_normalized_residual_or_nan,ec_direct_normalized_residual_or_nan,nondegenerate_state_fidelity_or_nan,exact_solve_wall_seconds,solver_iterations,solve_start_thread,solve_finish_thread")
        for index in 1:QUERY_EXACT_STATES
            state_fidelity = index <= 2 ? nondegenerate_state_fidelities[index] : NaN
            known_energy = config.known_energies === nothing || index > N_STATES ? NaN :
                config.known_energies[index]
            ec_energy = index <= N_STATES ? approximate.energies[index] : NaN
            energy_error = index <= N_STATES ? energy_errors[index] : NaN
            ec_certificate = index <= N_STATES ?
                approximate.residual_normalized[index] : NaN
            ec_direct = index <= N_STATES ? direct_normalized[index] : NaN
            println(io, join((
                QUERY_COUPLING, index, exact.energies[index],
                ec_energy, known_energy,
                energy_error, exact.residual_normalized[index],
                ec_certificate, ec_direct,
                state_fidelity, query_attempt.total_seconds, exact.iterations,
                query_attempt.start_thread, query_attempt.finish_thread,
            ), ','))
        end
    end

    certification = physics_pass ? "CERTIFIED_FOUR_STATE" : "NOT_CERTIFIED"
    println("N=9 BlockLazy exact-L EC: $certification")
    println("dimension=$(backend.dimension) ground_rank=$(size(training.ground_model.Q, 2)) ec_rank=$(size(training.ec_model.Q, 2))")
    println("ground_energy_error=$ground_energy_error ground_residual=$(ground_direct_normalized[1]) ground_fidelity=$ground_state_fidelity")
    println("max_energy_error=$(maximum(energy_errors)) worst_ec_residual=$worst_ec_residual")
    println("pair_fidelity=$pair_fidelity action_error=$action_error")
    println("target_boundary_gap=$target_boundary_gap")
    println("solve_mode=$(solve_batch.mode) solve_phase_wall=$(solve_batch.phase_seconds) solve_wall_sum=$(solve_batch.sum_solve_seconds) solve_cpu_wall_ratio=$(solve_batch.phase_cpu_to_wall_ratio)")
    println("online_speedup=$online_speedup break_even_queries=$break_even_queries")
    println("runner_wall_seconds=$script_seconds peak_rss_bytes=$rss_final")
    println("artifact=$summary_path")
    physics_pass || error("N=9 four-state exact-L EC gates failed")
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main()
end
