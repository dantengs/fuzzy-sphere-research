#!/usr/bin/env julia

using LinearAlgebra
using Test

include(joinpath(@__DIR__, "exact_l_n9_minimal_ec.jl"))

BLAS.set_num_threads(1)

@testset "exact-L outer solve threading" begin
    @test Threads.nthreads() >= 2
    @test BLAS.get_num_threads() == 1
    @test run_arguments(["--solve-mode=serial"]).solve_mode == :serial
    @test run_arguments(["--solve-mode=threads"]).solve_mode == :threads
    @test run_arguments([
        "--solve-mode=threads", "--max-concurrent-solves=2",
    ]).max_concurrent_solves == 2
    @test_throws ErrorException run_arguments([
        "--solve-mode=serial", "--max-concurrent-solves=2",
    ])

    dense_backend = FourTowerRBMAdapter.build_four_tower_backend(6)
    backend = FourTowerRBMAdapter.build_lazy_backend(
        6, dense_backend.dimension,
        (y, x) -> mul!(y, dense_backend.dense_hden, x),
        (y, x) -> mul!(y, dense_backend.dense_hpair, x);
        label="N6-matrix-free-Lanczos-thread-test",
        native=dense_backend,
    )
    # Compile the shared matrix-free/Lanczos path before either measured batch;
    # the regression is an equivalence check, not a cold-start speedup claim.
    solve_adaptive(backend, QUERY_COUPLING; nstates=QUERY_EXACT_STATES)
    serial = solve_exact_batch(backend, :serial)
    threaded = solve_exact_batch(
        backend, :threads; max_concurrent_solves=2,
    )

    @test length(serial.attempts) == 5
    @test length(threaded.attempts) == 5
    @test [attempt.job_index for attempt in threaded.attempts] == collect(1:5)
    @test [attempt.kind for attempt in threaded.attempts] ==
        ["snapshot", "snapshot", "snapshot", "snapshot", "query"]
    @test [attempt.coupling for attempt in threaded.attempts] ==
        vcat(SNAPSHOT_COUPLINGS, QUERY_COUPLING)
    @test serial.unique_start_thread_count == 1
    @test threaded.unique_start_thread_count >= 2
    @test threaded.max_concurrent_solves == 2
    @test threaded.solve_wave_count == 3
    @test threaded.gc_between_waves
    @test isfinite(threaded.phase_cpu_to_wall_ratio)
    @test threaded.phase_cpu_to_wall_ratio > 0.0
    @test threaded.sum_solve_seconds > 0.0
    @test threaded.phase_seconds > 0.0

    for index in eachindex(serial.attempts)
        serial_result = serial.attempts[index].result
        threaded_result = threaded.attempts[index].result
        @test maximum(abs.(
            serial_result.energies - threaded_result.energies
        )) <= 1.0e-12
        @test maximum(threaded_result.residual_normalized) <= RESIDUAL_TOL
        fidelity, _ = principal_subspace_fidelity(
            serial_result.states, threaded_result.states,
        )
        @test fidelity >= 1.0 - 1.0e-12
    end

    serial_training = train_adaptive_models(
        backend, serial.snapshot_attempts,
    )
    threaded_training = train_adaptive_models(
        backend, threaded.snapshot_attempts,
    )
    serial_ritz = ritz(serial_training.ec_model, QUERY_COUPLING, N_STATES)
    threaded_ritz = ritz(threaded_training.ec_model, QUERY_COUPLING, N_STATES)
    @test maximum(abs.(serial_ritz.energies - threaded_ritz.energies)) <= 1.0e-11
    model_fidelity, _ = principal_subspace_fidelity(
        serial_ritz.states, threaded_ritz.states,
    )
    @test model_fidelity >= 1.0 - 1.0e-11
    @test size(threaded_training.ground_model.Q, 2) ==
        size(serial_training.ground_model.Q, 2)
    @test size(threaded_training.ec_model.Q, 2) ==
        size(serial_training.ec_model.Q, 2)

    maximum_exact_energy_difference = maximum(
        maximum(abs.(serial.attempts[index].result.energies .-
                     threaded.attempts[index].result.energies))
        for index in eachindex(serial.attempts)
    )
    maximum_threaded_residual = maximum(
        maximum(attempt.result.residual_normalized)
        for attempt in threaded.attempts
    )
    minimum_exact_subspace_fidelity = minimum(
        first(principal_subspace_fidelity(
            serial.attempts[index].result.states,
            threaded.attempts[index].result.states,
        )) for index in eachindex(serial.attempts)
    )
    println(
        "N6_OUTER_THREAD_EQUIVALENCE ",
        "max_energy_difference=$maximum_exact_energy_difference ",
        "max_threaded_residual=$maximum_threaded_residual ",
        "min_subspace_fidelity=$minimum_exact_subspace_fidelity ",
        "serial_phase_wall=$(serial.phase_seconds) ",
        "threaded_phase_wall=$(threaded.phase_seconds) ",
        "threaded_solve_wall_sum=$(threaded.sum_solve_seconds) ",
        "threaded_cpu_wall_ratio=$(threaded.phase_cpu_to_wall_ratio) ",
        "thread_ids=$(threaded.start_thread_ids)",
    )
end
