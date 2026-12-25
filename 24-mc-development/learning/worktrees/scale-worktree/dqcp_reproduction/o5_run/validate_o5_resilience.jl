#!/usr/bin/env julia

# Fast integration tests for the recoverable and sectorized O(5) ED paths.
# These deliberately use N_orb=4 (and one N_orb=4 -> 6 seed projection) so
# that they exercise the real FuzzifiED basis/ARPACK code without becoming a
# production calculation.

using Test
using LinearAlgebra
using Serialization
using SHA
using Printf

# FuzzifiED 1.3.0's native objects are not reliable after many independent
# Basis lifetimes in one Windows process.  The default driver therefore gives
# each bounded test group a fresh Julia process.  Supplying --suite=<name>
# runs just that group, which is also useful on a batch node.
const RESILIENCE_SUITES = ("checkpoint", "warm", "blocks", "cross-n")
const TEST_PROJECT_DIR = normpath(joinpath(@__DIR__, ".."))
const ACTIVE_SUITE = let matches = [split(arg, '='; limit=2)[2]
                                    for arg in ARGS if startswith(arg, "--suite=")]
    isempty(matches) ? "all" : only(matches)
end

if ACTIVE_SUITE == "all"
    for suite in RESILIENCE_SUITES
        command = `$(Base.julia_cmd()) --threads=$(Threads.nthreads()) --project=$TEST_PROJECT_DIR $(@__FILE__) --suite=$suite`
        run(command)
    end
    println("O(5) resilience validation passed (all isolated suites)")
    exit()
end
ACTIVE_SUITE in RESILIENCE_SUITES ||
    error("--suite must be one of all,$(join(RESILIENCE_SUITES, ','))")

if ACTIVE_SUITE != "blocks"
    include(joinpath(@__DIR__, "o5_vector_scan.jl"))
end
if ACTIVE_SUITE == "cross-n"
    include(joinpath(@__DIR__, "o5_cross_n_seed.jl"))
    using .O5CrossNSeed
end

const TEST_NM = 4
const TEST_STATES = 8
const TEST_TOL = 1e-9
const TEST_NCV = 18
const TEST_THREADS = min(4, Threads.nthreads())
const TEST_POINT = (u1=0.197, h1=-0.0985)

# Frozen from an independent, clean monolithic N_orb=4 run with the constants
# above.  It lets resume/array tests compare against a cold calculation without
# repeatedly constructing native FuzzifiED bases in the same Windows process.
const EXPECTED_NM4 = (
    alpha=13.830133082995205,
    cost_core=0.07854599925417352,
    cost_full=0.0834524052995576,
    delta_phi=0.5233676207955887,
    delta_s=1.4735395023541462,
    delta_t2=1.2302904059895514,
    delta_j=2.1708214282335163,
    delta_stress=2.912516334540923,
    delta_t4=3.146097845684312,
    alpha_protected=13.721965688204524,
    cost_protected=0.07579539397680603,
    delta_phi_protected=0.519274289826233,
    delta_s_protected=1.4620147449180394,
    delta_t2_protected=1.2206681335751703,
    delta_j_protected=2.1538431318542606,
    delta_stress_protected=2.8897371391201796,
    delta_t4_protected=3.1214917767707346,
)

if ACTIVE_SUITE == "checkpoint"
@testset "safe native ARPACK ncv window" begin
    # The nonsymmetric ARPACK path permits ncv == dim but needs ncv >= nev+2.
    # The padded safe_get_eigensystem buffer makes these formerly corrupting
    # dim=15 boundary cases safe without dropping the thirteenth eigenstate.
    @test effective_ncv(18, 8, 15) == 15
    @test effective_ncv(36, 13, 15) == 15
    @test effective_ncv(0, 8, 15) == 15
    @test effective_ncv(0, 1, 3) == 3
    @test_throws ErrorException effective_ncv(2, 1, 3)
    @test_throws ErrorException effective_ncv(3, 2, 3)
end
end

function all_files(root; suffix=nothing)
    isdir(root) || return String[]
    paths = String[]
    for (directory, _, names) in walkdir(root), name in names
        path = joinpath(directory, name)
        suffix === nothing || endswith(path, suffix) || continue
        push!(paths, path)
    end
    return sort(paths)
end

file_snapshot(path) = (
    digest=bytes2hex(sha256(read(path))),
    size=filesize(path),
    mtime=stat(path).mtime,
)

function captured_stdout(f)
    path = tempname()
    result = nothing
    try
        open(path, "w") do io
            redirect_stdout(io) do
                result = f()
            end
        end
        return result, read(path, String)
    finally
        isfile(path) && rm(path; force=true)
    end
end

function one_sector_workspace(workspace; block_index=1, sector_index=1)
    block = workspace.sector_blocks[block_index]
    selected_block = merge(block, (sectors=block.sectors[sector_index:sector_index],))
    return merge(workspace, (sector_blocks=[selected_block],))
end

function sector_objects(workspace; block_index=1, sector_index=1)
    block = workspace.sector_blocks[block_index]
    sector = block.sectors[sector_index]
    cfs = Confs(
        workspace.no,
        [workspace.ne, 0, block.q1, block.q2, block.parity],
        workspace.qnd,
    )
    basis = make_basis(workspace, cfs, sector)
    l2mat = OpMat(Operator(basis, workspace.l2_terms);
                  num_th=TEST_THREADS, disp_std=false)
    c2mat = OpMat(Operator(basis, workspace.c2_terms);
                  num_th=TEST_THREADS, disp_std=false)
    return block, sector, cfs, basis, l2mat, c2mat
end

function sorted_energies(levels)
    return sort(Float64[level.energy for level in levels])
end

function test_solutions_close(actual, expected; atol=2e-8)
    @test length(actual) == length(expected)
    for ((levels_a, data_a), (levels_b, data_b)) in zip(actual, expected)
        energies_a = sorted_energies(levels_a)
        energies_b = sorted_energies(levels_b)
        @test length(energies_a) == length(energies_b)
        @test energies_a ≈ energies_b atol=atol rtol=0
        @test data_a.valid == data_b.valid
        if data_a.valid && data_b.valid
            for field in (:alpha, :cost_core, :cost_full, :delta_phi, :delta_s,
                          :delta_t2, :delta_j, :delta_stress, :delta_t4)
                value_a = getproperty(data_a, field)
                value_b = getproperty(data_b, field)
                if isfinite(value_a) && isfinite(value_b)
                    @test value_a ≈ value_b atol=5e-8 rtol=0
                else
                    @test isequal(value_a, value_b)
                end
            end
        end
    end
end

function csv_float_column(path, column)
    lines = readlines(path)
    header = split(only(lines[1:1]), ',')
    index = findfirst(==(String(column)), header)
    index === nothing && error("missing column $column in $path")
    return Float64[parse(Float64, split(line, ','; keepempty=true)[index])
                   for line in lines[2:end] if !isempty(line)]
end

function block_args(outdir, block_index)
    return [
        "--nm=$(TEST_NM)",
        "--sector-mode=highest",
        "--block-index=$block_index",
        "--states=$(TEST_STATES)",
        "--eig-tol=$(TEST_TOL)",
        "--ncv=$(TEST_NCV)",
        "--num-th=$(TEST_THREADS)",
        "--u-values=$(TEST_POINT.u1)",
        "--h-values=$(TEST_POINT.h1)",
        "--outdir=$outdir",
    ]
end

function merge_args(outdir)
    return [
        "--nm=$(TEST_NM)",
        "--sector-mode=highest",
        "--states=$(TEST_STATES)",
        "--eig-tol=$(TEST_TOL)",
        "--ncv=$(TEST_NCV)",
        "--seed-noise=1e-6",
        "--u-values=$(TEST_POINT.u1)",
        "--h-values=$(TEST_POINT.h1)",
        "--outdir=$outdir",
    ]
end

function scan_args(outdir, checkpoint_dir; resume)
    return [
        "--mode=point",
        "--nm=$(TEST_NM)",
        "--sector-mode=highest",
        "--states=$(TEST_STATES)",
        "--eig-tol=$(TEST_TOL)",
        "--ncv=$(TEST_NCV)",
        "--num-th=1",
        "--u-values=$(TEST_POINT.u1)",
        "--h-values=$(TEST_POINT.h1)",
        "--outdir=$outdir",
        "--checkpoint-dir=$checkpoint_dir",
        "--resume=$(resume)",
        "--save-seed=ground",
        "--seed-noise=1e-6",
    ]
end

function script_command(script, args)
    path = joinpath(@__DIR__, script)
    return `$(Base.julia_cmd()) --threads=1 --project=$TEST_PROJECT_DIR $path $args`
end

function command_output(command)
    path = tempname()
    try
        open(path, "w") do io
            run(pipeline(command; stdout=io, stderr=io))
        end
        return read(path, String)
    finally
        isfile(path) && rm(path; force=true)
    end
end

function run_commands_parallel(commands)
    paths = [tempname() for _ in commands]
    streams = IOStream[]
    processes = Any[]
    try
        for (command, path) in zip(commands, paths)
            io = open(path, "w")
            push!(streams, io)
            push!(processes, run(pipeline(command; stdout=io, stderr=io);
                                 wait=false))
        end
        foreach(wait, processes)
        return [success(process) for process in processes]
    finally
        foreach(io -> isopen(io) && close(io), streams)
        foreach(path -> isfile(path) && rm(path; force=true), paths)
    end
end

function compare_expected_data(data; atol=5e-8)
    @test data.valid
    for field in propertynames(EXPECTED_NM4)
        @test getproperty(data, field) ≈ getproperty(EXPECTED_NM4, field) atol=atol rtol=0
    end
end

function compare_expected_csv(path; atol=5e-8)
    for field in propertynames(EXPECTED_NM4)
        actual = only(csv_float_column(path, String(field)))
        @test actual ≈ getproperty(EXPECTED_NM4, field) atol=atol rtol=0
    end
end

if ACTIVE_SUITE == "checkpoint"
@testset "sector checkpoint and exact resume" begin
    workspace = build_workspace(
        TEST_NM; sector_mode=:highest, materialize_sectors=false,
        num_th=TEST_THREADS,
    )
    points = [TEST_POINT]
    mktempdir() do checkpoint_dir
        # A shortened workspace models a process that died after its first
        # charge block.  Its checkpoint signature is intentionally identical
        # to the full workspace signature.
        partial_workspace = merge(
            workspace, (sector_blocks=workspace.sector_blocks[1:1],)
        )
        solve_points_streaming(
            partial_workspace, points;
            nstates=TEST_STATES, eig_tol=TEST_TOL, ncv=TEST_NCV,
            num_th=TEST_THREADS, checkpoint_dir=checkpoint_dir,
            resume=false, save_seed=:none,
        )
        completed = all_files(joinpath(checkpoint_dir, "completed"); suffix=".jls")
        @test length(completed) == length(workspace.sector_blocks[1].sectors)
        before = Dict(path => file_snapshot(path) for path in completed)

        (resumed, resumed_stats), resume_log = captured_stdout() do
            solve_points_streaming(
                workspace, points;
                nstates=TEST_STATES, eig_tol=TEST_TOL, ncv=TEST_NCV,
                num_th=TEST_THREADS, checkpoint_dir=checkpoint_dir,
                resume=true, save_seed=:none,
            )
        end
        @test occursin("fully restored, construction skipped", resume_log)
        @test all(file_snapshot(path) == before[path] for path in completed)
        @test isempty(all_files(checkpoint_dir; suffix=".tmp"))

        _, resumed_data = only(resumed)
        compare_expected_data(resumed_data)
        @test resumed_stats == (
            total_configurations=337, resolved_sectors=9, largest_block=78,
        )

        # A syntactically readable checkpoint with a wrong basis fingerprint
        # must fail closed rather than silently seed the wrong Hilbert space.
        payload = open(deserialize, first(completed))
        corrupt = joinpath(checkpoint_dir, "corrupt_fingerprint.jls")
        atomic_serialize(
            corrupt,
            merge(payload, (basis_metadata_fingerprint="wrong",)),
        )
        sector = workspace.sector_blocks[1].sectors[1]
        signature = run_signature(
            workspace; nstates=TEST_STATES, eig_tol=TEST_TOL, ncv=TEST_NCV
        )
        @test_throws ErrorException load_sector_checkpoint(
            corrupt, signature, workspace, sector, TEST_POINT
        )
    end
end
end

if ACTIVE_SUITE == "warm"
@testset "same-basis warm start and invalid seeds" begin
    workspace = build_workspace(
        TEST_NM; sector_mode=:highest, materialize_sectors=false,
        num_th=TEST_THREADS,
    )
    small_workspace = one_sector_workspace(workspace)
    points = [TEST_POINT, (u1=0.198, h1=-0.0980)]
    mktempdir() do checkpoint_dir
        (warm, _), warm_log = captured_stdout() do
            solve_points_streaming(
                small_workspace, points;
                nstates=TEST_STATES, eig_tol=TEST_TOL, ncv=TEST_NCV,
                num_th=TEST_THREADS, checkpoint_dir=checkpoint_dir,
                resume=false, save_seed=:ground,
            )
        end
        @test occursin("warm_start=yes", warm_log)
        cold, _ = solve_points_streaming(
            small_workspace, points;
            nstates=TEST_STATES, eig_tol=TEST_TOL, ncv=TEST_NCV,
            num_th=TEST_THREADS,
        )
        test_solutions_close(warm, cold)

        block, sector, _, basis, l2mat, c2mat = sector_objects(workspace)
        seed_file = seed_path(checkpoint_dir, workspace, sector)
        @test isfile(seed_file)
        good_seed = load_ground_seed(seed_file, workspace, sector, basis)
        @test good_seed !== nothing
        @test norm(good_seed) ≈ 1.0 atol=1e-12

        seed_payload = open(deserialize, seed_file)
        bad_cases = (
            wrong_length=merge(seed_payload, (state=zeros(basis.dim - 1),)),
            nan=merge(seed_payload, (state=fill(NaN, basis.dim),)),
            zero=merge(seed_payload, (state=zeros(basis.dim),)),
            fingerprint=merge(
                seed_payload, (basis_sample_fingerprint="wrong",)
            ),
        )
        for (name, payload) in pairs(bad_cases)
            path = joinpath(checkpoint_dir, "bad_$(name).jls")
            atomic_serialize(path, payload)
            @test isnothing(load_ground_seed(path, workspace, sector, basis))
        end

        h_terms = SimplifyTerms(
            workspace.density_terms - TEST_POINT.u1 * workspace.gradient_terms +
            TEST_POINT.h1 * workspace.field_terms
        )
        @test_throws ErrorException append_sector_spectrum!(
            NamedTuple[], basis, sector, l2mat, c2mat, h_terms;
            nstates=TEST_STATES, eig_tol=TEST_TOL, ncv=TEST_NCV,
            num_th=TEST_THREADS, initvec=zeros(basis.dim - 1),
        )
    end

    # Reconstruct every highest-weight basis in a fresh process.  This catches
    # a subtle class of fingerprint bugs where unused symmetry-array slots can
    # differ between otherwise identical Basis objects (notably Ry=-1).
    mktempdir() do root
        checkpoint_dir = joinpath(root, "checkpoints")
        fresh_dir = joinpath(root, "fresh")
        resumed_dir = joinpath(root, "resumed")
        scan_script = "o5_vector_scan.jl"
        command_output(script_command(
            scan_script,
            scan_args(fresh_dir, checkpoint_dir; resume=false),
        ))
        seeds = all_files(joinpath(checkpoint_dir, "seeds"); suffix=".jls")
        completed = all_files(
            joinpath(checkpoint_dir, "completed"); suffix=".jls"
        )
        @test length(seeds) == 8
        @test length(completed) == 10

        # Model a lost final-results generation while retaining the small
        # eigenvector seeds.  Moving rather than deleting keeps the simulated
        # failure reversible inside the temporary test directory.
        interrupted = joinpath(checkpoint_dir, "interrupted")
        mkpath(interrupted)
        for path in completed
            mv(path, joinpath(interrupted, basename(path)))
        end
        resume_log = command_output(script_command(
            scan_script,
            scan_args(resumed_dir, checkpoint_dir; resume=true),
        ))
        @test length(collect(eachmatch(r"warm_start=yes", resume_log))) == 8
        @test length(collect(eachmatch(
            r"loaded same-basis ground seed", resume_log
        ))) == 8
        compare_expected_csv(joinpath(fresh_dir, "best_nm4.csv"))
        compare_expected_csv(joinpath(resumed_dir, "best_nm4.csv"))
    end
end
end

if ACTIVE_SUITE == "blocks"
@testset "charge-block outputs merge to monolithic baseline" begin
    mktempdir() do outdir
        first_command = script_command(
            "o5_block_task.jl", block_args(outdir, 1)
        )
        command_output(first_command)
        first_block_entries = [(sector_index=1,), (sector_index=2,)]
        first_outputs = [begin
            directory = joinpath(
                outdir, "sector_parts", "nm4_highest",
                @sprintf("sector_%02d", item.sector_index),
            )
            (csv=joinpath(directory, "point_0001.csv"),
             done=joinpath(directory, "point_0001.done"))
        end for item in first_block_entries]
        @test all(isfile(item.csv) && isfile(item.done) for item in first_outputs)
        first_before = Dict(
            path => file_snapshot(path)
            for item in first_outputs for path in (item.csv, item.done)
        )
        skip_log = command_output(first_command)
        @test occursin("nothing to do", skip_log)
        @test all(file_snapshot(path) == snapshot
                  for (path, snapshot) in first_before)

        # Merge refuses a partial job set, which prevents publishing a result
        # after an array member failed.
        merge_command = script_command(
            "o5_merge_sectors.jl", merge_args(outdir)
        )
        @test_throws ProcessFailedException command_output(merge_command)

        # This is the same process-level concurrency used by the five-element
        # Slurm array: each block owns one Confs object and writes disjoint
        # atomic sector files.
        commands = [
            script_command("o5_block_task.jl", block_args(outdir, index))
            for index in 2:5
        ]
        @test all(run_commands_parallel(commands))
        command_output(merge_command)
        best_path = joinpath(outdir, "best_nm4.csv")
        spectrum_path = joinpath(outdir, "spectrum_nm4.csv")
        compare_expected_csv(best_path)

        part_csv = all_files(joinpath(outdir, "sector_parts"); suffix=".csv")
        done = all_files(joinpath(outdir, "sector_parts"); suffix=".done")
        @test length(part_csv) == 10
        @test length(done) == 10
        @test sum(max(length(readlines(path)) - 1, 0) for path in part_csv) == 64
        @test length(readlines(spectrum_path)) - 1 == 37
        @test isempty(all_files(joinpath(outdir, "sector_parts"); suffix=".tmp"))
    end
end
end

if ACTIVE_SUITE == "cross-n"
@testset "N to N+2 low-order seed legality" begin
    source_workspace = build_workspace(
        4; sector_mode=:highest, materialize_sectors=false,
        num_th=TEST_THREADS,
    )
    source_block, source_sector, _, source_basis, source_l2, source_c2 =
        sector_objects(source_workspace)
    source_terms = SimplifyTerms(
        source_workspace.density_terms - TEST_POINT.u1 * source_workspace.gradient_terms +
        TEST_POINT.h1 * source_workspace.field_terms
    )
    source_result = append_sector_spectrum!(
        NamedTuple[], source_basis, source_sector, source_l2, source_c2,
        source_terms;
        nstates=TEST_STATES, eig_tol=TEST_TOL, ncv=TEST_NCV,
        num_th=TEST_THREADS, capture_ground=true,
    )
    source_state = source_result.ground_state

    target_workspace = build_workspace(
        6; sector_mode=:highest, materialize_sectors=false,
        num_th=TEST_THREADS,
    )
    target_block, _, _, target_basis, _, _ = sector_objects(target_workspace)
    target_secd = [
        target_workspace.ne, 0, target_block.q1, target_block.q2,
        target_block.parity,
    ]
    seed, diagnostics = embed_state_n_to_nplus2(
        source_basis, source_state, target_basis;
        target_secd=target_secd, target_qnd=target_workspace.qnd,
    )
    @test target_workspace.ne - source_workspace.ne == 2
    @test length(seed) == target_basis.dim
    @test norm(seed) ≈ 1.0 atol=1e-12
    @test maximum(abs, imag.(seed)) < 1e-12
    @test diagnostics.source_nm == 4
    @test diagnostics.target_nm == 6
    @test diagnostics.projected_norm_before_normalization > 0
    @test diagnostics.attempted > diagnostics.pauli_blocked
    @test all(
        validate_configuration_sector(cf, target_secd, target_workspace.qnd)
        for cf in target_basis.cfs.conf
    )

    @test_throws DimensionMismatch embed_state_n_to_nplus2(
        source_basis, zeros(source_basis.dim - 1), target_basis
    )
    @test_throws ArgumentError embed_state_n_to_nplus2(
        source_basis, zeros(source_basis.dim), target_basis
    )
    nan_source = copy(source_state)
    nan_source[1] = NaN
    @test_throws ArgumentError embed_state_n_to_nplus2(
        source_basis, nan_source, target_basis
    )

    wrong_workspace = build_workspace(
        5; sector_mode=:highest, materialize_sectors=false,
        num_th=TEST_THREADS,
    )
    _, _, _, wrong_basis, _, _ = sector_objects(wrong_workspace)
    @test_throws ArgumentError embed_state_n_to_nplus2(
        source_basis, source_state, wrong_basis
    )

    odd_workspace = build_workspace(
        3; sector_mode=:highest, materialize_sectors=false,
        num_th=TEST_THREADS,
    )
    _, _, _, odd_basis, _, _ = sector_objects(odd_workspace)
    @test_throws ArgumentError embed_state_n_to_nplus2(
        odd_basis, ones(odd_basis.dim), wrong_basis
    )

    bad_secd = copy(target_secd)
    bad_secd[3] += 1
    @test_throws ErrorException embed_state_n_to_nplus2(
        source_basis, source_state, target_basis;
        target_secd=bad_secd, target_qnd=target_workspace.qnd,
    )
end
end

println("O(5) resilience suite passed: $ACTIVE_SUITE")
