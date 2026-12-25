using Test

include(joinpath(@__DIR__, "benchmark_contract_20260906_v1.jl"))
using .N10HeavyBenchmarkContract20260906V1

@testset "profiles and memory gates" begin
    @test profile("single48").process_count == 1
    @test profile("single48").omp_threads_per_process == 48
    @test profile("single128").omp_threads_per_process == 128
    @test profile("single256").omp_threads_per_process == 256
    @test profile("dual128").process_count == 2
    @test profile("dual128").sector_mode == :rank_sector
    @test_throws ErrorException profile("production")
    @test memory_band(AMBER_BYTES) == :pass
    @test memory_band(AMBER_BYTES + 1) == :amber
    @test memory_band(HARD_ABORT_BYTES) == :amber
    @test memory_band(HARD_ABORT_BYTES + 1) == :hard_abort
end

@testset "benchmark-only path confinement" begin
    mktempdir() do parent
        root = joinpath(parent, BENCHMARK_ROOT_BASENAME)
        mkdir(root)
        run = joinpath(root, "runs", "job-profile")
        @test checked_benchmark_root(root) == normpath(abspath(root))
        @test checked_run_path(root, run) == normpath(abspath(run))
        @test_throws ErrorException checked_run_path(root, root)
        @test_throws ErrorException checked_run_path(root, joinpath(parent, "production"))
        @test_throws ErrorException checked_benchmark_root(joinpath(parent, "results"))
    end
end

@testset "phase log and deterministic fingerprint" begin
    mktempdir() do directory
        recorder = PhaseRecorder(joinpath(directory, "phases.tsv");
            profile="single48", rank=0, sector="pair")
        @test with_phase(recorder, "unit") do
            7
        end == 7
        phase_text = read(recorder.path, String)
        @test occursin("\tbegin\tunit\t", phase_text)
        @test occursin("\tend\tunit\t", phase_text)
        metadata_path = joinpath(directory, "runtime_metadata.tsv")
        write_runtime_metadata(metadata_path; benchmark_profile=profile("single48"),
            rank=0, sector="pair", workload="basis", fuzzified_threads=48,
            blas_threads=1)
        metadata_text = read(metadata_path, String)
        @test occursin("fuzzified_threads_runtime\t48", metadata_text)
        @test occursin("blas_threads_runtime\t1", metadata_text)

        state_path = joinpath(directory, "toy_states.jls")
        write(state_path, "toy-state-cache")
        levels = [
            (state_index=1, energy=1.0, l2=0.0, c2=0.0, h_residual=1e-10,
             l2_residual=2e-10, c2_residual=3e-10, state=[1.0, 0.0]),
            (state_index=2, energy=2.0, l2=2.0, c2=4.0, h_residual=1e-10,
             l2_residual=2e-10, c2_residual=3e-10, state=[0.0, 1.0]),
        ]
        diagnostics = (max_h_residual=1e-10, max_l2_residual=2e-10,
            max_c2_residual=3e-10, max_state_norm_error=0.0, orthogonality_error=0.0)
        fp = joinpath(directory, "fingerprint.tsv")
        write_sector_fingerprint(fp; benchmark_profile=profile("single48"),
            shard_id="n10_pair_03_04", labels=(1, 0, 0, 0, -1), basis_dim=2,
            levels=levels, diagnostics=diagnostics, state_path=state_path,
            e0=-1.0, required_ceiling=5.5, ncv=160, nstates=72, eig_tol=1e-8,
            input_hashes=["toy" => file_sha256(state_path)])
        @test isfile(fp)
        @test isfile("$fp.sha256")
        @test occursin("n10_pair_03_04", read(fp, String))
        @test occursin("solver\t-1\t5.5\t160\t72\t1e-08", read(fp, String))
        @test compare_level_sets(levels, levels).pass
        sign_flipped = [merge(level, (state=-level.state,)) for level in levels]
        @test compare_level_sets(levels, sign_flipped).pass
        wrong = copy(sign_flipped)
        wrong[2] = merge(wrong[2], (state=[1.0, 0.0],))
        @test !compare_level_sets(levels, wrong).pass
    end
end
