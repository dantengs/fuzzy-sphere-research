# test/test_runner_fingerprint.jl
# ==============================================================================
# W04/W05: production runner status gates and schema-v3 result checkpoints.
# These tests exercise synthetic results and checkpoint payloads; synthetic values
# are contract fixtures, not production spectra.
# ==============================================================================

using Test
using LinearAlgebra
using TOML

include(joinpath(@__DIR__, "..", "scripts", "load.jl"))
using FuzzySphereCore
using SO5DQCP
include(joinpath(@__DIR__, "..", "experiments", "run_dqcp_sector.jl"))

const TEST_REQUEST = Dict{String,Any}(
    "model" => "SO5DQCP",
    "N" => 2,
    "two_L" => 0,
    "q1" => 0,
    "q2" => 0,
    "u1" => 1.0,
    "v1" => -0.8717,
    "target_casimir" => 0.0,
    "nev" => 2,
    "tol" => 1e-10,
    "tol_null" => 0.05,
    "tol_casimir" => 1e-10,
    "orthogonality_tol" => 1e-10,
    "method" => "streaming_nullspace",
    "source_fingerprint" => "synthetic-source-fingerprint",
    "git_commit" => "synthetic-test-commit",
    "julia_version" => string(VERSION),
    "solver_version" => "test-core",
    "model_version" => "test-model",
    "basis_version" => "test-basis",
    "normalization" => "euclidean-orthonormal",
    "scalar_type" => "Float64"
)

function synthetic_solver_result(; values=[1.0, 2.0], vectors=[1.0 0.0; 0.0 1.0; 0.0 0.0],
        residuals=[1e-12, 2e-12], c2_dev=[0.9, 0.8], casimir_residuals=[2e-12, 3e-12],
        status=:converged, representation_status=:verified,
        window_status=:complete, window_complete=true,
        window_evidence_grade=:exhaustive_full_space)
    window_evidence = (; grade=window_evidence_grade,
        global_minimum_certified=window_evidence_grade == :exhaustive_full_space)
    return (; values, vectors, residuals, c2_dev, casimir_residuals, status,
            representation_status, window_status, window_complete, window_evidence)
end

function save_synthetic_checkpoint(path; result=synthetic_solver_result(), request=TEST_REQUEST)
    return save_checkpoint_raw(path;
        values=result.values, vectors=result.vectors, residuals=result.residuals,
        c2_dev=result.c2_dev, casimir_residuals=result.casimir_residuals,
        ed_seconds=0.25, sector_dim=size(result.vectors, 1), request=request,
        solver_status=result.status, representation_status=result.representation_status,
        window_status=result.window_status,
        window_evidence_grade=result.window_evidence.grade,
        window_complete=result.window_complete)
end

@testset "W14 runner memory summary TOML serialization" begin
    synthetic_measurement = (value, kind, source) ->
        (; value, unit="bytes", source, kind, available=value !== missing)
    all_available = (
        current_rss=synthetic_measurement(Int64(1024), :current_rss, "synthetic current RSS"),
        peak_rss=synthetic_measurement(Int64(2048), :peak_rss, "synthetic OS peak RSS"),
        julia_heap=synthetic_measurement(Int64(4096), :julia_live_heap, "synthetic Julia heap"))
    rss_unavailable = (
        current_rss=synthetic_measurement(missing, :current_rss, "synthetic unavailable current RSS"),
        peak_rss=all_available.peak_rss,
        julia_heap=all_available.julia_heap)

    for (prefix, measurements) in (("all_available", all_available),
                                   ("rss_unavailable", rss_unavailable))
        io = IOBuffer()
        record_memory_summary!(io, prefix; measurements=measurements)
        summary = TOML.parse(String(take!(io)))

        @test summary["$(prefix)_current_rss_unit"] == "bytes"
        @test summary["$(prefix)_current_rss_kind"] == "current_rss"
        @test summary["$(prefix)_current_rss_source"] == measurements.current_rss.source
        if measurements.current_rss.available
            @test summary["$(prefix)_current_rss_bytes"] == 1024
            @test summary["$(prefix)_current_rss_available"] === true
            @test summary["$(prefix)_rss_gib"] ≈ 1024 / (1024.0^3)
        else
            current_bytes = summary["$(prefix)_current_rss_bytes"]
            rss_gib = summary["$(prefix)_rss_gib"]
            @test current_bytes isa AbstractString
            @test current_bytes == "unavailable"
            @test summary["$(prefix)_current_rss_available"] === false
            @test rss_gib isa AbstractString
            @test rss_gib == "unavailable"
            @test current_bytes != "NaN" && current_bytes != "0"
            @test rss_gib != "NaN" && rss_gib != "0"
        end

        @test summary["$(prefix)_peak_rss_bytes"] == 2048
        @test summary["$(prefix)_peak_rss_available"] === true
        @test summary["$(prefix)_julia_heap_bytes"] == 4096
        @test summary["$(prefix)_julia_heap_available"] === true
    end
end

@testset "W04 runner result status and numerical validation" begin
    valid = synthetic_solver_result()
    report = validate_solver_result(valid; sector_dim=3, nev=2, tol=1e-10, tol_casimir=1e-10)
    @test report.passed
    @test report.solver_status == "converged"
    @test report.representation_status == "verified"
    @test report.window_status == "complete"
    @test report.window_evidence_grade == "exhaustive_full_space"

    # C expectation deviations remain diagnostics and cannot override full residual/status checks.
    expectation_only_large = synthetic_solver_result(c2_dev=[0.9, 0.8])
    @test validate_solver_result(expectation_only_large; sector_dim=3, nev=2,
        tol=1e-10, tol_casimir=1e-10).passed

    @test !validate_solver_result(merge(valid, (; residuals=[5e-9, 1e-12]));
        sector_dim=3, nev=2, tol=1e-10, tol_casimir=1e-10).passed
    @test !validate_solver_result(merge(valid, (; casimir_residuals=[2e-9, 1e-12]));
        sector_dim=3, nev=2, tol=1e-10, tol_casimir=1e-10).passed
    @test !validate_solver_result(merge(valid, (; status=:not_converged));
        sector_dim=3, nev=2, tol=1e-10, tol_casimir=1e-10).passed
    @test !validate_solver_result(merge(valid, (; representation_status=:unverified));
        sector_dim=3, nev=2, tol=1e-10, tol_casimir=1e-10).passed
    @test !validate_solver_result(merge(valid, (; window_complete=false));
        sector_dim=3, nev=2, tol=1e-10, tol_casimir=1e-10).passed
    local_only = synthetic_solver_result(status=:window_converged_with_guards,
        window_status=:window_converged_with_guards, window_complete=false,
        window_evidence_grade=:window_converged_with_guards)
    local_report = validate_solver_result(local_only; sector_dim=3, nev=2,
        tol=1e-10, tol_casimir=1e-10)
    @test !local_report.passed
    @test local_report.window_evidence_grade == "window_converged_with_guards"
    @test !local_report.window_passed
    budget_only = synthetic_solver_result(status=:budget_exhausted,
        window_status=:budget_exhausted, window_complete=false,
        window_evidence_grade=:unresolved)
    budget_report = validate_solver_result(budget_only; sector_dim=3, nev=2,
        tol=1e-10, tol_casimir=1e-10)
    @test !budget_report.passed
    @test budget_report.window_evidence_grade == "unresolved"
    @test !budget_report.window_passed
    @test !validate_solver_result(merge(valid, (; vectors=[1.0 0.0; 0.0 0.5; 0.0 0.0]));
        sector_dim=3, nev=2, tol=1e-10, tol_casimir=1e-10).passed
    @test !validate_solver_result(merge(valid, (; casimir_residuals=[1e-12]));
        sector_dim=3, nev=2, tol=1e-10, tol_casimir=1e-10).passed

    missing_casimir = (; values=valid.values, vectors=valid.vectors, residuals=valid.residuals,
        c2_dev=valid.c2_dev, status=:converged, representation_status=:verified,
        window_status=:complete, window_complete=true)
    missing_report = validate_solver_result(missing_casimir; sector_dim=3, nev=2,
        tol=1e-10, tol_casimir=1e-10)
    @test !missing_report.passed
    @test any(reason -> occursin("casimir_residuals", reason), missing_report.reasons)

    unknown_dir = mktempdir()
    @test run_dqcp_sector(0, 0, 0, 0, 1.0, -0.8717, unknown_dir, 1, 0.0;
        method=:unsupported, tol=1e-10) == :FAILED
    unknown_summary = TOML.parsefile(joinpath(unknown_dir, "summary.toml"))
    @test unknown_summary["status"] == "FAILED"
    @test occursin("unsupported method", unknown_summary["failure_reason"])
    @test !isfile(joinpath(unknown_dir, "checkpoint_raw_eigs.toml"))
end

@testset "W12 DQCP runner exposes sector-only diagnostics" begin
    diagnostics = _sector_diagnostic_summary([1.0, 2.0, 2.0, 4.0])
    @test diagnostics.sector_lowest_energy_diagnostic == 1.0
    @test diagnostics.sector_first_gap_diagnostic == 1.0
    @test diagnostics.sector_distinct_energy_cluster_count_diagnostic == 3
    @test !hasproperty(diagnostics, :cft_ground_state_energy)
    @test !hasproperty(diagnostics, :cft_first_gap)
    @test isnothing(_sector_diagnostic_summary(Float64[]))
    single_state = _sector_diagnostic_summary([3.5])
    @test single_state.sector_first_gap_diagnostic === nothing
    @test single_state.sector_distinct_energy_cluster_count_diagnostic == 1
end

@testset "W05 schema-v3 checkpoint identity, payload hash, and fail-closed loading" begin
    mktempdir() do tmpdir
        checkpoint = joinpath(tmpdir, "checkpoint_raw_eigs.toml")
        manifest = save_synthetic_checkpoint(checkpoint)
        @test manifest["schema_version"] == 3
        @test manifest["status"] == "SUCCESS"
        @test manifest["solver_status"] == "converged"
        @test manifest["representation_status"] == "verified"
        @test manifest["window_status"] == "complete"
        @test manifest["window_evidence_grade"] == "exhaustive_full_space"
        @test occursin(r"^[0-9a-f]{64}$", manifest["payload_sha256"])
        @test !haskey(manifest, "values") # result arrays, including vectors, live in the hashed payload
        @test isfile(joinpath(tmpdir, manifest["payload_file"]))

        loaded = load_checkpoint_raw(checkpoint, TEST_REQUEST)
        @test loaded["payload"]["vectors"] == synthetic_solver_result().vectors
        @test loaded["payload"]["casimir_residuals"] == [2e-12, 3e-12]
        @test FuzzySphereCore.verify_checkpoint_integrity(loaded, TEST_REQUEST)

        stricter_identity = copy(TEST_REQUEST)
        stricter_identity["u1"] = 1.0 + 1e-15
        @test_throws ArgumentError load_checkpoint_raw(checkpoint, stricter_identity)

        altered = deepcopy(loaded)
        altered["payload"]["values"][1] = NaN
        @test !FuzzySphereCore.verify_checkpoint_integrity(altered, TEST_REQUEST)
    end

    mktempdir() do tmpdir
        checkpoint = joinpath(tmpdir, "checkpoint_raw_eigs.toml")
        save_synthetic_checkpoint(checkpoint)
        manifest = TOML.parsefile(checkpoint)
        open(checkpoint, "w") do io
            manifest["status"] = "FAILED"
            TOML.print(io, manifest)
        end
        @test_throws ArgumentError load_checkpoint_raw(checkpoint, TEST_REQUEST)
    end

    mktempdir() do tmpdir
        checkpoint = joinpath(tmpdir, "checkpoint_raw_eigs.toml")
        manifest = save_synthetic_checkpoint(checkpoint)
        payload_path = joinpath(tmpdir, manifest["payload_file"])
        bytes = read(payload_path)
        bytes[end] = xor(bytes[end], 0x01)
        open(payload_path, "w") do io
            write(io, bytes)
        end
        @test_throws ArgumentError load_checkpoint_raw(checkpoint, TEST_REQUEST)
    end

    mktempdir() do tmpdir
        checkpoint = joinpath(tmpdir, "checkpoint_raw_eigs.toml")
        @test_throws ArgumentError save_checkpoint_raw(checkpoint;
            values=[1.0, 2.0], vectors=synthetic_solver_result().vectors,
            residuals=[1e-12, 2e-12], c2_dev=[0.0, 0.0],
            casimir_residuals=[1e-12, 2e-12], ed_seconds=0.1, sector_dim=3,
            request=TEST_REQUEST, solver_status=:failed,
            representation_status=:verified, window_status=:complete,
            window_evidence_grade=:exhaustive_full_space,
            window_complete=true)
        @test !isfile(checkpoint)
    end

    mktempdir() do tmpdir
        checkpoint = joinpath(tmpdir, "checkpoint_raw_eigs.toml")
        # Keep all other status bits positive so this specifically exercises
        # the persisted evidence-grade gate.
        @test_throws ArgumentError save_checkpoint_raw(checkpoint;
            values=[1.0, 2.0], vectors=synthetic_solver_result().vectors,
            residuals=[1e-12, 2e-12], c2_dev=[0.0, 0.0],
            casimir_residuals=[1e-12, 2e-12], ed_seconds=0.1, sector_dim=3,
            request=TEST_REQUEST, solver_status=:converged,
            representation_status=:verified, window_status=:complete,
            window_evidence_grade=:window_converged_with_guards,
            window_complete=true)
        @test !isfile(checkpoint)
    end

    mktempdir() do tmpdir
        old_checkpoint = joinpath(tmpdir, "checkpoint_raw_eigs.toml")
        write(old_checkpoint, "status = \"SOLVED\"\nvalues = [999.0]\n")
        @test_throws ArgumentError load_checkpoint_raw(old_checkpoint, TEST_REQUEST)
    end
end

@testset "W04 CLI exits nonzero for unsupported method before sector construction" begin
    mktempdir() do tmpdir
        julia_exe = unsafe_string(Base.JLOptions().julia_bin)
        if isdir(julia_exe)
            julia_exe = joinpath(julia_exe, Sys.iswindows() ? "julia.exe" : "julia")
        end
        script_path = normpath(joinpath(@__DIR__, "..", "experiments", "run_dqcp_sector.jl"))
        project_path = normpath(joinpath(@__DIR__, ".."))
        depot_path = get(ENV, "JULIA_DEPOT_PATH", "X:\\research\\fuzzy sphere计算优化\\.julia-depot")
        cmd = setenv(`"$julia_exe" --project="$project_path" --startup-file=no "$script_path" 0 0 0 0 1.0 -0.8717 "$tmpdir" 1 0.0 :unsupported 1e-10`,
                     "JULIA_DEPOT_PATH" => depot_path)
        process = run(ignorestatus(cmd))
        @test process.exitcode != 0
        @test !isfile(joinpath(tmpdir, "checkpoint_raw_eigs.toml"))
        summary = TOML.parsefile(joinpath(tmpdir, "summary.toml"))
        @test summary["status"] == "FAILED"
        @test summary["solver_status"] == "not_started"
    end
end
