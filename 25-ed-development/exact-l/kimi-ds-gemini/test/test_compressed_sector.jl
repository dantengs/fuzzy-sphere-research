module CompressedSectorDriverTests
using Test, LinearAlgebra
include(joinpath(@__DIR__, "..", "experiments", "compressed_sector.jl"))

@testset "compressed-sector result and W validation" begin
    H = Matrix(Diagonal([1.0, 2.0, 7.0]))
    C2 = Matrix(Diagonal([0.0, 0.0, 2.0]))
    W = Matrix{Float64}(I, 3, 3)[:, 1:2]
    vectors = copy(W)
    good = (; values=[1.0, 2.0], vectors, residuals=[0.0, 0.0],
            c2_dev=[0.0, 0.0], casimir_residuals=[0.0, 0.0],
            status=:converged, representation_status=:verified,
            window_status=:complete, window_complete=true,
            window_evidence=(grade=:exhaustive_full_space, global_minimum_certified=true),
            info=(method=:thick_restart_block_davidson,))
    target_values = eigvals(Hermitian(W' * (H * W)))

    run_validation = validate_solver_result(H, C2, good; casimir=0.0, nev=2, tol=1e-12)
    @test run_validation.passed
    wrong_method = merge(good, (; info=(method=:penalty_eigensolver,)))
    wrong_method_report = validate_solver_result(H, C2, wrong_method;
        casimir=0.0, nev=2, tol=1e-12)
    @test !wrong_method_report.passed
    @test any(occursin("solver method", reason) for reason in wrong_method_report.reasons)

    run_record = _serialized_result("run", 4, 0, 0, 1, 0.0, 2,
        COMPRESSED_SECTOR_TOL, COMPRESSED_SECTOR_TOL, run_validation)
    check_validation = validate_target_projection(H, C2, W, target_values, good;
        casimir=0.0, nev=2, tol=1e-12)
    check_record = _serialized_result("check", 4, 0, 0, 1, 0.0, 2,
        COMPRESSED_SECTOR_TOL, COMPRESSED_SECTOR_TOL, check_validation;
        target_dim=size(W, 2), target_values, check_status="passed")
    @test run_record.schema_version == COMPRESSED_SECTOR_SCHEMA
    @test check_record.schema_version == run_record.schema_version
    for field in (:solver_api, :solver_method_requested, :solver_method,
                  :solver_method_actual, :solver_status, :representation_status,
                  :window_status, :window_evidence_grade, :window_complete)
        @test getproperty(run_record, field) == getproperty(check_record, field)
    end
    @test run_record.overall_status == "success"
    @test run_record.overall_passed
    @test run_record.check_status == "not_requested"
    @test check_record.overall_status == "success"
    @test check_record.check_status == "passed"
    @test check_record.target_dim == size(W, 2)
    @test isapprox(check_record.target_values, target_values; atol=1e-12)

    failed_record = _serialized_result("check", 4, 0, 0, 1, 0.0, 2,
        COMPRESSED_SECTOR_TOL, COMPRESSED_SECTOR_TOL, wrong_method_report;
        target_dim=size(W, 2), target_values, check_status="failed",
        check_reasons=wrong_method_report.reasons)
    @test failed_record.validation_passed == false
    @test failed_record.overall_passed == false
    @test failed_record.overall_status == "failed"
    wrong_method_target = validate_target_projection(H, C2, W, target_values, wrong_method;
        casimir=0.0, nev=2, tol=1e-12)
    @test !wrong_method_target.passed
    @test any(occursin("solver method", reason) for reason in wrong_method_target.reasons)
    local_only = merge(good, (; status=:window_converged_with_guards,
        window_status=:window_converged_with_guards, window_complete=false,
        window_evidence=(grade=:window_converged_with_guards, global_minimum_certified=false)))
    local_report = validate_solver_result(H, C2, local_only; casimir=0.0, nev=2, tol=1e-12)
    @test !local_report.passed
    @test local_report.window_evidence_grade == "window_converged_with_guards"
    budget_only = merge(good, (; status=:budget_exhausted,
        window_status=:budget_exhausted, window_complete=false,
        window_evidence=(grade=:unresolved, global_minimum_certified=false)))
    budget_report = validate_solver_result(H, C2, budget_only;
        casimir=0.0, nev=2, tol=1e-12)
    @test !budget_report.passed
    @test budget_report.window_evidence_grade == "unresolved"
    @test !budget_report.window_complete
    @test validate_target_projection(H, C2, W, target_values, good;
                                     casimir=0.0, nev=2, tol=1e-12).passed

    # Missing certification fields fail closed even when numerical arrays look valid.
    uncertified = (; values=good.values, vectors=good.vectors, residuals=good.residuals,
                   c2_dev=good.c2_dev, casimir_residuals=good.casimir_residuals)
    missing_status = validate_solver_result(H, C2, uncertified;
                                            casimir=0.0, nev=2, tol=1e-12)
    @test !missing_status.passed
    @test any(occursin("status", reason) || occursin("method", reason)
              for reason in missing_status.reasons)

    # A W spanning a different Casimir sector cannot certify the solver states.
    wrong_W = Matrix{Float64}(I, 3, 3)[:, [1, 3]]
    wrong_projection = validate_target_projection(H, C2, wrong_W, [1.0, 7.0], good;
                                                   casimir=0.0, nev=2, tol=1e-12)
    @test !wrong_projection.passed
    @test any(occursin("contained in target W", reason)
              for reason in wrong_projection.reasons)

    wrong_spectrum = validate_target_projection(H, C2, W, [1.0, 3.0], good;
                                                 casimir=0.0, nev=2, tol=1e-12)
    @test !wrong_spectrum.passed
    @test any(occursin("target-W spectrum", reason)
              for reason in wrong_spectrum.reasons)

    failed_solver = merge(good, (; status=:not_converged))
    @test !validate_solver_result(H, C2, failed_solver;
                                  casimir=0.0, nev=2, tol=1e-12).passed

    missing_diagnostic = (; values=good.values, vectors=good.vectors,
                          residuals=good.residuals, c2_dev=good.c2_dev,
                          status=good.status,
                          representation_status=good.representation_status,
                          window_status=good.window_status, window_complete=true,
                          info=good.info)
    @test !validate_solver_result(H, C2, missing_diagnostic;
                                  casimir=0.0, nev=2, tol=1e-12).passed
    nan_diagnostic = merge(good, (; casimir_residuals=[NaN, 0.0]))
    @test !validate_solver_result(H, C2, nan_diagnostic;
                                  casimir=0.0, nev=2, tol=1e-12).passed
end
end
