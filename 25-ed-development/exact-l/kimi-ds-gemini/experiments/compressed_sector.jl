# Compressed-sector production driver (Phase 1b/2 cluster campaign).
#
#   julia --threads=T --project=. experiments/compressed_sector.jl run   N L q1 parity casimir outdir [nev]
#   julia --threads=T --project=. experiments/compressed_sector.jl check N L q1 parity casimir outdir [nev]
#
# Both modes use FuzzySphereCore.solve_nullspace_projected and require its
# thick_restart_block_davidson kernel. Check mode additionally constructs the
# requested flavour-HW isometry and checks returned states against full H/C2,
# the W projector, and W'HW's target spectrum. Schema 3 records the solver route
# and overall validation status with the same fields for run and check outputs.

using O5Vector, FuzzySphereCore, LinearAlgebra, SparseArrays, Serialization, Printf, Dates

const THETA = (U1=0.197, h1=-0.0985)
const COMPRESSED_SECTOR_TOL = 1e-10
const COMPRESSED_SECTOR_SCHEMA = 3
const COMPRESSED_SECTOR_SOLVER_API = "FuzzySphereCore.solve_nullspace_projected"
const COMPRESSED_SECTOR_SOLVER_METHOD = "thick_restart_block_davidson"
# flavour_hw_isometry materializes a dense C2 eigensystem. Refuse dimensions
# beyond the documented dense route instead of risking an uncontrolled OOM.
const COMPRESSED_SECTOR_CHECK_MAX_DIM = 100_000

_status_text(value) = value isa Symbol ? String(value) : string(value)
_toml_string(value) = "\"" * replace(string(value), "\\" => "\\\\", "\"" => "\\\"", "\n" => "\\n") * "\""
_finite_real_vector(value) =
    value isa AbstractVector && all(x -> x isa Real && isfinite(x), value)
_finite_number_array(value) =
    (value isa AbstractVector || value isa AbstractMatrix) &&
    all(x -> x isa Number && isfinite(x), value)

function summary_line(io, key, value)
    println(io, "$key = $value")
    println(stdout, "$key = $value")
    flush(io)
    flush(stdout)
end

function _result_field(sol, name, fallback)
    hasproperty(sol, name) ? getproperty(sol, name) : fallback
end

function _result_method(sol)
    hasproperty(sol, :info) && hasproperty(sol.info, :method) ?
        _status_text(sol.info.method) : "missing"
end

"""
    validate_solver_result(H, C2, sol; casimir, nev, tol, tol_casimir)

Fail-closed validation of solver metadata plus independent full-space H/C2
residual, normalization, and orthogonality calculations.
"""
function validate_solver_result(H, C2, sol; casimir::Real, nev::Integer,
                                tol::Real=COMPRESSED_SECTOR_TOL,
                                tol_casimir::Real=tol)
    reasons = String[]
    size(H, 1) == size(H, 2) || push!(reasons, "Hamiltonian is not square")
    size(C2) == size(H) || push!(reasons, "Hamiltonian and C2 dimensions differ")
    isfinite(casimir) || push!(reasons, "requested Casimir is non-finite")
    isfinite(tol) && tol > 0 || push!(reasons, "solver tolerance must be finite and positive")
    isfinite(tol_casimir) && tol_casimir > 0 ||
        push!(reasons, "Casimir tolerance must be finite and positive")
    nev > 0 || push!(reasons, "requested state count must be positive")

    raw_values = _result_field(sol, :values, nothing)
    raw_vectors = _result_field(sol, :vectors, nothing)
    raw_residuals = _result_field(sol, :residuals, nothing)
    raw_c2_dev = _result_field(sol, :c2_dev, nothing)
    raw_casimir_residuals = _result_field(sol, :casimir_residuals, nothing)
    values = raw_values isa AbstractVector ? raw_values : Float64[]
    vectors = raw_vectors isa AbstractMatrix ? raw_vectors : zeros(Float64, size(H, 1), 0)
    residuals = raw_residuals isa AbstractVector ? raw_residuals : Float64[]
    c2_dev = raw_c2_dev isa AbstractVector ? raw_c2_dev : Float64[]
    casimir_residuals = raw_casimir_residuals isa AbstractVector ? raw_casimir_residuals : Float64[]
    raw_values isa AbstractVector || push!(reasons, "values are missing or not a vector")
    raw_vectors isa AbstractMatrix || push!(reasons, "vectors are missing or not a matrix")
    raw_residuals isa AbstractVector || push!(reasons, "residuals are missing or not a vector")
    raw_c2_dev isa AbstractVector || push!(reasons, "c2_dev is missing or not a vector")
    raw_casimir_residuals isa AbstractVector ||
        push!(reasons, "casimir_residuals are missing or not a vector")

    solver_status = hasproperty(sol, :status) ? _status_text(sol.status) : "missing"
    representation_status = hasproperty(sol, :representation_status) ?
        _status_text(sol.representation_status) : "missing"
    window_status = hasproperty(sol, :window_status) ? _status_text(sol.window_status) : "missing"
    window_complete = hasproperty(sol, :window_complete) ? sol.window_complete : false
    window_evidence_grade = hasproperty(sol, :window_evidence) &&
        hasproperty(sol.window_evidence, :grade) ? _status_text(sol.window_evidence.grade) : "missing"
    solver_method = _result_method(sol)
    solver_status == "converged" || push!(reasons, "solver status is $solver_status, expected converged")
    representation_status == "verified" ||
        push!(reasons, "representation status is $representation_status, expected verified")
    window_status == "complete" || push!(reasons, "window status is $window_status, expected complete")
    window_complete === true || push!(reasons, "window_complete is not true")
    window_evidence_grade == "exhaustive_full_space" ||
        push!(reasons, "window evidence grade is $window_evidence_grade, expected exhaustive_full_space")
    solver_method != "missing" || push!(reasons, "solver method is missing")
    solver_method == COMPRESSED_SECTOR_SOLVER_METHOD ||
        push!(reasons, "solver method is $solver_method, expected $COMPRESSED_SECTOR_SOLVER_METHOD")

    if raw_values isa AbstractVector && raw_vectors isa AbstractMatrix &&
       raw_residuals isa AbstractVector && raw_c2_dev isa AbstractVector &&
       raw_casimir_residuals isa AbstractVector
        k = length(values)
        k == nev || push!(reasons, "solver returned $k values; expected $nev")
        size(vectors) == (size(H, 1), k) ||
            push!(reasons, "vector dimensions do not match H and values")
        all(length(a) == k for a in (residuals, c2_dev, casimir_residuals)) ||
            push!(reasons, "diagnostic lengths do not match values")
        _finite_real_vector(values) || push!(reasons, "values contain non-real or non-finite entries")
        _finite_number_array(vectors) || push!(reasons, "vectors contain non-numeric or non-finite entries")
        _finite_real_vector(residuals) || push!(reasons, "H residuals contain non-real or non-finite entries")
        _finite_real_vector(c2_dev) ||
            push!(reasons, "C2 expectation deviations contain non-real or non-finite entries")
        _finite_real_vector(casimir_residuals) ||
            push!(reasons, "full Casimir residuals contain non-finite entries")
        all(x -> x isa Real && x >= 0, residuals) || push!(reasons, "H residuals must be nonnegative")
        all(x -> x isa Real && x >= 0, c2_dev) ||
            push!(reasons, "C2 expectation deviations must be nonnegative")
        all(x -> x isa Real && x >= 0, casimir_residuals) ||
            push!(reasons, "full Casimir residuals must be nonnegative")

        if size(vectors) == (size(H, 1), k) && k > 0 && size(H, 1) == size(H, 2) &&
           size(C2) == size(H) && _finite_real_vector(values) && _finite_number_array(vectors)
            gram_defect = norm(vectors' * vectors - I)
            gram_tol = max(100eps(Float64), tol)
            isfinite(gram_defect) && gram_defect <= gram_tol ||
                push!(reasons, "solver vectors are not normalized and orthogonal within tolerance")

            diagnostics_ok = all(length(a) == k for a in (residuals, c2_dev, casimir_residuals)) &&
                _finite_real_vector(residuals) && _finite_real_vector(c2_dev) &&
                _finite_real_vector(casimir_residuals)
            if diagnostics_ok
                for j in 1:k
                    v = view(vectors, :, j)
                    h_residual = norm(H * v - values[j] * v)
                    c_vector = C2 * v
                    c_residual = norm(c_vector - casimir * v)
                    c_deviation = abs(real(dot(v, c_vector)) - casimir)
                    isfinite(h_residual) && h_residual <= tol ||
                        push!(reasons, "full H residual for state $j exceeds tolerance")
                    isfinite(c_residual) && c_residual <= tol_casimir ||
                        push!(reasons, "full C2 residual for state $j exceeds tolerance")
                    isfinite(c_deviation) && c_deviation <= tol_casimir ||
                        push!(reasons, "C2 expectation deviation for state $j exceeds tolerance")
                    residuals[j] <= tol || push!(reasons, "reported H residual for state $j exceeds tolerance")
                    casimir_residuals[j] <= tol_casimir ||
                        push!(reasons, "reported full C2 residual for state $j exceeds tolerance")
                    c2_dev[j] <= tol_casimir ||
                        push!(reasons, "reported C2 expectation deviation for state $j exceeds tolerance")
                    abs(residuals[j] - h_residual) <= tol ||
                        push!(reasons, "reported and recomputed H residuals differ for state $j")
                    abs(casimir_residuals[j] - c_residual) <= tol_casimir ||
                        push!(reasons, "reported and recomputed C2 residuals differ for state $j")
                end
            end
        end
    end

    (; passed=isempty(reasons), reasons, solver_method, solver_status,
       representation_status, window_status, window_complete, window_evidence_grade,
       values, vectors, residuals, c2_dev, casimir_residuals)
end

"""
    validate_target_projection(H, C2, W, target_values, sol; ...)

Extend solver validation with full-W orthonormality and Casimir checks, state
projection residuals, and agreement with the lowest requested eigenvalues of
the target-space Hamiltonian W' * H * W.
"""
function validate_target_projection(H, C2, W, target_values, sol; casimir::Real,
                                    nev::Integer, tol::Real=COMPRESSED_SECTOR_TOL,
                                    tol_casimir::Real=tol)
    base = validate_solver_result(H, C2, sol; casimir, nev, tol, tol_casimir)
    reasons = copy(base.reasons)
    W isa AbstractMatrix || begin
        push!(reasons, "target W is missing or not a matrix")
        return merge(base, (; passed=false, reasons, target_dim=0,
                            max_w_projection_residual=Inf, max_target_spectrum_error=Inf))
    end
    size(W, 1) == size(H, 1) || push!(reasons, "target W row count does not match H")
    _finite_number_array(W) || push!(reasons, "target W contains non-numeric or non-finite entries")
    target_values isa AbstractVector ||
        push!(reasons, "target spectrum is missing or not a vector")
    spectrum = target_values isa AbstractVector ? target_values : Float64[]
    _finite_real_vector(spectrum) ||
        push!(reasons, "target spectrum contains non-real or non-finite entries")
    size(W, 2) > 0 || push!(reasons, "target W has no columns")

    max_w_projection_residual = Inf
    max_target_spectrum_error = Inf
    if size(W, 1) == size(H, 1) && _finite_number_array(W)
        gram_defect = norm(W' * W - I)
        gram_tol = max(100eps(Float64), tol_casimir)
        isfinite(gram_defect) && gram_defect <= gram_tol ||
            push!(reasons, "target W columns are not orthonormal within tolerance")
        if size(W, 2) > 0 && size(C2) == size(H)
            w_casimir_residuals = [norm(C2 * view(W, :, j) - casimir * view(W, :, j))
                                   for j in 1:size(W, 2)]
            all(isfinite, w_casimir_residuals) &&
                all(r -> r <= tol_casimir, w_casimir_residuals) ||
                push!(reasons, "target W is not an eigen-isometry of full C2 within tolerance")
        end
        if size(base.vectors, 1) == size(W, 1) && size(base.vectors, 2) > 0
            projection_residuals = [
                norm(view(base.vectors, :, j) - W * (W' * view(base.vectors, :, j)))
                for j in 1:size(base.vectors, 2)
            ]
            max_w_projection_residual = maximum(projection_residuals)
            all(isfinite, projection_residuals) &&
                all(r -> r <= tol_casimir, projection_residuals) ||
                push!(reasons, "solver states are not contained in target W within tolerance")
        else
            push!(reasons, "solver vectors cannot be projected into target W")
        end
    end

    if length(spectrum) >= nev && length(base.values) == nev &&
       _finite_real_vector(spectrum) && _finite_real_vector(base.values)
        ordered_spectrum = sort(real.(spectrum))
        spectrum_errors = [abs(real(base.values[j]) - ordered_spectrum[j]) for j in 1:nev]
        max_target_spectrum_error = maximum(spectrum_errors)
        all(e -> e <= tol, spectrum_errors) ||
            push!(reasons, "solver values disagree with the lowest target-W spectrum within tolerance")
    else
        push!(reasons, "target spectrum does not contain the requested number of states")
    end

    merge(base, (; passed=isempty(reasons), reasons, target_dim=size(W, 2),
                 max_w_projection_residual, max_target_spectrum_error))
end

function _empty_solver_record(n::Integer)
    (; values=Float64[], vectors=zeros(Float64, n, 0), residuals=Float64[],
       c2_dev=Float64[], casimir_residuals=Float64[], status=:not_run,
       representation_status=:unverified, window_status=:unverified,
       window_complete=false, window_evidence=(grade=:unresolved, reason=:not_started),
       info=(method=:not_started,))
end

function _serialized_result(mode, N, L, q1, parity, casimir, nev, tol, tol_casimir,
                            validation; target_dim=0, target_values=Float64[],
                            check_status="not_requested", check_reasons=String[])
    validation_passed = validation.passed === true
    overall_passed = validation_passed && (mode != "check" || check_status == "passed")
    (; schema_version=COMPRESSED_SECTOR_SCHEMA, mode, N, L, q1, q2=0, parity, casimir, nev, tol, tol_casimir,
       solver_api=COMPRESSED_SECTOR_SOLVER_API,
       solver_method_requested=COMPRESSED_SECTOR_SOLVER_METHOD,
       solver_method=validation.solver_method,
       solver_method_actual=validation.solver_method,
       solver_status=validation.solver_status,
       representation_status=validation.representation_status,
       window_status=validation.window_status,
       window_evidence_grade=validation.window_evidence_grade,
       window_complete=validation.window_complete === true,
       validation_passed, overall_passed,
       overall_status=overall_passed ? "success" : "failed",
       values=collect(validation.values), vectors=Matrix(validation.vectors),
       residuals=collect(validation.residuals), c2_dev=collect(validation.c2_dev),
       casimir_residuals=collect(validation.casimir_residuals),
       target_dim, target_values=collect(target_values), check_status,
       check_reasons=collect(check_reasons))
end

function run_sector(mode, N, L, q1, parity, casimir, outdir, nev;
                    tol::Real=COMPRESSED_SECTOR_TOL,
                    tol_casimir::Real=tol,
                    check_max_dim::Integer=COMPRESSED_SECTOR_CHECK_MAX_DIM)
    mode in ("run", "check") || throw(ArgumentError("mode must be run or check"))
    isfinite(casimir) || throw(ArgumentError("casimir must be finite"))
    nev > 0 || throw(ArgumentError("nev must be positive"))
    isfinite(tol) && tol > 0 || throw(ArgumentError("tol must be finite and positive"))
    isfinite(tol_casimir) && tol_casimir > 0 ||
        throw(ArgumentError("tol_casimir must be finite and positive"))
    mkpath(outdir)
    sumio = open(joinpath(outdir, "summary.toml"), "w")
    sol = nothing
    validation = nothing
    target_values = Float64[]
    target_dim = 0
    check_status = mode == "check" ? "failed" : "not_requested"
    check_reasons = String[]
    all_passed = false
    statuses_written = false
    try
        summary_line(sumio, "mode", _toml_string(mode))
        summary_line(sumio, "date", _toml_string(Dates.now()))
        summary_line(sumio, "threads", Threads.nthreads())
        summary_line(sumio, "N", N); summary_line(sumio, "L", L)
        summary_line(sumio, "q1", q1); summary_line(sumio, "q2", 0)
        summary_line(sumio, "parity", parity); summary_line(sumio, "casimir", casimir)
        summary_line(sumio, "nev", nev); summary_line(sumio, "tol", tol)
        summary_line(sumio, "tol_casimir", tol_casimir)
        summary_line(sumio, "solver_api", _toml_string(COMPRESSED_SECTOR_SOLVER_API))
        summary_line(sumio, "solver_method_requested", _toml_string(COMPRESSED_SECTOR_SOLVER_METHOD))

        t0 = time()
        ctx = O5Vector.ExactLContext(N)
        space = O5Vector.build_exact_l_space(N; L, M=0, q1, q2=0, parity, context=ctx)
        sector_dim = length(space)
        summary_line(sumio, "sector_dim", sector_dim)

        # Build the requested full isometry before solving so a dense route
        # limit or an impossible state count is rejected explicitly.
        W = nothing
        C2 = nothing
        if mode == "check"
            sector_dim <= check_max_dim ||
                throw(ArgumentError("check mode refuses sector dimension $sector_dim above dense-W limit $check_max_dim"))
            C2 = O5Vector.exact_operator(space, space, ctx.terms.C2, 0; key=:C2, parallel=true)
            hw = O5Vector.flavour_hw_isometry(space; casimir, tol=tol_casimir,
                                              C2, parallel=true)
            W = hw.W
            target_dim = size(W, 2)
            target_dim > 0 || throw(ArgumentError("target Casimir $casimir has no states in this sector"))
            nev <= target_dim ||
                throw(ArgumentError("requested nev=$nev exceeds target-W dimension $target_dim"))
        end

        # Fused Hamiltonian assembly avoids holding three separate matrices.
        H = O5Vector.assemble_fused_hamiltonian(space, ctx.terms, THETA; parallel=true)
        C2 === nothing &&
            (C2 = O5Vector.exact_operator(space, space, ctx.terms.C2, 0; key=:C2, parallel=true))
        O5Vector.cleanup_context!(ctx)
        GC.gc(true)
        summary_line(sumio, "assembly_seconds", round(time() - t0, digits=1))
        summary_line(sumio, "gc_seconds_after_assembly", round(Base.gc_num().total_time / 1e9, digits=1))

        t2 = time()
        sol = FuzzySphereCore.solve_nullspace_projected(
            H, C2; target_casimir=casimir, nev=nev, tol, tol_casimir,
            seed=42,
        )
        summary_line(sumio, "ed_seconds", round(time() - t2, digits=1))
        validation = validate_solver_result(H, C2, sol; casimir, nev, tol, tol_casimir)
        summary_line(sumio, "solver_method", _toml_string(validation.solver_method))
        summary_line(sumio, "solver_method_actual", _toml_string(validation.solver_method))
        summary_line(sumio, "solver_status", _toml_string(validation.solver_status))
        summary_line(sumio, "representation_status", _toml_string(validation.representation_status))
        summary_line(sumio, "window_status", _toml_string(validation.window_status))
        summary_line(sumio, "window_evidence_grade", _toml_string(validation.window_evidence_grade))
        summary_line(sumio, "window_complete", validation.window_complete === true)
        statuses_written = true
        if !isempty(validation.values) && length(validation.residuals) == length(validation.values) &&
           length(validation.casimir_residuals) == length(validation.values)
            summary_line(sumio, "ed_max_residual", @sprintf("%.3e", maximum(validation.residuals)))
            summary_line(sumio, "full_casimir_max_residual",
                         @sprintf("%.3e", maximum(validation.casimir_residuals)))
            for (i, e) in enumerate(validation.values)
                summary_line(sumio, "E$(i-1)", @sprintf("%.15e", e))
            end
        end

        if mode == "check"
            t3 = time()
            target_H = Hermitian(Matrix(W' * (H * W)))
            target_values = eigvals(target_H)
            summary_line(sumio, "target_dim", target_dim)
            summary_line(sumio, "dense_seconds", round(time() - t3, digits=1))
            target_validation = validate_target_projection(
                H, C2, W, target_values, sol; casimir, nev, tol, tol_casimir,
            )
            append!(check_reasons, target_validation.reasons)
            check_status = target_validation.passed ? "passed" : "failed"
            summary_line(sumio, "check_status", _toml_string(check_status))
            summary_line(sumio, "max_w_projection_residual",
                         @sprintf("%.3e", target_validation.max_w_projection_residual))
            summary_line(sumio, "max_target_spectrum_error",
                         @sprintf("%.3e", target_validation.max_target_spectrum_error))
            for (i, reason) in enumerate(unique(check_reasons))
                summary_line(sumio, "check_failure_$i", _toml_string(reason))
            end
            validation = target_validation
            all_passed = target_validation.passed
        else
            all_passed = validation.passed
            summary_line(sumio, "check_status", _toml_string(check_status))
            for (i, reason) in enumerate(unique(validation.reasons))
                summary_line(sumio, "validation_failure_$i", _toml_string(reason))
            end
        end

        summary_line(sumio, "total_seconds", round(time() - t0, digits=1))
        result = _serialized_result(mode, N, L, q1, parity, casimir, nev, tol, tol_casimir,
                                    validation; target_dim, target_values, check_status,
                                    check_reasons=mode == "check" ? check_reasons : validation.reasons)
        serialize(joinpath(outdir, "eigenpairs.jls"), result)
        summary_line(sumio, "result_file", _toml_string("eigenpairs.jls"))
        summary_line(sumio, "overall_status", _toml_string(all_passed ? "success" : "failed"))
        if all_passed
            println("DONE $mode N=$N L=$L q1=$q1 solver=$(validation.solver_method)")
        end
        return all_passed
    catch err
        message = sprint(showerror, err)
        push!(check_reasons, message)
        if !statuses_written
            fallback = if sol === nothing
                (; solver_method="not_started", solver_status="not_run",
                   representation_status="unverified", window_status="unverified",
                   window_evidence_grade="unresolved",
                   window_complete=false)
            else
                (; solver_method=_result_method(sol),
                   solver_status=hasproperty(sol, :status) ? _status_text(sol.status) : "missing",
                   representation_status=hasproperty(sol, :representation_status) ? _status_text(sol.representation_status) : "missing",
                   window_status=hasproperty(sol, :window_status) ? _status_text(sol.window_status) : "missing",
                   window_evidence_grade=hasproperty(sol, :window_evidence) && hasproperty(sol.window_evidence, :grade) ? _status_text(sol.window_evidence.grade) : "missing",
                   window_complete=hasproperty(sol, :window_complete) && sol.window_complete === true)
            end
            summary_line(sumio, "solver_method", _toml_string(fallback.solver_method))
            summary_line(sumio, "solver_status", _toml_string(fallback.solver_status))
            summary_line(sumio, "representation_status", _toml_string(fallback.representation_status))
            summary_line(sumio, "window_status", _toml_string(fallback.window_status))
            summary_line(sumio, "window_evidence_grade", _toml_string(fallback.window_evidence_grade))
            summary_line(sumio, "window_complete", fallback.window_complete)
        end
        summary_line(sumio, "check_status", _toml_string(check_status))
        summary_line(sumio, "overall_status", _toml_string("failed"))
        summary_line(sumio, "failure_reason", _toml_string(message))
        if sol === nothing
            sol = _empty_solver_record(0)
            validation = (; passed=false, reasons=[message], solver_method="not_started",
                           solver_status="not_run", representation_status="unverified",
                           window_status="unverified", window_evidence_grade="unresolved",
                           window_complete=false,
                           values=Float64[], vectors=zeros(Float64, 0, 0),
                           residuals=Float64[], c2_dev=Float64[], casimir_residuals=Float64[])
        elseif validation === nothing
            validation = (; passed=false, reasons=[message],
                           solver_method=_result_method(sol),
                           solver_status=hasproperty(sol, :status) ? _status_text(sol.status) : "missing",
                           representation_status=hasproperty(sol, :representation_status) ? _status_text(sol.representation_status) : "missing",
                           window_status=hasproperty(sol, :window_status) ? _status_text(sol.window_status) : "missing",
                           window_evidence_grade=hasproperty(sol, :window_evidence) && hasproperty(sol.window_evidence, :grade) ? _status_text(sol.window_evidence.grade) : "missing",
                           window_complete=hasproperty(sol, :window_complete) && sol.window_complete === true,
                           values=_result_field(sol, :values, Float64[]),
                           vectors=_result_field(sol, :vectors, zeros(Float64, 0, 0)),
                           residuals=_result_field(sol, :residuals, Float64[]),
                           c2_dev=_result_field(sol, :c2_dev, Float64[]),
                           casimir_residuals=_result_field(sol, :casimir_residuals, Float64[]))
        else
            validation = merge(validation, (; passed=false, reasons=vcat(validation.reasons, [message])))
        end
        try
            result = _serialized_result(mode, N, L, q1, parity, casimir, nev, tol, tol_casimir,
                                        validation; target_dim, target_values,
                                        check_status, check_reasons)
            serialize(joinpath(outdir, "eigenpairs.jls"), result)
            summary_line(sumio, "result_file", _toml_string("eigenpairs.jls"))
        catch save_err
            summary_line(sumio, "serialization_failure", _toml_string(sprint(showerror, save_err)))
        end
        println(stderr, "FAILED $mode N=$N L=$L q1=$q1: $message")
        return false
    finally
        close(sumio)
    end
end

function _parse_cli(args)
    length(args) in (7, 8) ||
        throw(ArgumentError("usage: compressed_sector.jl <run|check> N L q1 parity casimir outdir [nev]"))
    mode = args[1]
    mode in ("run", "check") || throw(ArgumentError("mode must be run or check"))
    N = parse(Int, args[2]); L = parse(Int, args[3])
    q1 = parse(Int, args[4]); parity = parse(Int, args[5])
    casimir = parse(Float64, args[6]); outdir = args[7]
    nev = length(args) == 8 ? parse(Int, args[8]) : 12
    (; mode, N, L, q1, parity, casimir, outdir, nev)
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    ok = try
        parsed = _parse_cli(ARGS)
        run_sector(parsed.mode, parsed.N, parsed.L, parsed.q1, parsed.parity,
                   parsed.casimir, parsed.outdir, parsed.nev)
    catch err
        println(stderr, "FAILED compressed_sector: ", sprint(showerror, err))
        false
    end
    exit(ok ? 0 : 2)
end
