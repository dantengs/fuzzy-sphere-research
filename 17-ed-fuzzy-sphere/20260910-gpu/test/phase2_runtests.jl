using Test
using LinearAlgebra
using SparseArrays

# This is intentionally separate from runtests.jl.  The legacy monolithic
# suite currently exercises unrelated GPUCompiler code that is unsuitable for
# a small deterministic Phase 2 contract gate.
include(joinpath(@__DIR__, "..", "scripts", "Phase2HalfCSC.jl"))
using .Phase2HalfCSC

const P2_IDS = ["diagonal-4", "offdiagonal-2", "tridiagonal-5",
    "empty-columns-6", "zero-3"]
const P2_SHA = "77167c630cc01d2a5a2bdf020ade001a976e456bbac4c9fa5f5f0a11d8155bbc"
const P2_CONTRACT_SHA = phase2_contract_sha256()

"Return a fixture entry whether the public registry is a Dict or a vector."
function fixture_entry(registry, id::String)
    registry isa AbstractDict && return registry[id]
    only(filter(item -> getproperty(item, :id) == id, registry))
end

function half_arrays(h)
    (n = getproperty(h, :n),
     colptr = getproperty(h, :colptr),
     rowid = getproperty(h, :rowid),
     values = getproperty(h, :values))
end

function expected_half(id)
    if id == "diagonal-4"
        return (n=4, colptr=UInt64[1, 2, 3, 4, 5],
            rowid=UInt32[1, 2, 3, 4], values=[2.0, -1.0, 3.0, 4.0])
    elseif id == "offdiagonal-2"
        return (n=2, colptr=UInt64[1, 2, 2], rowid=UInt32[2], values=[5.0])
    elseif id == "tridiagonal-5"
        return (n=5, colptr=UInt64[1, 3, 5, 7, 9, 10],
            rowid=UInt32[1, 2, 2, 3, 3, 4, 4, 5, 5],
            values=[2.0, -1.0, 3.0, 2.0, 5.0, -3.0, 7.0, 4.0, 11.0])
    elseif id == "empty-columns-6"
        return (n=6, colptr=UInt64[1, 3, 3, 4, 4, 5, 5],
            rowid=UInt32[4, 6, 5, 6], values=[1.0, 2.0, -3.0, 4.0])
    elseif id == "zero-3"
        return (n=3, colptr=UInt64[1, 1, 1, 1], rowid=UInt32[], values=Float64[])
    end
    error("unknown Phase 2 fixture $id")
end

directed_nnz(expected) = sum((expected.rowid[k] == j ? 1 : 2
    for j in 1:expected.n for k in Int(expected.colptr[j]):Int(expected.colptr[j + 1] - 1)); init=0)

function dense_oracle(h, x::Vector{Float64})
    a = half_arrays(h)
    y = zeros(Float64, a.n)
    for j in 1:a.n, k in Int(a.colptr[j]):Int(a.colptr[j + 1] - 1)
        i, v = Int(a.rowid[k]), a.values[k]
        y[i] += v * x[j]
        i == j || (y[j] += v * x[i])
    end
    y
end

function _cpu_apply(full::SparseMatrixCSC{Float64}, x)
    prepared = prepare_backend(full, :cpu)
    y = apply_backend(prepared, x)
    @test backend_identity(prepared) == backend_identity(:cpu)
    @test backend_namespace(prepared) == backend_namespace(:cpu)
    y
end

function base_receipt(; selector="cpu", stage=selector == "cpu" ? "P2-F0" : "P2-F1")
    backend = Dict(
        "cpu" => ("julia-sparsearrays-full-csc-cpu-fp64-reference-v1",
            "phase2/o5-vector-highest-weight-v1/cpu-full-csc-fp64-v1", "dense_cpu_oracle", "cpu"),
        "upstream_cuda" => ("cuda-jl-5.11.3-cusparse-full-csc-fp64-reference-v1",
            "phase2/o5-vector-highest-weight-v1/upstream-full-csc-cuda-fp64-v1", "cpu", "upstream_cuda"),
        "half_csc_cuda" => ("project-resident-lower-half-csc-cuda-atomic-fp64-v1",
            "phase2/o5-vector-highest-weight-v1/resident-lower-half-csc-cuda-atomic-fp64-v1", "cpu", "half_csc_cuda"))[selector]
    identities = Dict(id => Dict("dimension" => expected_half(id).n,
        "stored_nnz" => length(expected_half(id).values),
        "directed_nnz" => directed_nnz(expected_half(id)), "basis_sha256" => "not-applicable",
        "full_matrix_sha256" => P2_SHA, "half_payload_sha256" => P2_SHA) for id in P2_IDS)
    vector_ids = ["random-1", "random-2", "random-3", "zeros", "ones",
        "alternating-sign", "first-basis", "last-basis"]
    comparisons = Dict("$id|$kind" => Dict("reference_backend" => backend[3],
        "candidate_backend" => backend[4], "matvec_relative_error" => 0.0,
        "hermiticity_bilinear_defect" => 0.0, "repeat_relative_spread" => 0.0,
        "pass" => true) for id in P2_IDS for kind in vector_ids)
    Dict(
        "schema_version" => "phase2-half-csc-poc-receipt-v1",
        "status" => "computed_unvalidated", "validation_stage" => stage,
        "backend_selector" => selector, "contract_sha256" => P2_CONTRACT_SHA,
        "backend_id" => backend[1], "namespace" => backend[2],
        "precision" => Dict("value_type" => "Float64", "input_type" => "Float64",
            "output_type" => "Float64", "arithmetic" => "FP64"),
        "index_types" => Dict("colptr" => "UInt64", "rowid" => "UInt32", "origin" => 1),
        "matrix_identities" => identities,
        "environment" => Dict("julia_version" => "1.10.12", "cuda_jl_version" => "5.11.3",
            "fuzzified_version" => "1.3.0", "krylovkit_version" => "0.10.4",
            "cuda_driver_runtime" => "test", "cuda_functional" => selector != "cpu",
            "device" => Dict("name" => "test", "uuid" => "test-uuid", "compute_capability" => "8.9")),
        "provenance" => Dict("git_branch" => "codex/phase2", "git_head" => repeat("b", 40),
            "git_status" => String[], "source_manifest_sha256" => P2_SHA,
            "project_sha256" => P2_SHA, "manifest_sha256" => P2_SHA, "test_command" => "test",
            "stdout_sha256" => P2_SHA, "stderr_sha256" => P2_SHA, "artifact_sha256" => P2_SHA,
            "process" => Dict("pid" => 1234, "invocation_uuid" => "test-invocation",
                "started_utc" => "2026-09-09T00:00:00Z", "ended_utc" => "2026-09-09T00:00:01Z")),
        "coverage" => Dict("completed_stages" => stage == "P2-F0" ? ["P2-F0"] : ["P2-F0","P2-F1"], "fixture_ids" => copy(P2_IDS),
            "sector_tags" => String[], "vector_case_count" => 8, "bilinear_case_count" => 3,
            "repeat_count" => 3, "comparison_count" => 40, "exact_structure_pass" => true),
        "execution_attestation" => Dict("executed_backend" => selector,
            "scalar_indexing" => false, "unified_memory_fallback" => false,
            "host_compute_fallback" => false, "full_matrix_materialized" => selector != "half_csc_cuda",
            "cache_io" => false),
        "timings" => Dict("setup_seconds" => 0.001,
            "h2d_seconds" => selector == "cpu" ? 0.0 : 0.001,
            "kernel_seconds" => 0.001,
            "d2h_seconds" => selector == "cpu" ? 0.0 : 0.001,
            "total_seconds" => selector == "cpu" ? 0.002 : 0.004),
        "memory" => Dict("external_peak_total_used_mib" => 1.0, "limit_mib" => 7372.8,
            "target_pid_sample_count" => selector == "cpu" ? 0 : 1, "pass" => true),
        "comparisons" => comparisons, "failures" => String[])
end

@testset "Phase 2 canonical lower-half fixtures and CPU oracle" begin
    @test PHASE2_FIXTURE_IDS == P2_IDS
    fixtures = phase2_fixtures()
    @test Set(keys(fixtures isa AbstractDict ? fixtures : Dict(getproperty(x, :id) => x for x in fixtures))) == Set(P2_IDS)
    for id in P2_IDS
        fixture = fixture_entry(fixtures, id)
        h = getproperty(fixture, :half)
        full_input = getproperty(fixture, :full)
        expected = expected_half(id)
        actual = half_arrays(h)
        @test actual.n == expected.n
        @test actual.colptr == expected.colptr
        @test actual.rowid == expected.rowid
        @test actual.values == expected.values
        @test validate_half_csc(h) === h
        @test half_arrays(half_csc(full_input)) == expected
        full = Matrix(reconstruct_full(h))
        @test full == full'
        x = collect(Float64, 1:expected.n)
        @test dense_oracle(h, x) == full * x
        @test _cpu_apply(full_input, x) == dense_oracle(h, x)
        @test eltype(_cpu_apply(full_input, x)) === Float64
        timed = apply_backend_with_timings(prepare_backend(full_input, :cpu), x)
        @test timed.y == dense_oracle(h, x)
        @test all(isfinite, values(timed.timings))
    end
end

@testset "Phase 2 vectors, identity, and fail-closed selectors" begin
    fixtures = phase2_fixtures()
    for id in P2_IDS
        first_vectors, second_vectors = phase2_vectors(id), phase2_vectors(id)
        @test first_vectors == second_vectors
        @test Set(keys(first_vectors)) == Set(["random-1", "random-2", "random-3", "zeros", "ones",
            "alternating-sign", "first-basis", "last-basis"])
        @test all(x -> eltype(x) === Float64 && all(isfinite, x), values(first_vectors))
    end
    ids = [backend_identity(s) for s in (:cpu, :upstream_cuda, :half_csc_cuda)]
    namespaces = [backend_namespace(s) for s in (:cpu, :upstream_cuda, :half_csc_cuda)]
    @test length(unique(ids)) == 3
    @test length(unique(namespaces)) == 3
    full = getproperty(fixture_entry(fixtures, "diagonal-4"), :full)
    @test_throws Exception prepare_backend(full, :streamed_half_csc_cuda)
    @test_throws Exception prepare_backend(full, :matrix_free_cuda)
    @test_throws Exception prepare_backend(full, :not_a_backend)
end

@testset "Phase 2 constructor rejects malformed or unsafe half CSC" begin
    good = expected_half("diagonal-4")
    malformed = [
        (4, UInt64[1, 2, 3, 4], good.rowid, good.values),
        (4, UInt64[0, 2, 3, 4, 5], good.rowid, good.values),
        (4, UInt64[1, 3, 2, 4, 5], good.rowid, good.values),
        (4, UInt64[1, 2, 3, 4, 6], good.rowid, good.values),
        (2, UInt64[1, 2, 2], UInt32[0], [1.0]),
        (2, UInt64[1, 2, 2], UInt32[3], [1.0]),
        (2, UInt64[1, 1, 2], UInt32[1], [1.0]),
        (3, UInt64[1, 3, 3, 3], UInt32[3, 2], [1.0, 2.0]),
        (3, UInt64[1, 3, 3, 3], UInt32[2, 2], [1.0, 2.0]),
        (1, UInt64[1, 2], UInt32[1], [0.0]),
        (1, UInt64[1, 2], UInt32[1], [NaN]),
        (1, UInt64[1, 2], UInt32[1], [Inf]),
    ]
    for args in malformed
        @test_throws Exception HalfCSC(args...)
    end
    @test_throws Exception HalfCSC(typemax(UInt32) + UInt64(1), UInt64[1], UInt32[], Float64[])
    @test_throws Exception HalfCSC(1, UInt64[1, 2], UInt64[typemax(UInt32) + UInt64(1)], [1.0])
    @test_throws Exception HalfCSC(1, UInt64[1, 2], UInt32[1], Float32[1])
    h = HalfCSC(good.n, good.colptr, good.rowid, good.values)
    full = SparseMatrixCSC{Float64,Int}(reconstruct_full(h))
    cpu = prepare_backend(full, :cpu)
    @test_throws Exception apply_backend(cpu, Float32[1, 1, 1, 1])
    @test_throws Exception apply_backend(cpu, [NaN, 1.0, 1.0, 1.0])
end

@testset "Phase 2 numerical semantic negative controls" begin
    diagonal = HalfCSC(1, UInt64[1, 2], UInt32[1], [3.0])
    xdiag = [2.0]
    reference_diagonal = dense_oracle(diagonal, xdiag)
    @test norm(2 .* reference_diagonal - reference_diagonal) / max(norm(reference_diagonal), 1.0) > 1e-12
    offdiag = HalfCSC(2, UInt64[1, 2, 2], UInt32[2], [5.0])
    xoff = [2.0, -3.0]
    reference_offdiag = dense_oracle(offdiag, xoff)
    omitted = [0.0, 5.0 * xoff[1]]
    doubled = 2 .* reference_offdiag
    @test norm(omitted - reference_offdiag) / max(norm(reference_offdiag), norm(omitted), 1.0) > 1e-12
    @test norm(doubled - reference_offdiag) / max(norm(reference_offdiag), norm(doubled), 1.0) > 1e-12
end

@testset "Phase 2 strict receipt validation" begin
    valid = base_receipt()
    @test validate_phase2_receipt!(valid) === valid
    mutations = Dict{String, Function}(
        "missing top-level key" => r -> pop!(r, "timings"),
        "unknown top-level key" => r -> (r["unknown"] = true),
        "wrong backend tuple" => r -> (r["namespace"] = "phase2/collision"),
        "wrong contract hash" => r -> (r["contract_sha256"] = P2_SHA),
        "dirty git cannot succeed" => r -> (r["provenance"]["git_status"] = [" M file"]),
        "raw error overrides pass" => r -> (first(values(r["comparisons"]))["matvec_relative_error"] = 2e-12),
        "memory raw value overrides pass" => r -> (r["memory"]["external_peak_total_used_mib"] = 7372.8001),
        "Float32 value receipt" => r -> (r["precision"]["value_type"] = "Float32"),
        "Float32 input receipt" => r -> (r["precision"]["input_type"] = "Float32"),
        "Float32 output receipt" => r -> (r["precision"]["output_type"] = "Float32"),
        "Float32 arithmetic receipt" => r -> (r["precision"]["arithmetic"] = "FP32"),
        "missing exact comparison" => r -> pop!(r["comparisons"], first(keys(r["comparisons"]))),
        "missing matrix identity" => r -> pop!(r["matrix_identities"], "zero-3"),
        "wrong synthetic basis hash" => r -> (r["matrix_identities"]["diagonal-4"]["basis_sha256"] = P2_SHA),
        "malformed compute capability" => r -> (r["environment"]["device"]["compute_capability"] = "eight-nine"),
        "stored nnz UInt64 overflow" => r -> (r["matrix_identities"]["diagonal-4"]["stored_nnz"] = BigInt(typemax(UInt64))),
        "directed nnz UInt64 overflow" => r -> (r["matrix_identities"]["diagonal-4"]["directed_nnz"] = BigInt(typemax(UInt64))),
        "unmeasured setup" => r -> (r["timings"]["setup_seconds"] = 0.0),
    )
    for (label, mutate!) in mutations
        @testset "$label" begin
            mutated = deepcopy(valid); mutate!(mutated)
            @test_throws Exception validate_phase2_receipt!(mutated)
        end
    end
    cuda = base_receipt(selector="half_csc_cuda")
    @test validate_phase2_receipt!(cuda) === cuda
    for mutate! in (r -> (r["memory"]["target_pid_sample_count"] = 0),
            r -> (r["execution_attestation"]["unified_memory_fallback"] = true),
            r -> (r["execution_attestation"]["host_compute_fallback"] = true),
            r -> (r["execution_attestation"]["full_matrix_materialized"] = true),
            r -> (r["execution_attestation"]["cache_io"] = true),
            r -> (r["execution_attestation"]["scalar_indexing"] = true))
        mutated = deepcopy(cuda); mutate!(mutated)
        @test_throws Exception validate_phase2_receipt!(mutated)
    end
    failed = deepcopy(valid); failed["status"] = "failed"; failed["failures"] = ["expected"]
    @test validate_phase2_receipt!(failed) === failed
    for bad_failures in (Any[1], Any[""])
        malformed = deepcopy(failed); malformed["failures"] = bad_failures
        @test_throws Exception validate_phase2_receipt!(malformed)
    end
    bad_git_status = deepcopy(failed)
    bad_git_status["provenance"]["git_status"] = Any[1]
    @test_throws Exception validate_phase2_receipt!(bad_git_status)
end
