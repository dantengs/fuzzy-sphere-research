using Test
using SHA

# This suite fabricates only an offline, content-addressed evidence directory.  It
# deliberately invokes the production verifier rather than reproducing any verifier
# predicates in test helpers.
include(joinpath(@__DIR__, "..", "scripts", "Phase2FormalEvidence.jl"))
using .Phase2FormalEvidence

const P2_FORMAL_ROOT = normpath(joinpath(@__DIR__, ".."))
const P2_FORMAL_SHA = Phase2FormalEvidence.phase2_contract_sha256()
const P2_FORMAL_IDS = Phase2FormalEvidence.PHASE2_FIXTURE_IDS
const P2_FORMAL_VECTORS = ["random-1", "random-2", "random-3", "zeros", "ones",
    "alternating-sign", "first-basis", "last-basis"]
const P2_TEST_PROCESS = Dict("pid" => 4242, "invocation_uuid" => "offline-adversarial-run",
    "started_utc" => "2026-09-10T00:00:00.000Z",
    "ended_utc" => "2026-09-10T00:00:01.000Z")

sha(path) = Phase2FormalEvidence.sha256_file(path)
json(path, value) = Phase2FormalEvidence.write_json(path, value)
readjson(path) = Phase2FormalEvidence.read_strict_json(path)

function git!(root, args...)
    run(Cmd(["git", "-C", root, String.(args)...]))
end

function git_output(root, args...)
    output = tempname()
    try
        run(pipeline(Cmd(["git", "-C", root, String.(args)...]); stdout=output))
        strip(read(output, String))
    finally
        rm(output; force=true)
    end
end

function copy_formal_sources!(root)
    for relative in Phase2FormalEvidence.FORMAL_SOURCE_FILES
        source = joinpath(P2_FORMAL_ROOT, split(relative, '/')...)
        destination = joinpath(root, split(relative, '/')...)
        mkpath(dirname(destination))
        cp(source, destination; force=true)
    end
    for leaf in ("Project.toml", "Manifest.toml")
        cp(joinpath(P2_FORMAL_ROOT, leaf), joinpath(root, leaf); force=true)
    end
    write(joinpath(root, ".gitignore"), join((
        "/phase2_formal_evidence.json", "/phase2_receipt.json", "/phase2_component.json",
        "/stdout.log", "/stderr.log", "/external_gpu_telemetry.json", "/source_manifest.json",
        "/results/"
    ), "\n") * "\n")
    git!(root, "init", "-b", "phase2-adversarial")
    git!(root, "config", "user.email", "phase2-adversarial@example.invalid")
    git!(root, "config", "user.name", "Phase 2 Adversarial Test")
    git!(root, "add", ".")
    git!(root, "commit", "-m", "offline formal evidence sources")
    root
end

function source_manifest(root)
    entries = Any[]
    for relative in Phase2FormalEvidence.FORMAL_SOURCE_FILES
        push!(entries, Dict("relative_path" => relative,
            "sha256" => sha(joinpath(root, split(relative, '/')...))))
    end
    Dict("schema_version" => "phase2-half-csc-source-manifest-v1", "entries" => entries)
end

function p2_identity()
    Dict(id => Dict("dimension" => 1, "stored_nnz" => 0, "directed_nnz" => 0,
        "basis_sha256" => "not-applicable", "full_matrix_sha256" => repeat("a", 64),
        "half_payload_sha256" => repeat("b", 64)) for id in P2_FORMAL_IDS)
end

function p2_comparisons()
    Dict("$id|$vector" => Dict("reference_backend" => "upstream_cuda",
        "candidate_backend" => "half_csc_cuda", "matvec_relative_error" => 0.0,
        "hermiticity_bilinear_defect" => 0.0, "repeat_relative_spread" => 0.0,
        "pass" => true) for id in P2_FORMAL_IDS for vector in P2_FORMAL_VECTORS)
end

function p2_environment()
    Dict("julia_version" => "offline", "cuda_jl_version" => "offline",
        "fuzzified_version" => "offline", "krylovkit_version" => "offline",
        "cuda_driver_runtime" => "offline", "cuda_functional" => true,
        "device" => Dict("name" => "offline GPU", "uuid" => "GPU-01234567",
            "compute_capability" => "8.9"))
end

function p2_receipt(; source_sha, project_sha, manifest_sha, component_sha, stdout_sha, stderr_sha, head)
    Dict(
        "schema_version" => "phase2-half-csc-poc-receipt-v1",
        "status" => "computed_unvalidated", "validation_stage" => "P2-F1",
        "backend_selector" => "half_csc_cuda", "contract_sha256" => P2_FORMAL_SHA,
        "backend_id" => "project-resident-lower-half-csc-cuda-atomic-fp64-v1",
        "namespace" => "phase2/o5-vector-highest-weight-v1/resident-lower-half-csc-cuda-atomic-fp64-v1",
        "precision" => Dict("value_type" => "Float64", "input_type" => "Float64",
            "output_type" => "Float64", "arithmetic" => "FP64"),
        "index_types" => Dict("colptr" => "UInt64", "rowid" => "UInt32", "origin" => 1),
        "matrix_identities" => p2_identity(), "environment" => p2_environment(),
        "provenance" => Dict("git_branch" => "phase2-adversarial", "git_head" => head,
            "git_status" => String[], "source_manifest_sha256" => source_sha,
            "project_sha256" => project_sha, "manifest_sha256" => manifest_sha,
            "test_command" => "offline-phase2-formal", "stdout_sha256" => stdout_sha,
            "stderr_sha256" => stderr_sha, "artifact_sha256" => component_sha,
            "process" => deepcopy(P2_TEST_PROCESS)),
        "coverage" => Dict("completed_stages" => ["P2-F0", "P2-F1"],
            "fixture_ids" => copy(P2_FORMAL_IDS), "sector_tags" => String[],
            "vector_case_count" => 8, "bilinear_case_count" => 3, "repeat_count" => 3,
            "comparison_count" => 40, "exact_structure_pass" => true),
        "execution_attestation" => Dict("executed_backend" => "half_csc_cuda",
            "scalar_indexing" => false, "unified_memory_fallback" => false,
            "host_compute_fallback" => false, "full_matrix_materialized" => false,
            "cache_io" => false),
        "timings" => Dict("setup_seconds" => 0.001, "h2d_seconds" => 0.001,
            "kernel_seconds" => 0.001, "d2h_seconds" => 0.001, "total_seconds" => 0.004),
        "memory" => Dict("external_peak_total_used_mib" => 2.0, "limit_mib" => 7372.8,
            "target_pid_sample_count" => 2, "pass" => true),
        "comparisons" => p2_comparisons(), "failures" => String[])
end

function telemetry_sample(time; pid=4242, present=true, uuid="GPU-01234567", used=2.0)
    Dict("timestamp_utc" => time, "device_uuid" => uuid, "device_name" => "offline GPU",
        "pid" => pid, "target_pid_present" => present, "total_mib" => 8192.0,
        "used_mib" => used, "utilization_percent" => 10.0)
end

function p2_telemetry()
    baseline = telemetry_sample("2026-09-10T00:00:00.250Z")
    Dict("schema_version" => "phase2-external-gpu-telemetry-v1", "required" => true,
        "prelaunch_baseline" => telemetry_sample("2026-09-09T23:59:59.000Z"; pid=0, present=false),
        "baseline" => baseline,
        "samples" => Any[
            baseline,
            telemetry_sample("2026-09-10T00:00:00.750Z")],
        "sample_count" => 2, "peak_total_used_mib" => 2.0, "limit_mib" => 7372.8,
        "target_pid_sample_count" => 2, "pass" => true)
end

function p2_component(; source_sha, project_sha, manifest_sha, head)
    pairs = Dict(id => Dict("pairs" => Any[
        Dict("left" => "random-1", "right" => "random-2", "defect" => 0.0),
        Dict("left" => "random-2", "right" => "random-3", "defect" => 0.0),
        Dict("left" => "random-3", "right" => "ones", "defect" => 0.0)]) for id in P2_FORMAL_IDS)
    raw_comparisons = Dict(key => merge(value, Dict("vector_sha256" => repeat("c", 64),
        "cpu_output_sha256" => repeat("d", 64), "upstream_output_sha256" => repeat("e", 64),
        "candidate_output_sha256" => repeat("f", 64))) for (key,value) in p2_comparisons())
    Dict("schema_version" => "phase2-half-csc-formal-component-v1", "validation_stage" => "P2-F1",
        "backend_selector" => "half_csc_cuda", "command" => "offline-phase2-formal",
        "contract" => Dict("relative_path" => "docs/ai/phase2-half-csc-contract.json", "sha256" => P2_FORMAL_SHA),
        "source_manifest" => Dict("relative_path" => "source_manifest.json", "sha256" => source_sha),
        "project" => Dict("sha256" => project_sha), "manifest" => Dict("sha256" => manifest_sha),
        "git" => Dict("branch" => "phase2-adversarial", "head" => head, "status" => String[]),
        "process" => deepcopy(P2_TEST_PROCESS), "environment" => p2_environment(),
        "matrix_identities" => p2_identity(), "comparisons" => raw_comparisons,
        "bilinear_pairs" => pairs,
        "timings" => Dict("setup_seconds" => 0.001, "h2d_seconds" => 0.001,
            "kernel_seconds" => 0.001, "d2h_seconds" => 0.001, "total_seconds" => 0.004),
        "execution_attestation" => Dict("executed_backend" => "half_csc_cuda",
            "scalar_indexing" => false, "unified_memory_fallback" => false,
            "host_compute_fallback" => false, "full_matrix_materialized" => false, "cache_io" => false))
end

function write_wrapper!(root, wrapper)
    json(joinpath(root, "phase2_formal_evidence.json"), wrapper)
end

function rehash_wrapper!(root; receipt=false, component=false, stdout=false, stderr=false, telemetry=false, source=false)
    path = joinpath(root, "phase2_formal_evidence.json")
    wrapper = readjson(path)
    if receipt
        wrapper["receipt_sha256"] = sha(joinpath(root, "phase2_receipt.json"))
    end
    if component
        wrapper["component_sha256"] = sha(joinpath(root, "phase2_component.json"))
    end
    if stdout
        wrapper["stdout_sha256"] = sha(joinpath(root, "stdout.log"))
    end
    if stderr
        wrapper["stderr_sha256"] = sha(joinpath(root, "stderr.log"))
    end
    if telemetry
        wrapper["telemetry_sha256"] = sha(joinpath(root, "external_gpu_telemetry.json"))
    end
    if source
        wrapper["source_manifest_sha256"] = sha(joinpath(root, "source_manifest.json"))
    end
    write_wrapper!(root, wrapper)
end

function build_evidence_tree()
    repo = mktempdir()
    copy_formal_sources!(repo)
    head = git_output(repo, "rev-parse", "HEAD")
    root = joinpath(repo, "results", "phase2-half-csc", "offline-run")
    mkpath(root)
    manifest_path = joinpath(root, "source_manifest.json")
    json(manifest_path, source_manifest(repo))
    source_sha, project_sha, manifest_sha = sha(manifest_path), sha(joinpath(repo, "Project.toml")), sha(joinpath(repo, "Manifest.toml"))
    write(joinpath(root, "stdout.log"), "offline formal stdout\n")
    write(joinpath(root, "stderr.log"), "")
    json(joinpath(root, "external_gpu_telemetry.json"), p2_telemetry())
    component_path = joinpath(root, "phase2_component.json")
    json(component_path, p2_component(; source_sha, project_sha, manifest_sha, head))
    receipt_path = joinpath(root, "phase2_receipt.json")
    json(receipt_path, p2_receipt(; source_sha, project_sha, manifest_sha,
        component_sha=sha(component_path), stdout_sha=sha(joinpath(root, "stdout.log")),
        stderr_sha=sha(joinpath(root, "stderr.log")), head=head))
    wrapper = Dict("schema_version" => "phase2-half-csc-formal-evidence-v1",
        "status" => "computed_unvalidated", "exit_code" => 0, "contract_sha256" => P2_FORMAL_SHA,
        "git_branch" => "phase2-adversarial", "git_head" => head, "git_status" => String[],
        "command" => "offline-phase2-formal", "process" => deepcopy(P2_TEST_PROCESS),
        "receipt_relative_path" => "phase2_receipt.json", "receipt_sha256" => sha(receipt_path),
        "component_relative_path" => "phase2_component.json", "component_sha256" => sha(component_path),
        "stdout_relative_path" => "stdout.log", "stdout_sha256" => sha(joinpath(root, "stdout.log")),
        "stderr_relative_path" => "stderr.log", "stderr_sha256" => sha(joinpath(root, "stderr.log")),
        "telemetry_relative_path" => "external_gpu_telemetry.json", "telemetry_sha256" => sha(joinpath(root, "external_gpu_telemetry.json")),
        "source_manifest_relative_path" => "source_manifest.json", "source_manifest_sha256" => source_sha)
    write_wrapper!(root, wrapper)
    (repo=repo, run=root)
end

verify_tree(root) = Phase2FormalEvidence.verify_phase2_formal_evidence!(
    joinpath(root, "phase2_formal_evidence.json"); run_root=root)

function mutate_wrapper!(root, mutation!)
    path = joinpath(root, "phase2_formal_evidence.json")
    wrapper = readjson(path)
    mutation!(wrapper)
    write_wrapper!(root, wrapper)
end

function expect_rejection(label, mutation!)
    @testset "$label" begin
        tree = build_evidence_tree(); root = tree.run
        try
            mutation!(root)
            @test_throws Exception verify_tree(root)
        finally
            rm(tree.repo; recursive=true, force=true)
        end
    end
end

@testset "Phase 2 formal evidence adversarial verification" begin
    tree = build_evidence_tree(); root = tree.run
    try
        @test verify_tree(root)["status"] == "computed_unvalidated"
    finally
        rm(tree.repo; recursive=true, force=true)
    end

    expect_rejection("altered receipt artifact", root -> open(joinpath(root, "phase2_receipt.json"), "a") do io
        write(io, " ")
    end)
    expect_rejection("missing component artifact", root -> rm(joinpath(root, "phase2_component.json")))
    expect_rejection("substituted stderr artifact", root -> cp(joinpath(root, "stdout.log"), joinpath(root, "stderr.log"); force=true))
    expect_rejection("path-escaped receipt artifact", root -> mutate_wrapper!(root, w -> (w["receipt_relative_path"] = "../phase2_receipt.json")))
    expect_rejection("wrong contract binding", root -> mutate_wrapper!(root, w -> (w["contract_sha256"] = repeat("0", 64))))
    expect_rejection("altered source manifest", root -> open(joinpath(root, "source_manifest.json"), "a") do io
        write(io, " ")
    end)
    expect_rejection("altered stdout hash binding", root -> open(joinpath(root, "stdout.log"), "a") do io
        write(io, "tampered\n")
    end)
    expect_rejection("semantic metric mutation survives rehash", root -> begin
        receipt = readjson(joinpath(root, "phase2_receipt.json"))
        receipt["comparisons"]["diagonal-4|zeros"]["matvec_relative_error"] = 2e-12
        json(joinpath(root, "phase2_receipt.json"), receipt)
        rehash_wrapper!(root; receipt=true)
    end)
    expect_rejection("dirty current Git state", root -> begin
        repo = dirname(dirname(dirname(root)))
        write(joinpath(repo, "untracked-dirty.txt"), "dirty\n")
    end)
    expect_rejection("wrong committed Git head binding", root -> mutate_wrapper!(root, w -> (w["git_head"] = repeat("0", 40))))
    expect_rejection("malformed telemetry JSON", root -> begin
        write(joinpath(root, "external_gpu_telemetry.json"), "[]\n")
        rehash_wrapper!(root; telemetry=true)
    end)
    expect_rejection("wrong telemetry PID", root -> begin
        telemetry = readjson(joinpath(root, "external_gpu_telemetry.json"))
        telemetry["samples"][1]["pid"] = 99
        json(joinpath(root, "external_gpu_telemetry.json"), telemetry)
        rehash_wrapper!(root; telemetry=true)
    end)
    expect_rejection("wrong telemetry GPU UUID", root -> begin
        telemetry = readjson(joinpath(root, "external_gpu_telemetry.json"))
        telemetry["samples"][1]["device_uuid"] = "GPU-other"
        json(joinpath(root, "external_gpu_telemetry.json"), telemetry)
        rehash_wrapper!(root; telemetry=true)
    end)
    expect_rejection("telemetry outside process lifetime", root -> begin
        telemetry = readjson(joinpath(root, "external_gpu_telemetry.json"))
        telemetry["samples"][1]["timestamp_utc"] = "2026-09-10T00:00:02.000Z"
        json(joinpath(root, "external_gpu_telemetry.json"), telemetry)
        rehash_wrapper!(root; telemetry=true)
    end)
    expect_rejection("failed workload exit status", root -> mutate_wrapper!(root, w -> (w["exit_code"] = 1)))
    expect_rejection("failed wrapper status", root -> mutate_wrapper!(root, w -> (w["status"] = "failed")))
    expect_rejection("backend substitution", root -> begin
        receipt = readjson(joinpath(root, "phase2_receipt.json"))
        receipt["execution_attestation"]["executed_backend"] = "cpu"
        json(joinpath(root, "phase2_receipt.json"), receipt)
        rehash_wrapper!(root; receipt=true)
    end)
    expect_rejection("stage substitution", root -> begin
        receipt = readjson(joinpath(root, "phase2_receipt.json"))
        receipt["validation_stage"] = "P2-F0"
        json(joinpath(root, "phase2_receipt.json"), receipt)
        rehash_wrapper!(root; receipt=true)
    end)
    expect_rejection("raw timing failure", root -> begin
        receipt = readjson(joinpath(root, "phase2_receipt.json"))
        receipt["timings"]["kernel_seconds"] = 0.0
        json(joinpath(root, "phase2_receipt.json"), receipt)
        rehash_wrapper!(root; receipt=true)
    end)
    expect_rejection("raw memory failure", root -> begin
        receipt = readjson(joinpath(root, "phase2_receipt.json"))
        receipt["memory"]["external_peak_total_used_mib"] = 8000.0
        receipt["memory"]["pass"] = false
        json(joinpath(root, "phase2_receipt.json"), receipt)
        rehash_wrapper!(root; receipt=true)
    end)
end
