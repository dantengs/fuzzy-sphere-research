using Test
using Dates
using LinearAlgebra
using SparseArrays
using CUDA
include(joinpath(@__DIR__, "..", "scripts", "Phase0Common.jl"))
using .Phase0Common
include(joinpath(@__DIR__, "..", "scripts", "O5Phase1Common.jl"))
using .O5Phase1Common
include(joinpath(@__DIR__, "..", "scripts", "O5Phase1bBlockLanczos.jl"))
using .O5Phase1bBlockLanczos
include(joinpath(@__DIR__, "..", "scripts", "O5Phase1bFullN6.jl"))
using .O5Phase1bFullN6

@testset "Phase 0 numerical helpers" begin
    @test eig_clusters([0.0, 1e-10, 1.0, 2.0]; atol=1e-8) == [1:2, 3:3, 4:4]
    @test principal_sine(Matrix{Float64}(I, 2, 2), Matrix{Float64}(I, 2, 2)) <= 1e-12
    @test principal_sine(3 .* Matrix{Float64}(I, 2, 2), 7 .* Matrix{Float64}(I, 2, 2)) <= 1e-12
    V = Matrix{Float64}(I, 3, 2)
    @test orthogonality(V) <= 1e-12
    A = Diagonal([1.0, 2.0, 3.0]); vals = [1.0, 2.0]
    @test maximum(residuals(A, vals, V)) <= 1e-12
    @test eigenvalue_error([1.0, 2.0], [1.0 + 1e-9, 2.0]) <= 1e-8
    @test memory_gate(floor(Int, 7.2 * 2.0^30))["pass"]
    @test !memory_gate(floor(Int, 7.21 * 2.0^30))["pass"]
    @test memory_gate(floor(Int, 8.3 * 2.0^30); diagnostic=true)["pass"]
    @test !memory_gate(floor(Int, 1.0 * 2.0^30); current_used_bytes=floor(Int, 6.3 * 2.0^30))["pass"]
    json_path = tempname()
    Phase0Common.write_json(json_path, Dict("items" => ["a", "b"], "failures" => String[]))
    json_text = read(json_path, String)
    @test occursin("\"items\":[\"a\",\"b\"]", json_text)
    @test occursin("\"failures\":[]", json_text)
end

@testset "Phase 1b BlockLanczos adapter guards" begin
    @test_throws ErrorException require_phase1b_contract(path=tempname(), expected_sha256=repeat("a", 64))
    @test occursin(r"^[0-9a-f]{64}$", require_phase1b_repeat_contract())
    repeat_ids = Any[Dict("mode"=>m,"repeat_index"=>r) for m in ("analytic","default_like") for r in 1:3]
    @test validate_repeat_identities!(repeat_ids) == 15
    duplicate_ids = copy(repeat_ids); duplicate_ids[6] = Dict("mode"=>"analytic","repeat_index"=>3)
    @test_throws ErrorException validate_repeat_identities!(duplicate_ids)
    analytic, report = block_initialization(32, 4, :analytic; seed=123)
    @test size(analytic) == (32, 4)
    @test report["rank"] == 4
    @test report["post_qr_gram_operator_norm"] <= 1e-12
    @test occursin(r"^[0-9a-f]{64}$", report["raw_payload_sha256"])
    @test_throws ErrorException O5Phase1bBlockLanczos._canonical_qr(ones(8, 4))
    @test phase1b_backend_id != gpu_backend_id
    @test startswith(phase1b_namespace, "phase1b/")
    @test O5Phase1bBlockLanczos.phase1b_output_dir() isa String
    @test isdefined(O5Phase1bBlockLanczos, :aggregate_p8_repeats)
    @test occursin("O5Phase1bBlockLanczos.phase1b_output_dir()", read(joinpath(@__DIR__, "..", "scripts", "validate_o5_phase1b_p8_repeat_child.jl"), String))
    aggregate_wrapper = read(joinpath(@__DIR__, "..", "scripts", "validate_o5_phase1b_p8_repeat_aggregate.jl"), String)
    @test occursin("O5Phase1bBlockLanczos.aggregate_p8_repeats", aggregate_wrapper)
    @test occursin("String.(split", aggregate_wrapper)
    repeat_runner = read(joinpath(@__DIR__, "..", "scripts", "run_phase1b_p8_repeats.ps1"), String)
    @test occursin("PHASE1B_JULIA_EXE", repeat_runner)
    @test !occursin("fuzzy sphere技术学习", repeat_runner)
    @test occursin("[pscustomobject][ordered]", repeat_runner)
    @test occursin("@(\$co.input_identity.PSObject.Properties).Count", repeat_runner)
    @test occursin("\$processHandle=\$p.Handle", repeat_runner)
    @test occursin("\$p.Refresh(); \$exitCodeValue=\$p.ExitCode", repeat_runner)
    @test occursin("exit_code=\$exitCode", repeat_runner)
    @test occursin("UTF8Encoding(\$false)", repeat_runner)
    @test !occursin(r"Set-Content.+Encoding utf8", repeat_runner)
    @test !occursin("maximum(residuals(", read(joinpath(@__DIR__, "..", "scripts", "O5Phase1bBlockLanczos.jl"), String))
    @test !occursin("=orthogonality(", read(joinpath(@__DIR__, "..", "scripts", "O5Phase1bBlockLanczos.jl"), String))
    contract_text = read(O5Phase1bBlockLanczos.repeat_contract_path(), String)
    for (old, replacement) in (("\"eager\": false", "\"eager\": 0"), ("\"verbosity\": 0", "\"verbosity\": false"),
            ("\"clean_committed_head_required\": true", "\"clean_committed_head_required\": 1"))
        mutated = tempname(); write(mutated, replace(contract_text, old => replacement))
        @test_throws ErrorException require_phase1b_repeat_contract(path=mutated)
    end
    @test O5Phase1bBlockLanczos._failed_artifact_identity(8, :analytic, 1, "test"; namespace=phase1b_repeat_namespace)["namespace"] == phase1b_repeat_namespace
    @test O5Phase1bBlockLanczos._positive_integer(Int32(123))
    @test !O5Phase1bBlockLanczos._positive_integer(true)
    nonsymmetric = SparseMatrixCSC{Float64,Int64}(sparse([0.0 1.0; 0.0 0.0]))
    @test_throws ErrorException solve_blocklanczos(nonsymmetric, Matrix{Float64}(I, 2, 2); device=false)
    # Exercise the public Block vector return shape on a repeated-eigenvalue
    # synthetic problem before any expensive FuzzifiED sector pilot.
    diagonal = vcat(zeros(4), collect(1.0:116.0))
    synthetic = SparseMatrixCSC{Float64,Int64}(sparse(Diagonal(diagonal)))
    start, _ = block_initialization(120, 4, :analytic; seed=456)
    cpu = solve_blocklanczos(synthetic, start; device=false)
    @test cpu.report["actual_returned_states"] >= 56
    @test cpu.report["convergence_info"]["converged"] >= 56
    CUDA.functional() || error("CUDA must be functional for the Phase 1b GPU adapter test")
    CUDA.allowscalar(false)
    @test CUDA.deviceid(CUDA.device()) isa Int
    gpu = solve_blocklanczos(synthetic, start; device=true)
    @test gpu.report["actual_returned_states"] >= 56
    @test gpu.report["convergence_info"]["converged"] >= 56
    @test gpu.report["raw_max_h_residual"] <= 1e-6
    evidence_path = tempname()
    evidence = write_published_evidence(evidence_path, [1.0,2.0], Matrix{Float64}(I,3,2); mode="analytic", repeat_index=1)
    reread = read_published_evidence(evidence_path; expected_mode="analytic", expected_repeat=1)
    @test reread["payload_sha256"] == evidence["payload_sha256"]
    @test_throws ErrorException read_published_evidence(evidence_path; expected_mode="default_like")
    open(evidence_path, "a") do io; write(io, UInt8[0x00]) end
    @test_throws ErrorException read_published_evidence(evidence_path; expected_mode="analytic", expected_repeat=1)
    @test_throws ErrorException read_published_evidence(tempname())
    # The project-local parser rejects the ambiguity classes regex extraction
    # used to accept, and v2 evidence cannot be swapped across identities.
    @test_throws ErrorException parse_phase1b_json("{\"mode\":\"analytic\",\"mode\":\"default_like\"}")
    @test_throws ErrorException parse_phase1b_json("{\"x\":1} trailing")
    @test_throws ErrorException parse_phase1b_json("\ufeff{}")
    bound_path = tempname(); matrix_hash=repeat("b",64); contract_hash=require_phase1b_repeat_contract()
    write_published_evidence(bound_path,[1.0,2.0],Matrix{Float64}(I,3,2);mode="analytic",repeat_index=1,role="gpu",contract_sha256=contract_hash,matrix_sha256=matrix_hash)
    @test read_published_evidence(bound_path;expected_role="gpu",expected_mode="analytic",expected_repeat=1,expected_contract_sha256=contract_hash,expected_matrix_sha256=matrix_hash)["identity"]["identity_sha256"] isa String
    @test_throws ErrorException read_published_evidence(bound_path;expected_role="cpu",expected_mode="analytic",expected_repeat=1,expected_contract_sha256=contract_hash,expected_matrix_sha256=matrix_hash)
    @test_throws ErrorException read_published_evidence(bound_path;expected_role="gpu",expected_mode="analytic",expected_repeat=2,expected_contract_sha256=contract_hash,expected_matrix_sha256=matrix_hash)
    oversolve_path = tempname()
    oversolve = write_oversolve_values(oversolve_path, collect(1.0:56.0); mode="analytic", repeat_index=1, role="gpu", contract_sha256=contract_hash, matrix_sha256=matrix_hash)
    @test read_oversolve_values(oversolve_path; expected_role="gpu", expected_mode="analytic", expected_repeat=1, expected_contract_sha256=contract_hash, expected_matrix_sha256=matrix_hash)["sha256"] == oversolve["sha256"]
    @test_throws ErrorException read_oversolve_values(oversolve_path; expected_role="cpu", expected_mode="analytic", expected_repeat=1, expected_contract_sha256=contract_hash, expected_matrix_sha256=matrix_hash)
    open(oversolve_path, "a") do io; write(io, UInt8[0x00]) end
    @test_throws ErrorException read_oversolve_values(oversolve_path; expected_mode="analytic", expected_repeat=1)
    oversized_path = tempname()
    open(oversized_path, "w") do io
        write(io, O5Phase1bBlockLanczos.PUBLISHED_MAGIC)
        write(io, Int64(2), Int64(100_001), Int64(48))
        identity=O5Phase1bBlockLanczos._binary_identity(;role="cpu",mode="analytic",repeat_index=1,contract_sha256=contract_hash,matrix_sha256=matrix_hash)
        O5Phase1bBlockLanczos._write_identity(io,identity)
    end
    @test_throws ErrorException read_published_evidence(oversized_path)
    component = Dict("schema_version"=>"phase1b-component-v2","status"=>"failed","batch"=>"N6_00p","started_utc"=>"test",
        "backend_id"=>phase1b_backend_id,"namespace"=>phase1b_namespace,"environment"=>Dict(),"input_identity"=>Dict(),"memory_preflight"=>Dict(),"sensitivity"=>Any[],
        "rows"=>Any[Dict("block_size"=>8,"mode"=>"analytic","status"=>"failed","artifact_identity"=>Dict())],"failures"=>["test"])
    @test validate_phase1b_component!(component) === component
    bad = copy(component); pop!(bad,"input_identity")
    @test_throws ErrorException validate_phase1b_component!(bad)
    raw_gram_bad = Dict("schema_version"=>"phase1b-component-v2","status"=>"computed_unvalidated","batch"=>"N6_00p","started_utc"=>"test",
        "backend_id"=>phase1b_backend_id,"namespace"=>phase1b_namespace,"environment"=>Dict(),"input_identity"=>Dict(),"memory_preflight"=>Dict(),"sensitivity"=>Any[],
        "rows"=>Any[Dict("block_size"=>8,"mode"=>"analytic","status"=>"computed_unvalidated","artifact_identity"=>Dict(),"cpu"=>Dict(),"gpu"=>Dict("raw_gram_operator_norm"=>1e-4),"cpu_gpu_labelled_projector_comparison"=>Dict())],"failures"=>Any[])
    @test_throws ErrorException validate_phase1b_component!(raw_gram_bad)
    fake_sha = repeat("a",64); fake_pid = 12345
    fake_sample = Dict("device_uuid"=>"device-uuid","pid"=>fake_pid,"target_pid_present"=>false)
    failed_receipt = Dict("schema_version"=>"phase1b-p8-repeat-child-receipt-v1","status"=>"failed","mode"=>"analytic","repeat_index"=>1,
        "exit_code"=>1,"component_relative_path"=>"phase1b_p8_repeat_child.json","component_sha256"=>"","component_schema"=>"missing","component_status"=>"missing",
        "evidence_sha256"=>Dict(),"telemetry_relative_path"=>"external_gpu_telemetry.json","telemetry_sha256"=>fake_sha,
        "telemetry"=>Dict("pass"=>false,"samples"=>Any[fake_sample,fake_sample]),"contract_sha256"=>contract_hash,
        "original_workspace_path"=>"C:\\original","effective_launch_workspace_path"=>"R:\\.","stdout_sha256"=>fake_sha,"stderr_sha256"=>fake_sha,
        "process_identity"=>Dict("pid"=>fake_pid,"started_utc"=>"start","ended_utc"=>"end","julia_process_identity"=>"julia-pid-$fake_pid","cuda_uuid"=>"device-uuid"))
    @test validate_phase1b_repeat_child_receipt!(failed_receipt; expected_contract_sha256=contract_hash) === failed_receipt
    invalid_failed_receipt = deepcopy(failed_receipt); invalid_failed_receipt["component_sha256"] = fake_sha
    @test_throws ErrorException validate_phase1b_repeat_child_receipt!(invalid_failed_receipt; expected_contract_sha256=contract_hash)
    incomplete_receipt = deepcopy(failed_receipt); incomplete_receipt["component_status"]="computed_incomplete"; incomplete_receipt["component_schema"]="phase1b-p8-repeat-child-v1"; incomplete_receipt["component_sha256"]=fake_sha; incomplete_receipt["evidence_sha256"]=Dict("cpu"=>fake_sha)
    @test validate_phase1b_repeat_child_receipt!(incomplete_receipt; expected_contract_sha256=contract_hash) === incomplete_receipt
end

function synthetic_full_n6_projector(count::Int=1; sine::Float64=0.0)
    block = Dict("ell"=>0, "l2"=>0.0, "c2"=>0.0, "rank"=>count,
        "principal_sine"=>sine, "union_rank"=>count)
    cluster = Dict("energy_minimum"=>0.0, "energy_diameter"=>0.0,
        "rank"=>count, "labelled_blocks"=>Any[block])
    Dict("energy_cluster_tolerance"=>1e-9, "label_tolerance"=>1e-8,
        "clusters"=>Any[cluster], "max_principal_sine"=>sine)
end

function synthetic_full_n6_sector_aggregate(tag::String)
    M = O5Phase1bFullN6
    sector = M.full_n6_sector_contract(tag)
    sha = repeat("a", 64)
    git_head = repeat("b", 40)
    cuda_uuid = "00000000-0000-0000-0000-000000000001"
    provenance = Dict("source_manifest_sha256"=>sha, "git_head"=>git_head,
        "git_branch"=>"codex/test", "git_status"=>Any[])
    refinement = Dict("energy_cluster_tolerance"=>1e-9, "l2_cluster_tolerance"=>1e-8,
        "clusters_resolved"=>0, "minimum_cluster_singular"=>1.0, "max_h_residual"=>0.0,
        "max_l2_residual"=>0.0, "max_c2_residual"=>0.0, "gram_operator_norm"=>0.0)
    projector = synthetic_full_n6_projector()
    children = Any[]
    sector_ordinal = findfirst(==(tag), M.FULL_N6_SECTOR_ORDER)
    for mode in M.FULL_N6_MODES, repeat_index in 1:3
        mode_ordinal = findfirst(==(mode), M.FULL_N6_MODES)
        ordinal = (sector_ordinal-1)*6 + (mode_ordinal-1)*3 + repeat_index
        invocation_uuid = "00000000-0000-0000-0001-$(lpad(string(ordinal),12,'0'))"
        started_utc=Dates.format(DateTime(2026,9,9)+Second(2*ordinal),dateformat"yyyy-mm-ddTHH:MM:SS")*"Z"
        ended_utc=Dates.format(DateTime(2026,9,9)+Second(2*ordinal+1),dateformat"yyyy-mm-ddTHH:MM:SS")*"Z"
        process = Dict("pid"=>10000+ordinal, "started_utc"=>started_utc,
            "ended_utc"=>ended_utc,
            "invocation_uuid"=>invocation_uuid, "cuda_uuid"=>cuda_uuid)
        child_leaf = "$mode-$repeat_index"
        evidence_hashes = Dict(kind=>sha for kind in M.FULL_N6_PAYLOAD_KINDS)
        binding = Dict("sector"=>tag, "mode"=>mode, "repeat_index"=>repeat_index,
            "invocation_uuid"=>invocation_uuid,
            "directory_relative_path"=>"$tag/$child_leaf",
            "component_relative_path"=>"$tag/$child_leaf/phase1b_full_n6_repeat_child.json",
            "component_sha256"=>sha, "receipt_relative_path"=>"$tag/$child_leaf/child_receipt.json",
            "receipt_sha256"=>sha, "process_identity"=>process,
            "evidence_sha256"=>evidence_hashes, "source_manifest_sha256"=>sha,
            "git_head"=>git_head, "git_branch"=>"codex/test", "git_status"=>Any[])
        published = 1
        binary(kind, count) = Dict("payload_kind"=>kind, "file_sha256"=>sha,
            "payload_sha256"=>sha, "identity_digest"=>sha, "byte_count"=>1,
            "count"=>count, "dimension"=>sector["dimension"])
        excluded = Dict("first_state"=>2, "last_state"=>sector["comparison_state_limit"],
            "rank"=>sector["comparison_state_limit"]-1, "energy_minimum"=>1.0,
            "energy_maximum"=>1.0, "reason"=>"cutoff-straddling-energy-cluster")
        cutoff_side = Dict("cutoff_action"=>"excluded-straddling-cluster",
            "published_state_count"=>published, "excluded_cutoff_cluster"=>excluded)
        raw_side = Dict("count"=>sector["solve_states"], "file_sha256"=>sha,
            "payload_sha256"=>sha, "identity_digest"=>sha,
            "max_h_residual"=>0.0, "gram_operator_norm"=>0.0)
        push!(children, Dict("sector"=>tag, "mode"=>mode, "repeat_index"=>repeat_index,
            "process_identity"=>process, "child_binding"=>binding,
            "cpu_binary"=>binary("cpu_published",published),
            "gpu_binary"=>binary("gpu_published",published),
            "cpu_oversolve"=>binary("cpu_oversolve",sector["solve_states"]),
            "gpu_oversolve"=>binary("gpu_oversolve",sector["solve_states"]),
            "raw_replay"=>Dict("cpu"=>deepcopy(raw_side), "gpu"=>deepcopy(raw_side)),
            "complete_prefix_replay"=>Dict("cpu"=>deepcopy(cutoff_side),
                "gpu"=>deepcopy(cutoff_side),
                "agreed_cutoff_action"=>"excluded-straddling-cluster",
                "agreed_published_state_count"=>published),
            "cpu_refinement"=>deepcopy(refinement), "gpu_refinement"=>deepcopy(refinement),
            "direct_eigenvalue_relative_error"=>0.0,
            "direct_projector"=>deepcopy(projector)))
    end
    comparisons = Any[]
    for j in 2:6, i in 1:j-1
        left, right = children[i], children[j]
        identity(child) = Dict("sector"=>child["sector"], "mode"=>child["mode"],
            "repeat_index"=>child["repeat_index"],
            "invocation_uuid"=>child["process_identity"]["invocation_uuid"])
        push!(comparisons, Dict("sector"=>tag,
            "kind"=>(left["mode"]==right["mode"] ? "within_mode" : "cross_mode"),
            "left"=>identity(left), "right"=>identity(right),
            "eigenvalue_spread"=>0.0, "labelled_projector"=>deepcopy(projector)))
    end
    Dict("schema_version"=>"phase1b-full-n6-repeat-sector-aggregate-v1",
        "status"=>"computed_unvalidated", "sector"=>tag, "backend_id"=>M.full_n6_backend_id,
        "namespace"=>M.full_n6_namespace, "contract_sha256"=>M.FULL_N6_CONTRACT_SHA256,
        "phase1_o5_contract_sha256"=>M.PHASE1_O5_CONTRACT_SHA256,
        "provenance"=>provenance, "input_identity"=>sector,
        "children"=>children, "repeat_comparisons"=>comparisons, "failures"=>Any[])
end

function synthetic_full_n6_top_aggregate()
    M = O5Phase1bFullN6
    sectors = Any[synthetic_full_n6_sector_aggregate(tag) for tag in M.FULL_N6_SECTOR_ORDER]
    children = Any[]
    comparisons = Any[]
    for sector in sectors
        append!(children, sector["children"])
        append!(comparisons, sector["repeat_comparisons"])
    end
    summary = Dict("sector_count"=>7, "child_count"=>42,
        "within_mode_comparison_count"=>42, "cross_mode_comparison_count"=>63,
        "comparison_count"=>105, "distinct_invocation_uuid_count"=>42,
        "cuda_uuid"=>children[1]["process_identity"]["cuda_uuid"])
    Dict("schema_version"=>"phase1b-full-n6-repeat-aggregate-v1",
        "status"=>"computed_unvalidated", "backend_id"=>M.full_n6_backend_id,
        "namespace"=>M.full_n6_namespace, "contract_sha256"=>M.FULL_N6_CONTRACT_SHA256,
        "phase1_o5_contract_sha256"=>M.PHASE1_O5_CONTRACT_SHA256,
        "provenance"=>deepcopy(sectors[1]["provenance"]),
        "input_identity"=>Any[s["input_identity"] for s in sectors],
        "sector_aggregates"=>sectors, "children"=>children,
        "repeat_comparisons"=>comparisons, "exact_set_summary"=>summary,
        "failures"=>Any[])
end

function synthetic_full_n6_final_run(root::String)
    M = O5Phase1bFullN6
    source_manifest = synthetic_full_n6_child()["environment"]["source_manifest"]
    source_path = joinpath(root, "launcher_source_manifest.json")
    M.C.write_json(source_path, source_manifest)
    source_sha = M.C.sha256_file(source_path)
    sectors = Any[synthetic_full_n6_sector_aggregate(tag) for tag in M.FULL_N6_SECTOR_ORDER]
    receipts = Any[]
    receipt_bindings = Any[]
    for sector in sectors
        sector["provenance"]["source_manifest_sha256"] = source_sha
        for child in sector["children"]
            binding = child["child_binding"]
            binding["source_manifest_sha256"] = source_sha
            child_leaf = "$(child["mode"])-$(child["repeat_index"])"
            child_dir = joinpath(root, child["sector"], child_leaf)
            mkpath(child_dir)
            component_path = joinpath(child_dir, "phase1b_full_n6_repeat_child.json")
            write(component_path, "{\"synthetic\":true}")
            binding["component_sha256"] = M.C.sha256_file(component_path)
            for kind in M.FULL_N6_PAYLOAD_KINDS
                evidence_path = joinpath(child_dir, M.FULL_N6_EVIDENCE_LEAVES[kind])
                write(evidence_path, "synthetic-$kind")
                digest = M.C.sha256_file(evidence_path)
                binding["evidence_sha256"][kind] = digest
                if kind == "cpu_published"
                    child["cpu_binary"]["file_sha256"] = digest
                elseif kind == "gpu_published"
                    child["gpu_binary"]["file_sha256"] = digest
                elseif kind == "cpu_raw"
                    child["raw_replay"]["cpu"]["file_sha256"] = digest
                elseif kind == "gpu_raw"
                    child["raw_replay"]["gpu"]["file_sha256"] = digest
                elseif kind == "cpu_oversolve"
                    child["cpu_oversolve"]["file_sha256"] = digest
                else
                    child["gpu_oversolve"]["file_sha256"] = digest
                end
            end
            stdout_path = joinpath(child_dir, "stdout.log")
            stderr_path = joinpath(child_dir, "stderr.log")
            write(stdout_path, "")
            write(stderr_path, "")
            process = child["process_identity"]
            sample = Dict("timestamp_utc"=>"2026-09-09T00:00:00Z",
                "device_uuid"=>process["cuda_uuid"], "device_name"=>"NVIDIA GeForce RTX 4070",
                "pid"=>process["pid"], "target_pid_present"=>true,
                "total_mib"=>8192.0, "used_mib"=>100.0, "utilization_percent"=>0.0)
            prelaunch = merge(copy(sample), Dict("pid"=>0, "target_pid_present"=>false))
            telemetry = Dict("schema_version"=>"phase1b-full-n6-external-gpu-telemetry-v1",
                "prelaunch_baseline"=>prelaunch, "baseline"=>copy(sample),
                "samples"=>Any[copy(sample),copy(sample)], "sample_count"=>2,
                "target_pid_sample_count"=>2, "peak_total_used_mib"=>100.0,
                "limit_mib"=>7372.8, "pass"=>true)
            telemetry_path = joinpath(child_dir, "external_gpu_telemetry.json")
            M.C.write_json(telemetry_path, telemetry)
            receipt = Dict("schema_version"=>"phase1b-full-n6-repeat-child-receipt-v1",
                "status"=>"computed_unvalidated", "sector"=>child["sector"],
                "mode"=>child["mode"], "repeat_index"=>child["repeat_index"],
                "invocation_uuid"=>process["invocation_uuid"], "exit_code"=>0,
                "component_relative_path"=>"phase1b_full_n6_repeat_child.json",
                "component_sha256"=>binding["component_sha256"],
                "component_schema"=>"phase1b-full-n6-repeat-child-v1",
                "component_status"=>"computed_unvalidated",
                "evidence_sha256"=>deepcopy(binding["evidence_sha256"]),
                "telemetry_relative_path"=>"external_gpu_telemetry.json",
                "telemetry_sha256"=>M.C.sha256_file(telemetry_path), "telemetry"=>telemetry,
                "contract_sha256"=>M.FULL_N6_CONTRACT_SHA256,
                "phase1_o5_contract_sha256"=>M.PHASE1_O5_CONTRACT_SHA256,
                "original_workspace_path"=>root, "effective_launch_workspace_path"=>root,
                "stdout_sha256"=>M.C.sha256_file(stdout_path),
                "stderr_sha256"=>M.C.sha256_file(stderr_path),
                "process_identity"=>process)
            receipt_path = joinpath(child_dir, "child_receipt.json")
            M.C.write_json(receipt_path, receipt)
            binding["receipt_sha256"] = M.C.sha256_file(receipt_path)
            push!(receipts, receipt)
            push!(receipt_bindings, Dict("sector"=>child["sector"], "mode"=>child["mode"],
                "repeat_index"=>child["repeat_index"],
                "relative_path"=>"$(child["sector"])/$child_leaf/child_receipt.json",
                "sha256"=>binding["receipt_sha256"]))
        end
    end
    sector_bindings = Any[]
    for sector in sectors
        M.validate_full_n6_sector_aggregate!(sector)
        sector_dir = joinpath(root, sector["sector"])
        stdout_path = joinpath(sector_dir, "sector_aggregate_stdout.log")
        stderr_path = joinpath(sector_dir, "sector_aggregate_stderr.log")
        write(stdout_path, "")
        write(stderr_path, "")
        aggregate_path = joinpath(sector_dir, "phase1b_full_n6_repeat_sector_aggregate.json")
        M.C.write_json(aggregate_path, sector)
        push!(sector_bindings, Dict("sector"=>sector["sector"],
            "relative_path"=>"$(sector["sector"])/phase1b_full_n6_repeat_sector_aggregate.json",
            "sha256"=>M.C.sha256_file(aggregate_path), "exit_code"=>0,
            "status"=>"computed_unvalidated",
            "schema_version"=>"phase1b-full-n6-repeat-sector-aggregate-v1",
            "stdout_relative_path"=>"$(sector["sector"])/sector_aggregate_stdout.log",
            "stdout_sha256"=>M.C.sha256_file(stdout_path),
            "stderr_relative_path"=>"$(sector["sector"])/sector_aggregate_stderr.log",
            "stderr_sha256"=>M.C.sha256_file(stderr_path)))
    end
    children = Any[]
    comparisons = Any[]
    for sector in sectors
        append!(children, sector["children"])
        append!(comparisons, sector["repeat_comparisons"])
    end
    summary = Dict("sector_count"=>7, "child_count"=>42,
        "within_mode_comparison_count"=>42, "cross_mode_comparison_count"=>63,
        "comparison_count"=>105, "distinct_invocation_uuid_count"=>42,
        "cuda_uuid"=>children[1]["process_identity"]["cuda_uuid"])
    top = Dict("schema_version"=>"phase1b-full-n6-repeat-aggregate-v1",
        "status"=>"computed_unvalidated", "backend_id"=>M.full_n6_backend_id,
        "namespace"=>M.full_n6_namespace, "contract_sha256"=>M.FULL_N6_CONTRACT_SHA256,
        "phase1_o5_contract_sha256"=>M.PHASE1_O5_CONTRACT_SHA256,
        "provenance"=>deepcopy(sectors[1]["provenance"]),
        "input_identity"=>Any[s["input_identity"] for s in sectors],
        "sector_aggregates"=>sectors, "children"=>children,
        "repeat_comparisons"=>comparisons, "exact_set_summary"=>summary, "failures"=>Any[])
    M.validate_full_n6_aggregate!(top)
    top_path = joinpath(root, "phase1b_full_n6_repeat_aggregate.json")
    top_stdout = joinpath(root, "aggregate_stdout.log")
    top_stderr = joinpath(root, "aggregate_stderr.log")
    write(top_stdout, "")
    write(top_stderr, "")
    M.C.write_json(top_path, top)
    top_binding = Dict("relative_path"=>"phase1b_full_n6_repeat_aggregate.json",
        "sha256"=>M.C.sha256_file(top_path), "exit_code"=>0,
        "status"=>"computed_unvalidated",
        "schema_version"=>"phase1b-full-n6-repeat-aggregate-v1",
        "stdout_relative_path"=>"aggregate_stdout.log",
        "stdout_sha256"=>M.C.sha256_file(top_stdout),
        "stderr_relative_path"=>"aggregate_stderr.log",
        "stderr_sha256"=>M.C.sha256_file(top_stderr))
    Dict("schema_version"=>"phase1b-full-n6-repeat-receipt-v1",
        "status"=>"computed_unvalidated", "diagnostic_dirty"=>false,
        "backend_id"=>M.full_n6_backend_id, "namespace"=>M.full_n6_namespace,
        "contract_sha256"=>M.FULL_N6_CONTRACT_SHA256,
        "phase1_o5_contract_sha256"=>M.PHASE1_O5_CONTRACT_SHA256,
        "git_head"=>repeat("b",40), "git_branch"=>"codex/test", "git_status"=>Any[],
        "original_workspace_path"=>root, "effective_launch_workspace_path"=>root,
        "source_manifest_relative_path"=>"launcher_source_manifest.json",
        "source_manifest_sha256"=>source_sha, "source_manifest"=>source_manifest,
        "children"=>receipts, "child_receipt_bindings"=>receipt_bindings,
        "sector_aggregate_bindings"=>sector_bindings, "aggregate_binding"=>top_binding)
end

function synthetic_full_n6_child()
    M = O5Phase1bFullN6
    tag, mode, repeat_index = "00p", "analytic", 1
    sector = M.full_n6_sector_contract(tag)
    sha = repeat("a", 64)
    cuda_uuid = "00000000-0000-0000-0000-000000000001"
    invocation_uuid = "00000000-0000-0000-0001-000000000001"
    process_identity = Dict("pid"=>12345, "started_utc"=>"2026-09-09T00:00:00Z",
        "ended_utc"=>"2026-09-09T00:00:01Z", "invocation_uuid"=>invocation_uuid, "cuda_uuid"=>cuda_uuid)
    repeat_identity = merge(Dict("sector"=>tag, "mode"=>mode, "repeat_index"=>repeat_index,
        "backend_id"=>M.full_n6_backend_id, "namespace"=>M.full_n6_namespace,
        "contract_sha256"=>M.FULL_N6_CONTRACT_SHA256,
        "phase1_o5_contract_sha256"=>M.PHASE1_O5_CONTRACT_SHA256), process_identity)
    source_manifest = Dict("schema_version"=>"phase1b-full-n6-source-manifest-v1",
        "entries"=>Any[Dict("label"=>label, "path"=>"C:\\frozen-source",
            "sha256"=>get(M.FULL_N6_IMMUTABLE_RUNTIME_LABELS, label, sha))
            for label in sort!(collect(M.FULL_N6_SOURCE_LABELS))])
    snapshot = Dict("total_bytes"=>8_000_000_000, "free_bytes"=>7_000_000_000,
        "pool_reserved_bytes"=>0, "pool_used_bytes"=>0, "allocator_status_sha256"=>sha,
        "julia_working_set_bytes"=>1_000_000, "julia_peak_working_set_bytes"=>2_000_000)
    environment = Dict("cuda_functional"=>true, "scalar_indexing_disabled"=>true,
        "cuda_uuid"=>cuda_uuid, "cuda_toolchain_stdio"=>M.FULL_N6_CUDA_STDIO_MODE,
        "process_identity"=>process_identity, "source_manifest"=>source_manifest,
        "versions"=>Dict("julia"=>"1.10.12", "FuzzifiED"=>"1.3.0", "CUDA"=>"5.11.3", "KrylovKit"=>"0.10.4"),
        "project_provenance"=>Dict("contract_sha256"=>M.FULL_N6_CONTRACT_SHA256,
            "phase1_o5_contract_sha256"=>M.PHASE1_O5_CONTRACT_SHA256,
            "source_manifest_sha256"=>sha, "git_head"=>repeat("b", 40), "git_branch"=>"codex/test",
            "git_status"=>Any[], "project_sha256"=>M.FULL_N6_IMMUTABLE_HASHES["Project.toml"],
            "manifest_sha256"=>M.FULL_N6_IMMUTABLE_HASHES["Manifest.toml"],
            "local_preferences_sha256"=>M.FULL_N6_IMMUTABLE_HASHES["LocalPreferences.toml"]),
        "in_process_memory"=>Dict("before"=>snapshot, "after"=>deepcopy(snapshot),
            "pinned_host_allocation_bytes"=>0))
    estimate = M._expected_full_n6_memory_estimate(sector)
    memory = Dict("estimate"=>estimate,
        "gate"=>M._full_n6_memory_gate(estimate["conservative_total_bytes"]; external_used_bytes=0))
    excluded = Dict("first_state"=>2, "last_state"=>48, "rank"=>47,
        "energy_minimum"=>1.0, "energy_maximum"=>1.0,
        "reason"=>"cutoff-straddling-energy-cluster")
    cutoff = Dict("comparison_state_limit"=>48, "published_state_count"=>1,
        "cutoff_action"=>"excluded-straddling-cluster", "excluded_cutoff_cluster"=>excluded,
        "energy_cluster_tolerance"=>1e-9)
    refinement = Dict("energy_cluster_tolerance"=>1e-9, "l2_cluster_tolerance"=>1e-8,
        "clusters_resolved"=>0, "minimum_cluster_singular"=>1.0, "max_h_residual"=>0.0,
        "max_l2_residual"=>0.0, "max_c2_residual"=>0.0, "gram_operator_norm"=>0.0)
    projector = synthetic_full_n6_projector()
    initialization = Dict("mode"=>mode, "seed"=>"test-seed", "seed_sha256"=>sha,
        "seed_role"=>"process_identity_only", "raw_payload_sha256"=>sha,
        "post_qr_payload_sha256"=>sha, "rank"=>8, "minimum_singular"=>1.0,
        "rank_tolerance"=>1e-12, "post_qr_gram_operator_norm"=>0.0)
    payload_sha = Dict(kind=>repeat(string(d),64) for (kind,d) in zip(M.FULL_N6_PAYLOAD_KINDS,('1','2','3','4','5','6')))
    evidence = Dict{String,Any}()
    for kind in M.FULL_N6_PAYLOAD_KINDS
        raw = endswith(kind, "_raw")
        published = endswith(kind, "_published")
        count = published ? 1 : 56
        identity = M.full_n6_binary_identity(payload_kind=kind,
            role=startswith(kind, "cpu_") ? "cpu" : "gpu", sector=tag, mode=mode,
            repeat_index=repeat_index, cuda_uuid=cuda_uuid, published_state_count=1)
        convergence = raw ? Dict("converged"=>56, "numiter"=>1, "numops"=>1,
            "normres"=>fill(0.0, 56), "residual_count"=>56,
            "residual_payload_sha256"=>sha) : nothing
        evidence[kind] = Dict("path"=>M.FULL_N6_EVIDENCE_LEAVES[kind],
            "file_sha256"=>sha, "byte_count"=>1, "payload_sha256"=>payload_sha[kind],
            "dimension"=>sector["dimension"], "count"=>count,
            "format"=>endswith(kind, "oversolve") ? "O5N6OS1" : "O5N6EV1",
            "format_version"=>1, "identity_digest"=>M.full_n6_identity_sha256(identity),
            "identity"=>identity, "convergence_info"=>convergence)
    end
    function solve(side)
        Dict("actual_returned_states"=>56,
            "convergence_info"=>Dict("converged"=>56, "numiter"=>1, "numops"=>1,
                "normres"=>fill(0.0, 56)),
            "cutoff"=>deepcopy(cutoff), "eigensolve_seconds"=>0.0,
            "operator_symmetric_exact"=>true, "issymmetric_api_keyword_unsupported"=>true,
            "published_prefix_payload_sha256"=>payload_sha[side*"_published"],
            "raw_payload_sha256"=>payload_sha[side*"_raw"],
            "oversolve_payload_sha256"=>payload_sha[side*"_oversolve"],
            "raw_h_residuals"=>fill(0.0, 56), "raw_max_h_residual"=>0.0,
            "raw_gram_operator_norm"=>0.0, "raw_gram_limit"=>1e-10,
            "refinement"=>deepcopy(refinement))
    end
    cpu_solve, gpu_solve = solve("cpu"), solve("gpu")
    gpu_solve["actual_eigenvalue_relative_error"] = 0.0
    gpu_solve["applied_gpu_residual_limit"] = 1e-8
    algorithm = Dict("algorithm"=>"BlockLanczos", "which"=>":SR",
        "symmetric_operator"=>true, "krylovdim"=>112, "maxiter"=>100, "tol"=>1e-8,
        "qr_tol"=>1e-12, "orthogonalizer"=>"ModifiedGramSchmidt2", "eager"=>false,
        "verbosity"=>0, "symmetry_assertion_sha256"=>sha)
    function artifact(side, solve_row)
        Dict("backend_id"=>M.full_n6_backend_id, "namespace"=>M.full_n6_namespace,
            "contract_sha256"=>M.FULL_N6_CONTRACT_SHA256,
            "phase1_o5_contract_sha256"=>M.PHASE1_O5_CONTRACT_SHA256,
            "sector"=>tag, "algorithm"=>deepcopy(algorithm), "block_size"=>8, "block_rank"=>8,
            "mode"=>mode, "repeat_index"=>repeat_index, "seed"=>initialization["seed"],
            "seed_sha256"=>sha, "seed_role"=>"process_identity_only",
            "initialization_algorithm"=>"analytic_formula_v2", "initial_raw_sha256"=>sha,
            "initial_post_qr_sha256"=>sha,
            "convergence"=>Dict("converged"=>56, "returned"=>56, "max_normres"=>0.0,
                "numiter"=>1, "numops"=>1),
            "requested_states"=>56, "comparison_state_limit"=>48, "published_state_count"=>1,
            "matrix_sha256"=>sector["hamiltonian_matrix_sha256"],
            "raw_payload_sha256"=>solve_row["raw_payload_sha256"],
            "oversolve_payload_sha256"=>solve_row["oversolve_payload_sha256"],
            "published_payload_sha256"=>solve_row["published_prefix_payload_sha256"],
            "device"=>side=="cpu" ? Dict("kind"=>"cpu") :
                Dict("ordinal"=>0, "name"=>"NVIDIA GeForce RTX 4070",
                    "runtime_version"=>"12.9", "cuda_uuid"=>cuda_uuid),
            "cuda_toolchain_stdio"=>M.FULL_N6_CUDA_STDIO_MODE, "cache_io"=>"prohibited")
    end
    row = Dict("block_size"=>8, "mode"=>mode, "status"=>"computed_unvalidated",
        "cpu_initialization"=>deepcopy(initialization), "gpu_initialization"=>deepcopy(initialization),
        "cpu"=>cpu_solve, "gpu"=>gpu_solve,
        "cpu_gpu_labelled_projector_comparison"=>projector,
        "artifact_identity"=>Dict("cpu"=>artifact("cpu",cpu_solve), "gpu"=>artifact("gpu",gpu_solve)),
        "cache_policy"=>"no cache reads or writes; receipt-only fail-closed evidence")
    Dict("schema_version"=>"phase1b-full-n6-repeat-child-v1",
        "status"=>"computed_unvalidated", "batch"=>"N6_00p_full_n6_repeat",
        "sector"=>tag, "mode"=>mode, "repeat_index"=>repeat_index,
        "backend_id"=>M.full_n6_backend_id, "namespace"=>M.full_n6_namespace,
        "environment"=>environment, "input_identity"=>sector, "memory_preflight"=>memory,
        "row"=>row, "repeat_identity"=>repeat_identity,
        "published_evidence"=>evidence, "failures"=>Any[])
end

@testset "Phase 1b full N=6 contract and evidence guards" begin
    @test require_full_n6_contract() == O5Phase1bFullN6.FULL_N6_CONTRACT_SHA256
    @test full_n6_namespace == phase1b_namespace * "/full-n6-repeats-v1"
    @test length(O5Phase1bFullN6.FULL_N6_IDENTITY_FIELDS) == 25
    @test isdefined(O5Phase1bFullN6, :aggregate_full_n6_sector)
    @test isdefined(O5Phase1bFullN6, :aggregate_full_n6_top)
    @test isdefined(O5Phase1bFullN6, :validate_full_n6_receipt!)
    git_head = repeat("b", 40)
    withenv("FULLN6_GIT_HEAD"=>git_head, "FULLN6_GIT_BRANCH"=>"codex/test",
            "FULLN6_GIT_CLEAN"=>"1") do
        provenance = O5Phase1bFullN6._aggregate_provenance(repeat("a", 64))
        @test provenance == Dict("source_manifest_sha256"=>repeat("a", 64),
            "git_head"=>git_head, "git_branch"=>"codex/test", "git_status"=>String[])
    end
    withenv("FULLN6_GIT_HEAD"=>nothing, "FULLN6_GIT_BRANCH"=>"codex/test",
            "FULLN6_GIT_CLEAN"=>"1") do
        @test_throws ErrorException O5Phase1bFullN6._aggregate_provenance(repeat("a", 64))
    end
    withenv("FULLN6_GIT_HEAD"=>git_head, "FULLN6_GIT_BRANCH"=>"codex/test",
            "FULLN6_GIT_CLEAN"=>"0") do
        @test_throws ErrorException O5Phase1bFullN6._aggregate_provenance(repeat("a", 64))
    end
    @test endswith(String(which(CUDA.run_and_collect, Tuple{Cmd}).file), "O5Phase1bFullN6.jl")
    source_hashes = O5Phase1bFullN6.full_n6_source_hashes()
    @test haskey(source_hashes, "cuda_compilation")
    @test source_hashes["cuda_compilation"]["sha256"] ==
        O5Phase1bFullN6.C.sha256_file(source_hashes["cuda_compilation"]["path"])
    successful_child = synthetic_full_n6_child()
    @test validate_full_n6_child!(successful_child) === successful_child
    malformed_time = deepcopy(successful_child)
    malformed_time["repeat_identity"]["started_utc"] = "not-a-time"
    @test_throws ErrorException validate_full_n6_child!(malformed_time)
    reversed_time = deepcopy(successful_child)
    reversed_time["repeat_identity"]["started_utc"] = "2026-09-09T00:00:02Z"
    @test_throws ErrorException validate_full_n6_child!(reversed_time)
    malformed_time = deepcopy(successful_child)
    malformed_time["repeat_identity"]["started_utc"] = "not-a-utc-timestamp"
    @test_throws ErrorException validate_full_n6_child!(malformed_time)
    reversed_time = deepcopy(successful_child)
    reversed_time["repeat_identity"]["started_utc"] = "2026-09-09T00:00:02Z"
    @test_throws ErrorException validate_full_n6_child!(reversed_time)
    failed_child = deepcopy(successful_child)
    failed_child["status"] = "failed"
    failed_child["environment"] = Dict{String,Any}()
    failed_child["input_identity"] = Dict{String,Any}()
    failed_child["memory_preflight"] = Dict{String,Any}()
    failed_child["row"] = nothing
    failed_child["published_evidence"] = Dict{String,Any}()
    failed_child["failures"] = Any["synthetic failure"]
    @test validate_full_n6_child!(failed_child) === failed_child
    failed_unknown = deepcopy(failed_child)
    failed_unknown["environment"]["forged_unknown_key"] = true
    @test_throws ErrorException validate_full_n6_child!(failed_unknown)
    generated_gate = O5Phase1bFullN6._full_n6_memory_gate(6; external_used_bytes=0)
    @test Set(keys(generated_gate)) == Set(("baseline_used_bytes", "baseline_used_gib",
        "estimated_bytes", "estimated_gib", "projected_total_used_bytes",
        "projected_total_used_gib", "limit_gib", "pass"))
    mismatched_payload = deepcopy(successful_child)
    mismatched_payload["published_evidence"]["cpu_raw"]["payload_sha256"] = repeat("f", 64)
    @test_throws ErrorException validate_full_n6_child!(mismatched_payload)
    forged_memory = deepcopy(successful_child)
    gate = forged_memory["memory_preflight"]["gate"]
    gate["projected_total_used_bytes"] = 8 * 2^30
    gate["projected_total_used_gib"] = 8.0
    gate["baseline_used_bytes"] = gate["projected_total_used_bytes"] - gate["estimated_bytes"]
    gate["baseline_used_gib"] = gate["baseline_used_bytes"] / Float64(2^30)
    gate["pass"] = true
    @test_throws ErrorException validate_full_n6_child!(forged_memory)
    forged_estimate = deepcopy(successful_child)
    estimate = forged_estimate["memory_preflight"]["estimate"]
    estimate["full_csc_bytes"] += 1
    estimate["conservative_total_bytes"] += 1
    estimate_gate = forged_estimate["memory_preflight"]["gate"]
    estimate_gate["estimated_bytes"] += 1
    estimate_gate["estimated_gib"] = estimate_gate["estimated_bytes"] / Float64(2^30)
    estimate_gate["projected_total_used_bytes"] += 1
    estimate_gate["projected_total_used_gib"] = estimate_gate["projected_total_used_bytes"] / Float64(2^30)
    @test_throws ErrorException validate_full_n6_child!(forged_estimate)
    empty_projector_child = deepcopy(successful_child)
    empty_projector_child["row"]["cpu_gpu_labelled_projector_comparison"]["clusters"] = Any[]
    @test_throws ErrorException validate_full_n6_child!(empty_projector_child)
    bad_block_sine = deepcopy(successful_child)
    bad_block_sine["row"]["cpu_gpu_labelled_projector_comparison"]["clusters"][1]["labelled_blocks"][1]["principal_sine"] = 2e-6
    @test_throws ErrorException validate_full_n6_child!(bad_block_sine)
    bad_union_rank = deepcopy(successful_child)
    bad_union_rank["row"]["cpu_gpu_labelled_projector_comparison"]["clusters"][1]["labelled_blocks"][1]["union_rank"] = 2
    @test_throws ErrorException validate_full_n6_child!(bad_union_rank)
    bad_cluster_rank = deepcopy(successful_child)
    bad_cluster_rank["row"]["cpu_gpu_labelled_projector_comparison"]["clusters"][1]["rank"] = 2
    @test_throws ErrorException validate_full_n6_child!(bad_cluster_rank)
    bad_max_sine = deepcopy(successful_child)
    bad_max_sine["row"]["cpu_gpu_labelled_projector_comparison"]["max_principal_sine"] = 1e-7
    @test_throws ErrorException validate_full_n6_child!(bad_max_sine)
    mutable_dependency = deepcopy(successful_child)
    project_entry = only(filter(e->e["label"]=="runtime:project",
        mutable_dependency["environment"]["source_manifest"]["entries"]))
    project_entry["sha256"] = repeat("f", 64)
    @test_throws ErrorException validate_full_n6_child!(mutable_dependency)
    sector_aggregate = synthetic_full_n6_sector_aggregate("00p")
    @test validate_full_n6_sector_aggregate!(sector_aggregate) === sector_aggregate
    overlapping_children = deepcopy(sector_aggregate)
    overlapping_children["children"][2]["process_identity"]["started_utc"] =
        overlapping_children["children"][1]["process_identity"]["started_utc"]
    overlapping_children["children"][2]["child_binding"]["process_identity"]["started_utc"] =
        overlapping_children["children"][2]["process_identity"]["started_utc"]
    @test_throws ErrorException validate_full_n6_sector_aggregate!(overlapping_children)
    bad_child_path = deepcopy(sector_aggregate)
    bad_child_path["children"][1]["child_binding"]["directory_relative_path"] = "00p/analytic-2"
    @test_throws ErrorException validate_full_n6_sector_aggregate!(bad_child_path)
    bad_child_head = deepcopy(sector_aggregate)
    bad_child_head["children"][1]["child_binding"]["git_head"] = repeat("c", 40)
    @test_throws ErrorException validate_full_n6_sector_aggregate!(bad_child_head)
    top_aggregate = synthetic_full_n6_top_aggregate()
    @test validate_full_n6_aggregate!(top_aggregate) === top_aggregate
    detached_top_child = deepcopy(top_aggregate)
    detached_top_child["children"][1] = deepcopy(detached_top_child["children"][1])
    detached_top_child["children"][1]["child_binding"]["receipt_sha256"] = repeat("c", 64)
    @test_throws ErrorException validate_full_n6_aggregate!(detached_top_child)
    detached_top_comparison = deepcopy(top_aggregate)
    detached_top_comparison["repeat_comparisons"][1] = deepcopy(detached_top_comparison["repeat_comparisons"][1])
    detached_top_comparison["repeat_comparisons"][1]["eigenvalue_spread"] = 1e-12
    @test_throws ErrorException validate_full_n6_aggregate!(detached_top_comparison)
    mktempdir() do run_root
        final_receipt = synthetic_full_n6_final_run(run_root)
        @test validate_full_n6_receipt!(final_receipt; run_root) === final_receipt
        sector_path = joinpath(run_root, "00p", "phase1b_full_n6_repeat_sector_aggregate.json")
        top_path = joinpath(run_root, "phase1b_full_n6_repeat_aggregate.json")
        sector_payload = parse_phase1b_json(read(sector_path, String))
        top_payload = parse_phase1b_json(read(top_path, String))
        replacement_sha = repeat("c", 64)
        sector_payload["children"][1]["child_binding"]["receipt_sha256"] = replacement_sha
        top_payload["sector_aggregates"][1]["children"][1]["child_binding"]["receipt_sha256"] = replacement_sha
        top_payload["children"][1]["child_binding"]["receipt_sha256"] = replacement_sha
        O5Phase1bFullN6.C.write_json(sector_path, sector_payload)
        O5Phase1bFullN6.C.write_json(top_path, top_payload)
        final_receipt["sector_aggregate_bindings"][1]["sha256"] = O5Phase1bFullN6.C.sha256_file(sector_path)
        final_receipt["aggregate_binding"]["sha256"] = O5Phase1bFullN6.C.sha256_file(top_path)
        @test_throws ErrorException validate_full_n6_receipt!(final_receipt; run_root)
    end
    mktempdir() do run_root
        final_receipt = synthetic_full_n6_final_run(run_root)
        final_receipt["status"] = "failed"
        child_receipt = final_receipt["children"][1]
        child_receipt["status"] = "failed"
        child_receipt["exit_code"] = 1
        child_receipt["component_status"] = "failed"
        empty!(child_receipt["evidence_sha256"])
        child_leaf = string(child_receipt["mode"], "-", child_receipt["repeat_index"])
        child_path = joinpath(run_root, child_receipt["sector"],
            child_leaf, "child_receipt.json")
        O5Phase1bFullN6.C.write_json(child_path, child_receipt)
        final_receipt["child_receipt_bindings"][1]["sha256"] = O5Phase1bFullN6.C.sha256_file(child_path)
        @test_throws ErrorException validate_full_n6_receipt!(final_receipt; run_root)
        bad_binding = deepcopy(final_receipt)
        bad_binding["child_receipt_bindings"][1]["relative_path"] = "00p/analytic-2/child_receipt.json"
        @test_throws ErrorException validate_full_n6_receipt!(bad_binding)
    end
    expected_counts = Dict(
        "00p" => (4450, 8772, 199928, 48, 56, 112),
        "00m" => (4322, 8772, 194828, 96, 104, 208),
        "10p" => (3221, 6442, 142349, 48, 56, 112),
        "10m" => (3221, 6442, 142349, 48, 56, 112),
        "20p" => (1658, 3235, 61056, 48, 56, 112),
        "20m" => (1577, 3235, 58175, 48, 56, 112),
        "11m" => (2676, 5352, 111244, 24, 32, 64),
    )
    for tag in O5Phase1bFullN6.FULL_N6_SECTOR_ORDER
        sector = full_n6_sector_contract(tag)
        @test (sector["dimension"], sector["configuration_count"], sector["matrix_nnz"],
            sector["comparison_state_limit"], sector["solve_states"], sector["krylovdim"]) == expected_counts[tag]
    end
    contract_text = read(full_n6_contract_path(), String)
    for (old, replacement) in (("\"eager\": false", "\"eager\": 0"),
            ("\"independent_process_repeats_per_mode\": 3", "\"independent_process_repeats_per_mode\": true"))
        mutated = tempname(); write(mutated, replace(contract_text, old => replacement))
        @test_throws ErrorException require_full_n6_contract(path=mutated)
    end

    retained = O5Phase1bFullN6.full_n6_complete_prefix([0.0, 1.0, 2.0, 3.0], 2)
    @test retained.cutoff_action == "retained-closed-boundary"
    @test retained.validated_state_count == 2
    excluded = O5Phase1bFullN6.full_n6_complete_prefix([0.0, 1.0, 1.0 + 1e-10, 2.0], 2)
    @test excluded.cutoff_action == "excluded-straddling-cluster"
    @test excluded.validated_state_count == 1
    @test excluded.excluded_cutoff_cluster["first_state"] == 2
    @test excluded.excluded_cutoff_cluster["last_state"] == 3
    @test_throws ErrorException O5Phase1bFullN6.full_n6_complete_prefix([0.0, 1.0, 1.0 + 1e-10], 2)

    cuda_uuid = "00000000-0000-0000-0000-000000000001"
    published_path = tempname()
    published_vectors = zeros(Float64, 4450, 1); published_vectors[1, 1] = 1.0
    published = write_full_n6_evidence(published_path, [1.0], published_vectors;
        payload_kind="cpu_published", role="cpu", sector="00p", mode="analytic", repeat_index=1,
        cuda_uuid, published_state_count=1)
    published_identity = full_n6_binary_identity(payload_kind="cpu_published", role="cpu", sector="00p",
        mode="analytic", repeat_index=1, cuda_uuid=cuda_uuid, published_state_count=1)
    published_reread = read_full_n6_evidence(published_path; expected_identity=published_identity,
        expected_file_sha256=published["file_sha256"])
    @test published_reread["payload_sha256"] == published["payload_sha256"]
    @test published["payload_sha256"] == O5Phase1bFullN6._ev_payload_sha([1.0], published_vectors, nothing)
    @test published_reread["identity_digest"] == full_n6_identity_sha256(published_identity)
    wrong_identity = full_n6_binary_identity(payload_kind="gpu_published", role="gpu", sector="00p",
        mode="analytic", repeat_index=1, cuda_uuid=cuda_uuid, published_state_count=1)
    @test_throws ErrorException read_full_n6_evidence(published_path; expected_identity=wrong_identity)
    @test_throws ErrorException read_published_evidence(published_path)
    open(published_path, "a") do io; write(io, UInt8(0)) end
    @test_throws ErrorException read_full_n6_evidence(published_path; expected_identity=published_identity)

    raw_path = tempname(); raw_count = 56
    raw_values = collect(Float64, 1:raw_count)
    raw_vectors = zeros(Float64, 4450, raw_count)
    residual_vectors = zeros(Float64, 4450, raw_count)
    for j in 1:raw_count
        raw_vectors[j, j] = 1.0
        residual_vectors[j, j] = 1e-9
    end
    convergence = Dict("converged"=>raw_count, "numiter"=>7, "numops"=>19,
        "normres"=>fill(1e-9, raw_count), "residual_vectors"=>residual_vectors)
    raw = write_full_n6_evidence(raw_path, raw_values, raw_vectors; payload_kind="cpu_raw", role="cpu",
        sector="00p", mode="analytic", repeat_index=1, cuda_uuid, published_state_count=1,
        convergence_info=convergence)
    raw_identity = full_n6_binary_identity(payload_kind="cpu_raw", role="cpu", sector="00p",
        mode="analytic", repeat_index=1, cuda_uuid=cuda_uuid, published_state_count=1)
    raw_reread = read_full_n6_evidence(raw_path; expected_identity=raw_identity,
        expected_file_sha256=raw["file_sha256"])
    @test raw["payload_sha256"] == O5Phase1bFullN6._ev_payload_sha(raw_values, raw_vectors,
        raw_reread["_convergence"])
    @test raw_reread["convergence_info"]["converged"] == raw_count
    @test raw_reread["convergence_info"]["residual_count"] == raw_count
    @test raw_reread["_convergence"]["residual_vectors"] == residual_vectors
    oversolve_path = tempname()
    oversolve = write_full_n6_oversolve(oversolve_path, raw_values; payload_kind="cpu_oversolve", role="cpu",
        sector="00p", mode="analytic", repeat_index=1, cuda_uuid, published_state_count=1)
    oversolve_identity = full_n6_binary_identity(payload_kind="cpu_oversolve", role="cpu", sector="00p",
        mode="analytic", repeat_index=1, cuda_uuid=cuda_uuid, published_state_count=1)
    @test read_full_n6_oversolve(oversolve_path; expected_identity=oversolve_identity,
        expected_file_sha256=oversolve["file_sha256"])["values"] == raw_values

    replay_h = Diagonal([1.0, 1.0, 2.0, 3.0])
    replay_l2 = [1.0 1.0 0.0 0.0; 1.0 1.0 0.0 0.0;
        0.0 0.0 2.0 0.0; 0.0 0.0 0.0 6.0]
    replay_c2 = zeros(4, 4)
    replay_raw_values = [1.0, 1.0, 2.0, 3.0]
    replay_raw_vectors = Matrix{Float64}(I, 4, 4)
    replay_published_values = copy(replay_raw_values[1:3])
    replay_published_vectors = copy(replay_raw_vectors[:, 1:3])
    replay_levels, replay_refinement = refine_eigensystem!(
        replay_published_values, replay_published_vectors, replay_h, replay_l2, replay_c2)
    replay_prefix = O5Phase1bFullN6.full_n6_complete_prefix(replay_raw_values, 3)
    replay_published = Dict("payload_sha256"=>O5Phase1bFullN6._ev_payload_sha(
        replay_published_values, replay_published_vectors, nothing))
    rebuilt_values, rebuilt_vectors, rebuilt_levels, rebuilt_refinement =
        O5Phase1bFullN6._replay_refined_prefix(
            Dict("values"=>replay_raw_values, "vectors"=>replay_raw_vectors),
            replay_published, replay_prefix, replay_h, replay_l2, replay_c2, "cpu")
    @test rebuilt_values == replay_published_values
    @test rebuilt_vectors == replay_published_vectors
    @test rebuilt_levels == replay_levels
    @test rebuilt_refinement == replay_refinement
    forged_published = Dict("payload_sha256"=>repeat("0", 64))
    forged_published_error = try
        O5Phase1bFullN6._replay_refined_prefix(
            Dict("values"=>replay_raw_values, "vectors"=>replay_raw_vectors),
            forged_published, replay_prefix, replay_h, replay_l2, replay_c2, "cpu")
        nothing
    catch err
        err
    end
    @test forged_published_error isa ErrorException
    @test forged_published_error isa ErrorException &&
        occursin("does not reproduce the published binary payload", sprint(showerror, forged_published_error))
    forged_raw_vectors = copy(replay_raw_vectors); forged_raw_vectors[:, 3] .*= -1
    forged_raw_error = try
        O5Phase1bFullN6._replay_refined_prefix(
            Dict("values"=>replay_raw_values, "vectors"=>forged_raw_vectors),
            replay_published, replay_prefix, replay_h, replay_l2, replay_c2, "cpu")
        nothing
    catch err
        err
    end
    @test forged_raw_error isa ErrorException
    @test forged_raw_error isa ErrorException &&
        occursin("does not reproduce the published binary payload", sprint(showerror, forged_raw_error))

    legacy_path = tempname()
    write_published_evidence(legacy_path, [1.0, 2.0], Matrix{Float64}(I, 3, 2); mode="analytic", repeat_index=1)
    @test_throws ErrorException read_full_n6_evidence(legacy_path; expected_identity=published_identity)

    six = Any[]
    for mode in ("analytic", "default_like"), repeat_index in 1:3
        uuid = "00000000-0000-0000-0001-$(lpad(string((mode == "analytic" ? 0 : 3) + repeat_index), 12, '0'))"
        push!(six, Dict("sector"=>"00p", "mode"=>mode, "repeat_index"=>repeat_index,
            "process_identity"=>Dict("invocation_uuid"=>uuid),
            "complete_prefix_replay"=>Dict("agreed_published_state_count"=>1)))
    end
    @test validate_full_n6_exact_children!(six; sector="00p") == 6
    duplicate = deepcopy(six); duplicate[6]["mode"] = "analytic"
    @test_throws ErrorException validate_full_n6_exact_children!(duplicate; sector="00p")
    all_children = Any[Dict("sector"=>tag, "mode"=>mode, "repeat_index"=>repeat_index)
        for tag in O5Phase1bFullN6.FULL_N6_SECTOR_ORDER for mode in ("analytic", "default_like") for repeat_index in 1:3]
    @test validate_full_n6_exact_children!(all_children) == 42
    missing = copy(all_children); pop!(missing)
    @test_throws ErrorException validate_full_n6_exact_children!(missing)

    comparison_projector = synthetic_full_n6_projector()
    comparisons = Any[]
    for j in 2:6, i in 1:j-1
        left, right = six[i], six[j]
        push!(comparisons, Dict("sector"=>"00p", "kind"=>(left["mode"] == right["mode"] ? "within_mode" : "cross_mode"),
            "left"=>Dict("sector"=>left["sector"], "mode"=>left["mode"], "repeat_index"=>left["repeat_index"],
                "invocation_uuid"=>left["process_identity"]["invocation_uuid"]),
            "right"=>Dict("sector"=>right["sector"], "mode"=>right["mode"], "repeat_index"=>right["repeat_index"],
                "invocation_uuid"=>right["process_identity"]["invocation_uuid"]),
            "eigenvalue_spread"=>0.0, "labelled_projector"=>deepcopy(comparison_projector)))
    end
    @test validate_full_n6_comparisons!(comparisons, six; sector="00p") == 15
    reversed = deepcopy(comparisons); reversed[1]["left"], reversed[1]["right"] = reversed[1]["right"], reversed[1]["left"]
    @test_throws ErrorException validate_full_n6_comparisons!(reversed, six; sector="00p")
    cross_sector = deepcopy(comparisons); cross_sector[1]["right"]["sector"] = "00m"
    @test_throws ErrorException validate_full_n6_comparisons!(cross_sector, six; sector="00p")
    self_pair = deepcopy(comparisons); self_pair[1]["right"] = deepcopy(self_pair[1]["left"])
    @test_throws ErrorException validate_full_n6_comparisons!(self_pair, six; sector="00p")

    sample = Dict("timestamp_utc"=>"2026-09-08T00:00:00Z", "device_uuid"=>cuda_uuid,
        "device_name"=>"NVIDIA GeForce RTX 4070", "pid"=>12345, "target_pid_present"=>false,
        "total_mib"=>8192.0, "used_mib"=>100.0, "utilization_percent"=>0.0)
    telemetry = Dict("schema_version"=>"phase1b-full-n6-external-gpu-telemetry-v1",
        "prelaunch_baseline"=>merge(copy(sample), Dict("pid"=>0)), "baseline"=>copy(sample),
        "samples"=>Any[copy(sample), copy(sample)], "sample_count"=>2, "target_pid_sample_count"=>0,
        "peak_total_used_mib"=>100.0, "limit_mib"=>7372.8, "pass"=>false)
    failed_receipt = Dict("schema_version"=>"phase1b-full-n6-repeat-child-receipt-v1", "status"=>"failed",
        "sector"=>"00p", "mode"=>"analytic", "repeat_index"=>1, "invocation_uuid"=>"00000000-0000-0000-0001-000000000001",
        "exit_code"=>1, "component_relative_path"=>"phase1b_full_n6_repeat_child.json", "component_sha256"=>"",
        "component_schema"=>"missing", "component_status"=>"missing", "evidence_sha256"=>Dict(),
        "telemetry_relative_path"=>"external_gpu_telemetry.json", "telemetry_sha256"=>repeat("a", 64),
        "telemetry"=>telemetry, "contract_sha256"=>O5Phase1bFullN6.FULL_N6_CONTRACT_SHA256,
        "phase1_o5_contract_sha256"=>O5Phase1bFullN6.PHASE1_O5_CONTRACT_SHA256,
        "original_workspace_path"=>"C:\\original", "effective_launch_workspace_path"=>"C:\\effective",
        "stdout_sha256"=>repeat("b", 64), "stderr_sha256"=>repeat("c", 64),
        "process_identity"=>Dict("pid"=>12345, "started_utc"=>"2026-09-08T00:00:00Z", "ended_utc"=>"2026-09-08T00:00:01Z",
            "invocation_uuid"=>"00000000-0000-0000-0001-000000000001", "cuda_uuid"=>cuda_uuid))
    @test validate_full_n6_child_receipt!(failed_receipt) === failed_receipt
    bad_receipt = deepcopy(failed_receipt); bad_receipt["repeat_index"] = true
    @test_throws ErrorException validate_full_n6_child_receipt!(bad_receipt)
    unknown_receipt = deepcopy(failed_receipt); unknown_receipt["unknown"] = 1
    @test_throws ErrorException validate_full_n6_child_receipt!(unknown_receipt)
    malformed_receipt_time = deepcopy(failed_receipt)
    malformed_receipt_time["process_identity"]["started_utc"] = "2026-99-99T00:00:00Z"
    @test_throws ErrorException validate_full_n6_child_receipt!(malformed_receipt_time)
    reversed_receipt_time = deepcopy(failed_receipt)
    reversed_receipt_time["process_identity"]["started_utc"] = "2026-09-08T00:00:02Z"
    @test_throws ErrorException validate_full_n6_child_receipt!(reversed_receipt_time)

    successful_receipt_schema_fixture = deepcopy(failed_receipt)
    successful_receipt_schema_fixture["status"] = "computed_unvalidated"
    successful_receipt_schema_fixture["exit_code"] = 0
    successful_receipt_schema_fixture["component_sha256"] = repeat("d", 64)
    successful_receipt_schema_fixture["component_schema"] = "phase1b-full-n6-repeat-child-v1"
    successful_receipt_schema_fixture["component_status"] = "computed_unvalidated"
    successful_receipt_schema_fixture["evidence_sha256"] = Dict(kind=>repeat(string(digit), 64)
        for (kind, digit) in zip(O5Phase1bFullN6.FULL_N6_PAYLOAD_KINDS, ('1','2','3','4','5','6')))
    successful_receipt_schema_fixture["telemetry"]["pass"] = true
    successful_receipt_schema_fixture["telemetry"]["target_pid_sample_count"] = 2
    for telemetry_sample in successful_receipt_schema_fixture["telemetry"]["samples"]
        telemetry_sample["target_pid_present"] = true
    end
    wrapper_failed_receipt_schema_fixture = deepcopy(successful_receipt_schema_fixture)
    wrapper_failed_receipt_schema_fixture["status"] = "failed"
    wrapper_failed_receipt_schema_fixture["exit_code"] = 1
    @test validate_full_n6_child_receipt!(wrapper_failed_receipt_schema_fixture) ===
        wrapper_failed_receipt_schema_fixture
    forged_failed_receipt_schema_fixture = deepcopy(successful_receipt_schema_fixture)
    forged_failed_receipt_schema_fixture["status"] = "failed"
    @test_throws ErrorException validate_full_n6_child_receipt!(forged_failed_receipt_schema_fixture)
    powershell = Sys.which("pwsh")
    @test powershell !== nothing
    if powershell !== nothing
        schema_path = joinpath(@__DIR__, "..", "schemas", "phase1b_full_n6_repeat_child_receipt.schema.json")
        failed_path, successful_path, wrapper_failed_path = tempname(), tempname(), tempname()
        invalid_path, forged_failed_path = tempname(), tempname()
        try
            O5Phase1bFullN6.C.write_json(failed_path, failed_receipt)
            O5Phase1bFullN6.C.write_json(successful_path, successful_receipt_schema_fixture)
            O5Phase1bFullN6.C.write_json(wrapper_failed_path, wrapper_failed_receipt_schema_fixture)
            invalid_receipt_schema_fixture = deepcopy(successful_receipt_schema_fixture)
            invalid_receipt_schema_fixture["component_sha256"] = ""
            O5Phase1bFullN6.C.write_json(invalid_path, invalid_receipt_schema_fixture)
            O5Phase1bFullN6.C.write_json(forged_failed_path, forged_failed_receipt_schema_fixture)
            schema_check = raw"""
            $schema = [string]$args[0]
            foreach($path in $args[1..3]) {
              $json = [IO.File]::ReadAllText([string]$path)
              $valid = $json | Test-Json -SchemaFile $schema -ErrorAction Stop
              if(-not $valid) { exit 1 }
            }
            foreach($path in $args[4..5]) {
              $invalidJson = [IO.File]::ReadAllText([string]$path)
              if($invalidJson | Test-Json -SchemaFile $schema -ErrorAction SilentlyContinue) { exit 2 }
            }
            """
            command = `$powershell -NoProfile -NonInteractive -CommandWithArgs $schema_check $schema_path $failed_path $successful_path $wrapper_failed_path $invalid_path $forged_failed_path`
            @test success(run(ignorestatus(command)))
        finally
            rm(failed_path; force=true)
            rm(successful_path; force=true)
            rm(wrapper_failed_path; force=true)
            rm(invalid_path; force=true)
            rm(forged_failed_path; force=true)
        end
    end

    runner = read(joinpath(@__DIR__, "..", "scripts", "run_phase1b_full_n6_repeats.ps1"), String)
    @test occursin("FULLN6_JULIA_EXE", runner)
    @test !occursin("fuzzy sphere技术学习", runner)
    @test occursin("Start-Process", runner)
    @test occursin("UTF8Encoding(\$false", runner)
    @test occursin("ConvertFrom-Json -DateKind String", runner)
    @test !occursin(r"Set-Content.+Encoding utf8", runner)
    @test occursin("FULLN6_FINAL_RECEIPT_VALIDATE", runner)
    @test occursin("'FULLN6_FINAL_RECEIPT_VALIDATE','FULLN6_SOURCE_MANIFEST_OUTPUT'", runner)
    @test occursin("Remove-Item -LiteralPath ('Env:'+\$name)", runner)
    @test occursin("'FULLN6_GIT_HEAD','FULLN6_GIT_BRANCH','FULLN6_GIT_CLEAN'", runner)
    @test first(findfirst("\$env:FULLN6_GIT_HEAD=\$head", runner)) <
        first(findfirst("\$cudaStdioSmoke=", runner))
    @test occursin("function Invoke-GitLines", runner)
    @test occursin("if(\$LASTEXITCODE -ne 0)", runner)
    @test !occursin("git_status=@(& git", runner)
    @test occursin("git_status=@()", runner)
    @test occursin("Assert-JsonSchema", runner)
    @test occursin("smoke_phase1b_full_n6_cuda_stdio.jl", runner)
    smoke = read(joinpath(@__DIR__, "..", "scripts", "smoke_phase1b_full_n6_cuda_stdio.jl"), String)
    for needle in ("run_and_collect", "CuSparseMatrixCSC", "BlockLanczos", "_aggregate_provenance")
        @test occursin(needle, smoke)
    end
    @test occursin("stdin=devnull", read(joinpath(@__DIR__, "..", "scripts", "O5Phase1bFullN6.jl"), String))
    @test O5Phase1bFullN6.FULL_N6_CUDA_STDIO_MODE == "file_redirect_stdin_devnull_no_pipe_v2"
    @test occursin("foreach(\$sector in \$Sectors)", runner)
    @test occursin("foreach(\$mode in \$Modes)", runner)
    @test occursin("foreach(\$repeat in 1..3)", runner)
    for schema in readdir(joinpath(@__DIR__, "..", "schemas"); join=true)
        startswith(basename(schema), "phase1b_full_n6_") || continue
        parsed = parse_phase1b_json(read(schema, String))
        @test parsed["additionalProperties"] === false
    end
    receipt_schema = parse_phase1b_json(read(joinpath(@__DIR__, "..", "schemas",
        "phase1b_full_n6_repeat_child_receipt.schema.json"), String))
    @test !haskey(receipt_schema, "allOf")
    @test length(receipt_schema["oneOf"]) == 5
end

@testset "Phase 1 frozen-contract guards" begin
    good = repeat("a", 64)
    @test_throws ErrorException require_contract(path=tempname(), expected_sha256=good)
    contract_copy = tempname()
    write(contract_copy, "{\"scope_id\": \"o5-vector-highest-weight-v1\"}")
    @test_throws ErrorException require_contract(path=contract_copy, expected_sha256=good)
    @test_throws ErrorException validate_solver_request(requested=2, solver_states=2, dim=10, ncv=3, active_basis_sha256=good)
    @test_throws ErrorException validate_solver_request(requested=2, solver_states=3, dim=10, ncv=5, active_basis_sha256="missing")
    @test_throws ErrorException finite_eigensystem!([NaN], zeros(1,1))
    @test_throws ErrorException complete_prefix([0.0, 1e-10, 1.0], 1)
    prefix = complete_prefix([0.0, 1e-10, 1.0], 2)
    @test prefix.indices == [1, 2]
    straddled = complete_prefix([0.0, 1.0, 1.0 + 1e-10, 2.0], 2)
    @test straddled.indices == [1]
    @test straddled.cutoff_action == "excluded-straddling-cluster"
    basis = (structure_sha256=good, basis_dimension=10, configuration_count=20)
    common = (N=6, sector="00p", basis=basis, term_sha=good, matrix_sha=good, requested=2, solver_states=3, returned=3, published=2, ncv=5)
    @test_throws UndefKeywordError cache_identity(; backend_id=cpu_backend_id, namespace="phase1/o5-vector-highest-weight-v1/cpu", seed_identity="test-cpu", common...)
    @test_throws ErrorException cache_identity(; backend_id=cpu_backend_id, namespace="phase1/o5-vector-highest-weight-v1/cpu", seed_identity="test-cpu", payload_sha256="pending", common...)
    cpu = cache_identity(; backend_id=cpu_backend_id, namespace="phase1/o5-vector-highest-weight-v1/cpu", seed_identity="test-cpu", payload_sha256=good, common...)
    gpu = cache_identity(; backend_id=gpu_backend_id, namespace="phase1/o5-vector-highest-weight-v1/gpu", seed_identity="test-gpu", payload_sha256=good, common...)
    @test reject_collision(cpu, gpu)
    colliding = copy(gpu); colliding["backend_id"] = cpu["backend_id"]
    @test_throws ErrorException reject_collision(cpu, colliding)
    @test_throws ErrorException phase1_memory_gate(floor(Int, 7.21 * 2.0^30))
end

@testset "Phase 1 physical OpMat observable refinement" begin
    model = build_o5_sector(4, first(COARSE_SECTORS))
    exact = eigen(Symmetric(Matrix(SparseMatrixCSC(model.hmat))))
    levels, diagnostics = refine_eigensystem!(Vector{Float64}(exact.values), Matrix{Float64}(exact.vectors),
        model.hmat, model.l2mat, model.c2mat)
    @test length(levels) == model.basis.dim
    @test diagnostics["max_h_residual"] <= 1e-10
    @test diagnostics["max_l2_residual"] <= 1e-8
    @test diagnostics["max_c2_residual"] <= 1e-8
    @test diagnostics["gram_operator_norm"] <= 1e-10
end

@testset "Phase 1 repeated labelled-block projectors" begin
    H = Diagonal([1.0, 1.0, 2.0]); L2 = Diagonal([0.0, 0.0, 2.0]); C2 = Diagonal([2.0, 2.0, 0.0])
    values_a, states_a = [1.0, 1.0, 2.0], Matrix{Float64}(I,3,3)
    rotation = [0.0 -1.0; 1.0 0.0]
    values_b, states_b = copy(values_a), copy(states_a); states_b[:,1:2] = states_b[:,1:2] * rotation
    levels_a, diag_a = refine_eigensystem!(values_a,states_a,H,L2,C2)
    levels_b, diag_b = refine_eigensystem!(values_b,states_b,H,L2,C2)
    report = labelled_projector_comparison(levels_a,levels_b)
    @test report["max_principal_sine"] <= 1e-12
    @test report["clusters"][1]["labelled_blocks"][1]["rank"] == 2
    @test diag_a["gram_operator_norm"] <= 1e-12 && diag_b["gram_operator_norm"] <= 1e-12
    @test payload_sha256(values_a,states_a) == payload_sha256(values_a,states_a)
end
