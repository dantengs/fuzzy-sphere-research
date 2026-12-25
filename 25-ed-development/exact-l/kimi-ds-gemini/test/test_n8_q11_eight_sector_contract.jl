using Test

const REPO_ROOT = normpath(joinpath(@__DIR__, ".."))
const EXPORTER = read(joinpath(REPO_ROOT, "experiments", "legacy_n8_q11_export.jl"), String)
const RUNNER = read(joinpath(REPO_ROOT, "experiments", "n8_q11_global_regression.jl"), String)
const WRAPPER = read(joinpath(REPO_ROOT, "cluster_n8", "n8_q11_two_stage.sbatch"), String)
const CODE_WRAPPER = read(joinpath(REPO_ROOT, "cluster", "code_regression.sbatch"), String)
const RAW240_WRAPPER = read(joinpath(REPO_ROOT, "cluster_n8", "n8_q00_raw240.sbatch"), String)
const ATLAS_WRAPPER = read(joinpath(REPO_ROOT, "cluster_n8", "n8_q00_atlas.sbatch"), String)
const DOC = read(joinpath(REPO_ROOT, "docs", "n8-q11-cluster-example-submit.md"), String)
const RAW240_RUNNER = read(joinpath(REPO_ROOT, "experiments", "n8_legacy_regression.jl"), String)
const ATLAS_RUNNER = read(joinpath(REPO_ROOT, "experiments", "n8_atlas_regression.jl"), String)
const PIPELINE = read(joinpath(REPO_ROOT, "experiments", "n8_pipeline.jl"), String)
const ACCEPTANCE = read(joinpath(REPO_ROOT, "experiments", "n8_acceptance.jl"), String)
const MEMORY_MODEL = read(joinpath(REPO_ROOT, "models", "SO5DQCP", "src", "admission.jl"), String)
const Q00_DOC = read(joinpath(REPO_ROOT, "docs", "n8-q00-cluster-example-submit.md"), String)
const CODE_DOC = read(joinpath(REPO_ROOT, "docs", "cluster-code-regression-submit.md"), String)

const EXPECTED_SECTOR_NAMES = (
    "P+_X+_Ry+", "P+_X+_Ry-", "P+_X-_Ry+", "P+_X-_Ry-",
    "P-_X+_Ry+", "P-_X+_Ry-", "P-_X-_Ry+", "P-_X-_Ry-",
)

function contract_positions(source::String)
    positions = Int[]
    for name in EXPECTED_SECTOR_NAMES
        location = findfirst("name=\"$name\"", source)
        push!(positions, location === nothing ? 0 : first(location))
    end
    positions
end

function deployment_output_guard_positions(source::String)
    markers = (
        "OUTPUT_BASE_CANDIDATE=\"\$(realpath -m -- \"\$3\")\"",
        "if path_is_within \"\$OUTPUT_BASE_CANDIDATE\" \"\$DEPLOY\"; then",
        "mkdir -p -- \"\$OUTPUT_BASE_CANDIDATE\"",
        "OUTPUT_BASE=\"\$(realpath -e -- \"\$OUTPUT_BASE_CANDIDATE\")\"",
        "if path_is_within \"\$OUTPUT_BASE\" \"\$DEPLOY\"; then",
        "RUN_DIR=\"\$OUTPUT_BASE/",
        "if path_is_within \"\$RUN_DIR\" \"\$DEPLOY\"; then",
        "mkdir -- \"\$RUN_DIR\"",
        "exec > >(tee -a \"\$RUN_DIR/job.log\")",
    )
    positions = Int[]
    for marker in markers
        location = findfirst(marker, source)
        push!(positions, location === nothing ? 0 : first(location))
    end
    positions
end

function first_triple_quoted_docstring(source::String)
    opening = findfirst("\"\"\"", source)
    opening === nothing && return ""
    body_start = nextind(source, last(opening))
    closing = findnext("\"\"\"", source, body_start)
    closing === nothing && return ""
    String(source[body_start:prevind(source, first(closing))])
end

function has_unescaped_dollar_interpolation(source::String)
    bytes = codeunits(source)
    for index in eachindex(bytes)
        bytes[index] == 0x24 || continue
        index < lastindex(bytes) || continue
        next_byte = bytes[index + 1]
        is_interpolation_start = next_byte == 0x28 || next_byte == 0x5f ||
            0x41 <= next_byte <= 0x5a || 0x61 <= next_byte <= 0x7a
        is_interpolation_start || continue

        preceding_backslashes = 0
        cursor = index - 1
        while cursor >= firstindex(bytes) && bytes[cursor] == 0x5c
            preceding_backslashes += 1
            cursor -= 1
        end
        iseven(preceding_backslashes) && return true
    end
    return false
end

@testset "N=8 q11 eight-sector static contract" begin
    @test count(line -> occursin(r"^\s*\(index=", line), split(EXPORTER, '\n')) == 8
    @test count(line -> occursin(r"^\s*\(index=", line), split(RUNNER, '\n')) == 8
    @test all(position -> position > 0, contract_positions(EXPORTER))
    @test all(position -> position > 0, contract_positions(RUNNER))
    @test issorted(contract_positions(EXPORTER))
    @test issorted(contract_positions(RUNNER))
    @test all(name -> occursin("name=\"$name\"", EXPORTER) && occursin("name=\"$name\"", RUNNER),
        EXPECTED_SECTOR_NAMES)

    @test occursin("f0304316f710da8f5462747f9ff4df056d1e19a9e3604bac3d2c6d1b5e0e4038", EXPORTER)
    @test occursin("f0304316f710da8f5462747f9ff4df056d1e19a9e3604bac3d2c6d1b5e0e4038", RUNNER)
    @test occursin("const SECTOR_CONTRACT_RELATIVE_PATH = joinpath(\"dqcp_analysis\", \"so5_dqcp_ope_block.jl\")",
        EXPORTER)
    @test occursin("const SOURCE_RELATIVE_PATH = joinpath(\"dqcp_k_projection\", \"dqcp_k_projection.jl\")",
        EXPORTER)
    @test occursin("const EXPECTED_SOURCE_SHA256 = \"93b82e44e3535d79b84d499df170dbf30f9bb0fe889f8d07afd970ea4256eecf\"",
        EXPORTER)
    @test occursin("f0304316f710da8f5462747f9ff4df056d1e19a9e3604bac3d2c6d1b5e0e4038", DOC)
    @test occursin("d8c84d0b9d5523ef0edcbd2ba526275a6858d93ea29fbb96c380dc0d3f691a9f", EXPORTER)
    @test occursin("d8c84d0b9d5523ef0edcbd2ba526275a6858d93ea29fbb96c380dc0d3f691a9f", RUNNER)
    @test occursin("const SECTOR_HELPER_RELATIVE_PATH = joinpath(\"dqcp_analysis\", \"so5_dqcp_ope.jl\")",
        EXPORTER)
    @test occursin("joinpath(\"dqcp_analysis\", \"so5_dqcp_ope.jl\")", RUNNER)
    @test occursin("d8c84d0b9d5523ef0edcbd2ba526275a6858d93ea29fbb96c380dc0d3f691a9f", DOC)
    @test occursin("legacy-n8-q11-export/v6", EXPORTER)
    @test occursin("legacy-n8-q11-export/v6", RUNNER)
    @test occursin("LegacyDQCP.FuzzifiED.Basis", EXPORTER)
    @test occursin("LegacyDQCP.diagonalize_sector", EXPORTER)
    @test occursin("minimum_states_per_sector=40", EXPORTER)
    @test occursin("basis_dimension=258_638", EXPORTER)
    @test occursin("basis_dimension=261_498", EXPORTER)
    @test occursin("N8_Q11_REQUIRED_BRANCHES = 132", RUNNER)
    @test occursin("N8_Q11_MINIMUM_STATES_PER_SECTOR = 40", RUNNER)
    @test occursin("N8_Q11_MINIMUM_REFERENCE_ROWS = 8 * N8_Q11_MINIMUM_STATES_PER_SECTOR", RUNNER)
    @test occursin("q11_parse_export_rows(csv_path, manifest)", RUNNER)
    @test occursin("cluster_stop(energies, reference_count", RUNNER)
    @test occursin("target_states=length(references[spec.name])", RUNNER)
    @test occursin("boundary_gap_after_published", RUNNER)
    @test occursin("sector_count=length(Q11_SECTOR_CONTRACT)", EXPORTER)
    @test occursin("gram_max_abs_deviation", EXPORTER)
    @test occursin("norm_max_abs_deviation", EXPORTER)
    @test occursin("sector_index,sector,sector_tag,P,X,Ry,index,basis_dimension", EXPORTER)

    @test occursin("energy_clusters(old_ordered", RUNNER)
    @test occursin("ell_c2_labels_match", RUNNER)
    @test occursin("multiplicity_match", RUNNER)
    @test occursin("reference_window_verified && boundary_cluster_size >= 1", RUNNER)
    @test occursin("overall_n8_physical_comparison_status\" => \"not_passed\"", RUNNER)
    @test occursin("l2_action_witness_status\" => \"not_measured\"", RUNNER)
    @test occursin("full_physical_acceptance_status\" => \"blocked_missing_independent_L2_action_witness\"", RUNNER)
    @test occursin("q11_exact_L_k_ope_requests_required\" => 4", RUNNER)
    @test occursin("q11_global_sectors_required\" => 8", RUNNER)
    @test occursin("recomputed_from_frozen_pre_kimi_projection_source", RUNNER)
    @test occursin("summary[\"q11_energy_label_gate_status\"] == \"passed\" ? 0 : 1", RUNNER)

    @test occursin("#SBATCH --partition=long", WRAPPER)
    @test occursin("#SBATCH --cpus-per-task=8", WRAPPER)
    @test occursin("#SBATCH --mem=128G", WRAPPER)
    @test occursin("#SBATCH --time=2-00:00:00", WRAPPER)
    @test occursin("[[ \"\$CORES\" -eq 8 ]] || die", WRAPPER)
    @test occursin("export N8_INITIAL_NEV=42 N8_MAX_STATES=160", WRAPPER)
    @test occursin("export N8_SOLVER_TOL=1e-8 N8_SOLVER_ATOL=1e-7 N8_SOLVER_MAXITER=1200", WRAPPER)
    @test occursin("initial_nev_per_exact_L", RUNNER)
    @test occursin("/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/pre_kimi_q11_snapshot_20260920", WRAPPER)
    @test occursin("/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/project", DOC)
    @test occursin("/nfs/work/researcher/fuzzy_sphere_cpu_refactor_20260914/baselines/pre_kimi_q11_snapshot_20260920", DOC)
    @test occursin("28bbd14c40e6ade13b56c48b0fd1740ad2c5bafeac66d6da3bcbefd1149869d0", DOC)
    @test occursin("LEGACY_MUTABLE_PATH", WRAPPER)
    @test occursin("-type l -o -perm /222 -o -writable", WRAPPER)
    @test occursin("legacy snapshot contains a writable path or symlink", WRAPPER)
    @test occursin("so5_dqcp_ope.jl", WRAPPER)
    readonly_guard_position = findfirst("LEGACY_MUTABLE_PATH=", WRAPPER)
    output_base_creation_position = findfirst("mkdir -p -- \"\$OUTPUT_BASE_CANDIDATE\"", WRAPPER)
    @test readonly_guard_position !== nothing && output_base_creation_position !== nothing
    @test first(readonly_guard_position) < first(output_base_creation_position)
    @test occursin("scontrol show config", WRAPPER)
    wrappers = (CODE_WRAPPER, RAW240_WRAPPER, ATLAS_WRAPPER, WRAPPER)
    @test all(wrapper -> occursin(
        "export N8_CLUSTER_NAME=cluster-example N8_SLURM_CONFIG_CLUSTER=\"\$ACTUAL_CLUSTER\"",
        wrapper), wrappers)
    @test all(wrapper -> occursin("\${SLURM_CLUSTER_NAME:-}", wrapper), wrappers)
    @test all(wrapper -> occursin("SLURM_CLUSTER_NAME is missing", wrapper), wrappers)
    @test all(wrapper -> occursin("SLURM_CLUSTER_NAME,,", wrapper), wrappers)
    @test all(wrapper -> occursin("bootstrapcluster) ;;", wrapper), wrappers)
    @test all(wrapper -> !occursin("cluster-example) ;;", wrapper), wrappers)
    @test all(wrapper -> !occursin("cluster-example|bootstrapcluster", wrapper), wrappers)
    @test all(wrapper -> !occursin(r"(?m)(?:^|[;[:space:]])SLURM_CLUSTER_NAME\s*=", wrapper), wrappers)
    @test all(wrapper -> occursin("N8_SLURM_CONFIG_CLUSTER", wrapper), wrappers)
    @test all(wrapper -> occursin("SLURM_CLUSTER_NAME conflicts", wrapper), wrappers)
    for doc in (Q00_DOC, DOC, CODE_DOC)
        @test occursin("BootstrapCluster", doc)
        @test occursin("canonical marker", doc) || occursin("canonical project marker", doc)
        @test occursin("不会设置或改写", doc) || occursin("leaves that runtime variable unchanged", doc)
        @test occursin("SLURM_CLUSTER_NAME", doc)
    end
    @test occursin("cluster_n8/n8_q00_raw240.sbatch", CODE_WRAPPER)
    @test occursin("cluster_n8/n8_q00_atlas.sbatch", CODE_WRAPPER)
    @test occursin("cluster_n8/n8_q11_two_stage.sbatch", CODE_WRAPPER)
    for staged_document in ("docs/n8-q00-cluster-example-submit.md",
                            "docs/n8-q11-cluster-example-submit.md",
                            "docs/cluster-code-regression-submit.md")
        @test count(line -> occursin(staged_document, line), split(CODE_WRAPPER, '\n')) == 4
    end
    n8_wrappers = (RAW240_WRAPPER, ATLAS_WRAPPER, WRAPPER)
    @test all(wrapper -> all(position -> position > 0, deployment_output_guard_positions(wrapper)), n8_wrappers)
    @test all(wrapper -> issorted(deployment_output_guard_positions(wrapper)), n8_wrappers)
    @test occursin("if [[ \"\$root\" == \"/\" ]]; then", WRAPPER)
    @test occursin("--threads=\"\$CORES\"", WRAPPER)
    @test occursin("cluster/measure.py", WRAPPER)
    @test occursin("n8_verify_deployment_identity", WRAPPER)
    cleanup_contract = r"context_result\s*=\s*nothing\s+FuzzySphereCore\.MemoryGovernance\.clear_workspace_caches!\(\)\s+SO5DQCP\.clear_atomic_caches!\(\)\s+GC\.gc\(\)"
    @test occursin(cleanup_contract, RAW240_RUNNER)
    @test occursin(cleanup_contract, ATLAS_RUNNER)
    @test occursin(cleanup_contract, RUNNER)
    @test occursin("branch_count_empty", RAW240_RUNNER)
    @test occursin("legacy_is_empty_branch_status", RAW240_RUNNER)
    @test occursin("2855f26b1a103ab1c78e4ffd0610f94af6c05d532e79da6ecbf8f7f290562838", RAW240_RUNNER)
    @test occursin("mul!(c2_action, full_c2, c2_input)", RAW240_RUNNER)
    @test !occursin("HV = apply(full_h, Vfull)", RAW240_RUNNER)
    @test !occursin("CV = apply(full_c2, Vfull)", RAW240_RUNNER)
    @test occursin("\"q11_global_sectors_required\" => 8", RAW240_RUNNER)
    @test occursin("\"q11_global_exact_L_branch_count_required\" => 132", RAW240_RUNNER)
    @test occursin("\"q11_global_reference_state_count_minimum\" => 320", RAW240_RUNNER)
    @test occursin("q11_global_exact_L_branch_count_required\"]=132", PIPELINE)
    @test occursin("q11_global_reference_state_count_minimum\"]=320", PIPELINE)
    @test occursin("global_sector_request_count\"=>8", PIPELINE)
    @test occursin("global_exact_L_branch_count_required\"=>132", PIPELINE)
    @test occursin("global_reference_state_count_minimum\"=>320", PIPELINE)
    @test occursin("global_spectrum_coverage\"=>\"0/8 sectors; 0 legacy reference rows; at least 320 required\"", PIPELINE)
    @test occursin("legacy_sector_diagnostic_subset_count\"=>4", PIPELINE)
    @test occursin("global_reference_state_count_minimum\"=>40", PIPELINE)
    @test count(line -> occursin("global_sector_request(\"q11_global_", line),
        split(PIPELINE, '\n')) == 8
    @test occursin("exact_L_branch_count_required\"=>Ry==1 ? 17 : 16", PIPELINE)
    @test all(name -> occursin("q11_global_$name", PIPELINE) && occursin("q11_global_$name", RUNNER),
        EXPECTED_SECTOR_NAMES)
    @test occursin("archived_diagnostic_subset\"=>true", PIPELINE)
    @test occursin("The eight q=(1,1) global spectra", ATLAS_RUNNER)
    @test occursin("q11_k_ope_exact_L_requests_required\" => 4", RAW240_RUNNER)
    @test occursin("compact_dimension_upper", MEMORY_MODEL)
    @test occursin("compact_and_lifted_verification_state_matrices", MEMORY_MODEL)
    @test occursin("重新计算", DOC)
    @test occursin("132 个 exact-L branches 与至少 320 个旧源 levels", DOC)
    @test occursin("overall N=8 状态仍应记录为 incomplete", DOC)
end

@testset "N=8 runner usage docstrings keep shell variables literal" begin
    dollar_identifier = string(Char(0x24), "TOKEN")
    backslash = string(Char(0x5c))
    @test has_unescaped_dollar_interpolation(dollar_identifier)
    @test !has_unescaped_dollar_interpolation(backslash * dollar_identifier)
    @test has_unescaped_dollar_interpolation(repeat(backslash, 2) * dollar_identifier)
    @test !has_unescaped_dollar_interpolation(repeat(backslash, 3) * dollar_identifier)
    @test has_unescaped_dollar_interpolation(string(Char(0x24), "(", "COMMAND)"))
    for source in (RAW240_RUNNER, ATLAS_RUNNER, RUNNER, EXPORTER)
        usage = first_triple_quoted_docstring(source)
        @test !isempty(usage)
        @test !has_unescaped_dollar_interpolation(usage)
    end
end

@testset "N8 runner config rejects nonfinite tolerances before work" begin
    @test occursin("isfinite(config.tol) && isfinite(config.atol)", RAW240_RUNNER)
    @test occursin(r"config\.tol\s*>\s*0\s*&&\s*config\.atol\s*>\s*0\s*&&\s*config\.maxiter\s*>\s*0",
        RAW240_RUNNER)

    shared_parser_include = "include(joinpath(@__DIR__, \"n8_legacy_regression.jl\"))"
    @test occursin(shared_parser_include, RUNNER)
    @test occursin(shared_parser_include, ATLAS_RUNNER)
end

@testset "N8 runners share explicit acceptance and maximum matching" begin
    @test occursin("n8-physical-acceptance/v1", ACCEPTANCE)
    for field in ("h_residual_tol", "l2_residual_tol", "c2_residual_tol", "gram_tol",
                  "energy_match_tol", "l2_match_tol", "c2_match_tol",
                  "casimir_label_tol", "energy_cluster_tol")
        @test occursin(field, ACCEPTANCE)
    end
    @test occursin("physics_acceptance_L2_action_status\" => \"not_measured", ACCEPTANCE)
    @test occursin("blocked_missing_independent_L2_action_witness", ACCEPTANCE)
    @test occursin("not_measured_independent_raw_basis_action_witness_absent", RAW240_RUNNER)
    @test occursin("not_measured_independent_raw_basis_action_witness_absent", ATLAS_RUNNER)
    @test occursin("not_measured_independent_raw_basis_action_witness_absent", RUNNER)
    @test occursin("n8_verify_deployment_identity", CODE_WRAPPER)
    for source in (RAW240_RUNNER, ATLAS_RUNNER, RUNNER)
        @test occursin("n8_maximum_bipartite_match", source)
        @test occursin("candidate_edges", source)
        @test occursin("failures", source)
        @test !occursin("best_position = argmin", source)
    end
    @test occursin("physics_acceptance_thresholds", RAW240_RUNNER)
    @test occursin("n8_acceptance_record()", PIPELINE)
end

@testset "N8 q00 shared CSV parser keeps Julia 1.11-compatible CSV line numbers" begin
    @test occursin(r"for\s+\(data_row_index,\s*line\)\s+in\s+enumerate\(lines\[2:end\]\)\s+line_number\s*=\s*data_row_index\s*\+\s*1",
        RAW240_RUNNER)
    @test !occursin(r"enumerate\s*\(\s*lines\[2:end\]\s*,", RAW240_RUNNER)
end

@testset "q11 manifest parser keeps Julia 1.11-compatible physical line numbers" begin
    @test occursin(r"for line_number in 2:length\(lines\)\s+line = lines\[line_number\]", RUNNER)
    @test !occursin(r"enumerate\s*\(\s*lines\[2:end\]\s*,", RUNNER)
end

@testset "q11 exporter crosses the latest-world boundary after its private include" begin
    include_marker = "Base.include(LegacyDQCP, hashes.source_path)"
    input_hash_marker = "hashes = verify_inputs(options.root)"
    latest_world_marker = "Base.invokelatest(run_loaded_export, options, hashes, allocation)"
    run_export_start = findfirst("function run_export(args)", EXPORTER)
    run_loaded_start = findfirst("function run_loaded_export(options, hashes, allocation)", EXPORTER)
    main_start = findfirst("function main(args=ARGS)", EXPORTER)

    @test occursin("module LegacyDQCP", EXPORTER)
    @test run_export_start !== nothing
    @test run_loaded_start !== nothing
    @test main_start !== nothing
    @test occursin("source_sha == EXPECTED_SOURCE_SHA256", EXPORTER)

    if run_export_start !== nothing && run_loaded_start !== nothing && main_start !== nothing
        worker = String(EXPORTER[first(run_loaded_start):prevind(EXPORTER, first(run_export_start))])
        run_export = String(EXPORTER[first(run_export_start):prevind(EXPORTER, first(main_start))])
        verify_position = findfirst(input_hash_marker, run_export)
        include_position = findfirst(include_marker, run_export)
        latest_world_position = findfirst(latest_world_marker, run_export)

        @test verify_position !== nothing
        @test include_position !== nothing
        @test latest_world_position !== nothing
        if verify_position !== nothing && include_position !== nothing && latest_world_position !== nothing
            @test first(verify_position) < first(include_position) < first(latest_world_position)
        end
        @test occursin("LegacyDQCP.dqcp_model_spec(", worker)
        @test occursin("LegacyDQCP.assert_dqcp_model(", worker)
        @test occursin("LegacyDQCP.build_workspace(", worker)
        @test occursin("collect_sectors(workspace, allocation.num_th)", worker)
        @test occursin("LegacyDQCP.FuzzifiED.Basis(", EXPORTER)
        @test occursin("LegacyDQCP.diagonalize_sector(", EXPORTER)
    end
end
