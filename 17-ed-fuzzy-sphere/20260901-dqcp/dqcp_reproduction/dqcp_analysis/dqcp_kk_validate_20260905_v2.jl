#!/usr/bin/env julia

# Recovery validator for the single N=10 wave-3 rerun.  Input cache hashes are
# checked once by the pinned adapter before deserialization.  This validator
# checks all scientific gates and binds those checks to the resolved index and
# recovery source hashes without rereading roughly 116 GiB of cache files.

include(joinpath(@__DIR__, "dqcp_kk_validate_20260905.jl"))
include(joinpath(@__DIR__, "dqcp_kk_recovery_contract_20260905_v2.jl"))

function read_meta_20260905_v2(path)
    isfile(path) && !islink(path) || error("missing/symlink metadata: $path")
    result = Dict{Symbol, String}()
    for line in eachline(path)
        pair = split(line, '='; limit=2)
        length(pair) == 2 && !isempty(pair[1]) && !isempty(pair[2]) ||
            error("malformed metadata: $path")
        key = Symbol(pair[1])
        haskey(result, key) && error("duplicate metadata key $key")
        result[key] = pair[2]
    end
    isempty(result) && error("empty metadata: $path")
    return result
end

function validate_recovery_launch_20260905_v2(root)
    basename(root) == DQCP_KK_RECOVERY_ROOT_20260905_V2 ||
        error("validator requires the exact recovery run root")
    launch = read_meta_20260905_v2(joinpath(root, "launch.meta"))
    required = (
        :schema_version, :batch_id, :kind, :sector, :nm, :job_id, :node,
        :allocated_physical_cores, :fuzzified_threads, :julia_threads,
        :blas_threads, :worker_sha256, :validator_sha256,
        :recovery_contract_sha256, :recovery_common_sha256,
        :base_adapter_sha256, :base_validator_sha256, :base_common_sha256,
        :deployment_manifest, :deployment_manifest_sha256,
        :cache_config_path, :cache_config_sha256,
        :zero1_manifest_sha256, :zero2_manifest_sha256, :zero13_manifest_sha256,
        :project_sha256, :manifest_sha256, :script_sha256,
    )
    require_fields_20260905(launch, required)
    launch[:schema_version] == "2" &&
        launch[:batch_id] == DQCP_KK_RECOVERY_BATCH_ID_20260905_V2 &&
        launch[:kind] == "n10_cached_recovery_v2" && launch[:sector] == "0" &&
        launch[:nm] == "10" || error("recovery launch identity mismatch")
    launch[:allocated_physical_cores] == "256" &&
        launch[:fuzzified_threads] == "48" && launch[:julia_threads] == "1" &&
        launch[:blas_threads] == "1" || error("recovery launch resource identity mismatch")
    occursin(r"^[0-9]+$", launch[:job_id]) || error("invalid recovery job id")
    launch[:node] != "example-node-384-4" || error("excluded node ran recovery")

    analysis = @__DIR__
    project = dirname(analysis)
    source_bindings = Dict(
        :worker_sha256 => joinpath(analysis, "dqcp_cached_projected_ope_20260905_v2.jl"),
        :validator_sha256 => @__FILE__,
        :recovery_contract_sha256 => joinpath(analysis, "dqcp_kk_recovery_contract_20260905_v2.jl"),
        :recovery_common_sha256 => joinpath(analysis, "clusterseu_20260905_kk_common_v2.sh"),
        :base_adapter_sha256 => joinpath(analysis, "dqcp_cached_projected_ope_20260905.jl"),
        :base_validator_sha256 => joinpath(analysis, "dqcp_kk_validate_20260905.jl"),
        :base_common_sha256 => joinpath(analysis, "clusterseu_20260905_kk_common.sh"),
        :project_sha256 => joinpath(project, "Project.toml"),
        :manifest_sha256 => joinpath(project, "Manifest.toml"),
        :script_sha256 => joinpath(analysis, "clusterseu_20260905_kk_wave3_n10_v2.slurm.sh"),
    )
    for (field, path) in source_bindings
        is_sha256_20260905(launch[field]) || error("invalid launch source hash $field")
        sha256_file_streaming_20260905_v2(path) == launch[field] ||
            error("launch source hash mismatch $field")
    end
    deployment = launch[:deployment_manifest]
    isfile(deployment) && !islink(deployment) || error("invalid recovery deployment manifest")
    is_sha256_20260905(launch[:deployment_manifest_sha256]) ||
        error("invalid recovery deployment hash")
    sha256_file_streaming_20260905_v2(deployment) == launch[:deployment_manifest_sha256] ||
        error("recovery deployment-manifest anchor mismatch")
    expected_cache_config = normpath(joinpath(
        project, split(DQCP_KK_CACHE_CONFIG_RELATIVE_20260905_V2, '/')...,
    ))
    normpath(launch[:cache_config_path]) == expected_cache_config ||
        error("launch cache-config path mismatch")
    is_sha256_20260905(launch[:cache_config_sha256]) ||
        error("invalid launch cache-config hash")
    validate_bound_cache_config_20260905_v2(
        launch[:cache_config_path], project, deployment,
    ) == launch[:cache_config_sha256] || error("launch cache-config binding mismatch")
    all(field -> is_sha256_20260905(launch[field]),
        (:zero1_manifest_sha256, :zero2_manifest_sha256, :zero13_manifest_sha256)) ||
        error("invalid zero predecessor manifest allowlist")
    return launch
end

function validate_recovery_provenance_20260905_v2(root, launch)
    row = read_one_csv_row_20260905(joinpath(root, "recovery_provenance.csv"))
    required = (
        :batch_id, :model_id, :nm, :run_root, :sha256sum_parser,
        :sha256_io_contract, :cache_hash_verification, :cache_index_sha256,
        :cache_config_path, :cache_config_sha256,
        :base_adapter_sha256, :recovery_wrapper_sha256,
        :recovery_contract_sha256, :base_validator_sha256,
        :recovery_validator_sha256, :project_sha256, :manifest_sha256,
        :deployment_manifest_sha256, :zero1_manifest_sha256,
        :zero2_manifest_sha256, :zero13_manifest_sha256, :status,
    )
    require_fields_20260905(row, required)
    row[:batch_id] == DQCP_KK_RECOVERY_BATCH_ID_20260905_V2 &&
        row[:model_id] == DQCP_KK_MODEL_ID_20260905 && row[:nm] == "10" &&
        row[:run_root] == DQCP_KK_RECOVERY_ROOT_20260905_V2 ||
        error("recovery provenance identity mismatch")
    row[:sha256sum_parser] == DQCP_KK_SHA256SUM_FORMAT_20260905_V2 &&
        row[:sha256_io_contract] == "SHA2_256_CTX_readbytes_65536" &&
        row[:cache_hash_verification] ==
            "completed_once_before_deserialization_with_size_mtime_guard" &&
        row[:status] == "recovery_source_and_cache_hashes_bound" ||
        error("recovery provenance status mismatch")
    row[:cache_index_sha256] == sha256_file_streaming_20260905_v2(joinpath(root, "cache_index.tsv")) ||
        error("recovery provenance cache-index hash mismatch")
    for (provenance_field, launch_field) in (
        (:base_adapter_sha256, :base_adapter_sha256),
        (:recovery_wrapper_sha256, :worker_sha256),
        (:recovery_contract_sha256, :recovery_contract_sha256),
        (:base_validator_sha256, :base_validator_sha256),
        (:recovery_validator_sha256, :validator_sha256),
        (:project_sha256, :project_sha256),
        (:manifest_sha256, :manifest_sha256),
        (:deployment_manifest_sha256, :deployment_manifest_sha256),
        (:cache_config_path, :cache_config_path),
        (:cache_config_sha256, :cache_config_sha256),
        (:zero1_manifest_sha256, :zero1_manifest_sha256),
        (:zero2_manifest_sha256, :zero2_manifest_sha256),
        (:zero13_manifest_sha256, :zero13_manifest_sha256),
    )
        row[provenance_field] == launch[launch_field] ||
            error("recovery launch/provenance mismatch $provenance_field")
    end
    return row
end

function validate_n10_cached_recovery_20260905_v2(root)
    launch = validate_recovery_launch_20260905_v2(root)
    for name in (
        "summary.csv", "k2_spectrum.csv", "k2_sensitivity.csv",
        "generator_coefficients.csv", "sector_diagnostics.csv",
        "projected_ope.csv", "projection_coefficients.jls",
        "cache_index.tsv", "cache_validation.csv", "recovery_provenance.csv",
    )
        path = joinpath(root, name)
        isfile(path) && !islink(path) && filesize(path) > 0 ||
            error("missing recovery output $name")
    end

    # Hash verification already completed inside the source-pinned adapter.
    # Here we revalidate schema/provenance and cheap file identity only.
    index_records = read_cache_index_20260905(joinpath(root, "cache_index.tsv"); verify_hashes=false)
    all(record -> isfile(record.state_path) && !islink(record.state_path) &&
        isfile(record.metadata_path) && !islink(record.metadata_path), index_records) ||
        error("recovery cache input disappeared or became a symlink")
    validate_k2_tables_20260905(root, 10)
    validate_generator_table_20260905(root)
    validate_summary_gates_20260905(root, 10)
    cache_rows = validate_n10_cache_table_20260905(joinpath(root, "cache_validation.csv"))
    sector_rows = validate_n10_cache_table_20260905(joinpath(root, "sector_diagnostics.csv"))
    Set(keys(cache_rows)) == Set(keys(sector_rows)) ||
        error("recovery cache/sector diagnostic keys differ")
    index_by_key = Dict((record.cache_kind, record.sector_index) => record for record in index_records)
    Set(keys(cache_rows)) == Set(keys(index_by_key)) ||
        error("recovery diagnostics/cache-index keys differ")
    for key in keys(cache_rows)
        left, right, record = cache_rows[key], sector_rows[key], index_by_key[key]
        for field in (
            :role, :root, :state_file, :state_sha256, :metadata_file,
            :metadata_sha256, :basis_dim, :state_count, :max_h_residual,
            :max_state_norm_error, :payload_status,
        )
            left[field] == right[field] ||
                error("recovery cache/sector diagnostics disagree for $key field $field")
        end
        for field in (:role, :root, :state_file, :state_sha256, :metadata_file, :metadata_sha256)
            left[field] == string(getproperty(record, field)) ||
                error("recovery diagnostic/cache-index provenance disagrees for $key field $field")
        end
    end
    validate_projection_artifact_20260905(joinpath(root, "projection_coefficients.jls"), 10)
    row = validate_projected_csv_20260905(joinpath(root, "projected_ope.csv"), 10)
    require_fields_20260905(row, (
        :cache_index_sha256, :max_k2_hermiticity_error,
        :minimum_k2_eigenvalue, :max_direct_transform_relative_error,
    ))
    row[:cache_index_sha256] == sha256_file_streaming_20260905_v2(joinpath(root, "cache_index.tsv")) ||
        error("recovery cache-index provenance mismatch")
    finite_number_20260905(row, :max_k2_hermiticity_error) <= 1e-12 ||
        error("recovery K2 Hermiticity gate failed")
    finite_number_20260905(row, :minimum_k2_eigenvalue) >= -1e-10 ||
        error("recovery K2 positivity gate failed")
    validate_recovery_provenance_20260905_v2(root, launch)
    println("VALID N10 wave3 recovery v2 cache_index=$(row[:cache_index_sha256])")
    return nothing
end

function validator_recovery_main_20260905_v2(args=ARGS)
    length(args) == 2 || error("usage: validator n10_cached_recovery_v2 RUN_ROOT")
    args[1] == "n10_cached_recovery_v2" || error("wrong recovery validation kind")
    root = abspath(args[2])
    isdir(root) && !islink(root) || error("invalid recovery run root")
    return validate_n10_cached_recovery_20260905_v2(root)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && validator_recovery_main_20260905_v2()
