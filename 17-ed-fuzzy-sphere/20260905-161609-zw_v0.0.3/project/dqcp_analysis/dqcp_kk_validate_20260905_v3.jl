#!/usr/bin/env julia

# Fail-closed validator for the v3 one-job recovery.  Large input caches were
# hash-checked by the worker; this pass validates the scientific outputs,
# ordering diagnostics, and exact source/deployment provenance without loading
# the 126 GiB payload set again.

include(joinpath(@__DIR__, "dqcp_kk_validate_20260905_v2.jl"))
include(joinpath(@__DIR__, "dqcp_kk_energy_order_contract_20260905_v3.jl"))

function validate_recovery_launch_20260905_v3(root)
    basename(root) == DQCP_KK_RECOVERY_ROOT_20260905_V3 ||
        error("validator requires the exact v3 recovery root")
    launch = read_meta_20260905_v2(joinpath(root, "launch.meta"))
    required = (
        :schema_version, :batch_id, :kind, :sector, :nm, :job_id, :node,
        :allocated_physical_cores, :fuzzified_threads, :julia_threads,
        :blas_threads, :worker_sha256, :validator_sha256,
        :recovery_contract_sha256, :energy_order_contract_sha256,
        :recovery_common_sha256, :v2_wrapper_sha256, :v2_validator_sha256,
        :v2_common_sha256,
        :base_adapter_sha256, :base_validator_sha256, :base_common_sha256,
        :deployment_manifest, :deployment_manifest_sha256,
        :cache_config_path, :cache_config_sha256,
        :zero1_manifest_sha256, :zero2_manifest_sha256, :zero13_manifest_sha256,
        :project_sha256, :manifest_sha256, :script_sha256,
    )
    require_fields_20260905(launch, required)
    launch[:schema_version] == "3" &&
        launch[:batch_id] == DQCP_KK_RECOVERY_BATCH_ID_20260905_V3 &&
        launch[:kind] == "n10_cached_recovery_v3" && launch[:sector] == "0" &&
        launch[:nm] == "10" || error("v3 launch identity mismatch")
    launch[:allocated_physical_cores] == "256" &&
        launch[:fuzzified_threads] == "48" && launch[:julia_threads] == "1" &&
        launch[:blas_threads] == "1" || error("v3 launch resource identity mismatch")
    occursin(r"^[0-9]+$", launch[:job_id]) || error("invalid v3 job id")
    launch[:node] != "example-node-384-4" || error("excluded node ran v3 recovery")

    analysis = @__DIR__
    project = dirname(analysis)
    source_bindings = Dict(
        :worker_sha256 => joinpath(analysis, "dqcp_cached_projected_ope_20260905_v3.jl"),
        :validator_sha256 => @__FILE__,
        :recovery_contract_sha256 => joinpath(analysis, "dqcp_kk_recovery_contract_20260905_v2.jl"),
        :energy_order_contract_sha256 => joinpath(analysis, "dqcp_kk_energy_order_contract_20260905_v3.jl"),
        :recovery_common_sha256 => joinpath(analysis, "clusterseu_20260905_kk_common_v3.sh"),
        :v2_wrapper_sha256 => joinpath(analysis, "dqcp_cached_projected_ope_20260905_v2.jl"),
        :v2_validator_sha256 => joinpath(analysis, "dqcp_kk_validate_20260905_v2.jl"),
        :v2_common_sha256 => joinpath(analysis, "clusterseu_20260905_kk_common_v2.sh"),
        :base_adapter_sha256 => joinpath(analysis, "dqcp_cached_projected_ope_20260905.jl"),
        :base_validator_sha256 => joinpath(analysis, "dqcp_kk_validate_20260905.jl"),
        :base_common_sha256 => joinpath(analysis, "clusterseu_20260905_kk_common.sh"),
        :project_sha256 => joinpath(project, "Project.toml"),
        :manifest_sha256 => joinpath(project, "Manifest.toml"),
        :script_sha256 => joinpath(analysis, "clusterseu_20260905_kk_wave3_n10_v3.slurm.sh"),
    )
    for (field, path) in source_bindings
        is_sha256_20260905(launch[field]) || error("invalid v3 source hash $field")
        sha256_file_streaming_20260905_v2(path) == launch[field] ||
            error("v3 source hash mismatch $field")
    end
    deployment = launch[:deployment_manifest]
    isfile(deployment) && !islink(deployment) || error("invalid v3 deployment manifest")
    sha256_file_streaming_20260905_v2(deployment) == launch[:deployment_manifest_sha256] ||
        error("v3 deployment-manifest anchor mismatch")
    expected_config = normpath(joinpath(project,
        split(DQCP_KK_CACHE_CONFIG_RELATIVE_20260905_V2, '/')...))
    normpath(launch[:cache_config_path]) == expected_config || error("v3 cache-config path mismatch")
    validate_bound_cache_config_20260905_v2(launch[:cache_config_path], project, deployment) ==
        launch[:cache_config_sha256] || error("v3 cache-config binding mismatch")
    return launch
end

function validate_energy_order_diagnostics_20260905_v3(path)
    rows = read_csv_rows_20260905(path)
    length(rows) == 11 || error("energy-order diagnostics must have exactly 11 rows")
    expected = Set(vcat([("weight11", i) for i in 1:8], [("zero", i) for i in (1, 2, 13)]))
    keys = [(row[:cache_kind], parse(Int, row[:sector_index])) for row in rows]
    Set(keys) == expected && length(unique(keys)) == 11 || error("energy-order diagnostic coverage mismatch")
    required = (
        :model_id, :nm, :cache_kind, :sector_index, :state_count,
        :storage_index_contiguous, :adjacent_inversion_count,
        :max_adjacent_inversion, :max_rank_displacement,
        :worst_left_state_index, :worst_right_state_index,
        :worst_left_energy, :worst_right_energy, :minimum_energy,
        :maximum_energy, :ordering_contract,
    )
    for row in rows
        require_fields_20260905(row, required)
        row[:model_id] == DQCP_KK_MODEL_ID_20260905 && row[:nm] == "10" ||
            error("energy-order diagnostic model mismatch")
        row[:state_count] == "50" && strict_bool_20260905(row[:storage_index_contiguous]) ||
            error("energy-order diagnostic storage identity failed")
        row[:ordering_contract] ==
            "state_index_identity_preserved_energy_sorted_only_at_use_sites" ||
            error("energy-order diagnostic contract mismatch")
        count = parse(Int, row[:adjacent_inversion_count])
        0 <= count <= 49 || error("invalid adjacent inversion count")
        displacement = parse(Int, row[:max_rank_displacement])
        0 <= displacement <= 49 || error("invalid energy-rank displacement")
        drop = finite_number_20260905(row, :max_adjacent_inversion)
        left = parse(Int, row[:worst_left_state_index])
        right = parse(Int, row[:worst_right_state_index])
        left_energy = finite_number_20260905(row, :worst_left_energy)
        right_energy = finite_number_20260905(row, :worst_right_energy)
        minimum_energy = finite_number_20260905(row, :minimum_energy)
        maximum_energy = finite_number_20260905(row, :maximum_energy)
        minimum_energy <= maximum_energy || error("invalid energy range")
        if count == 0
            drop == 0 && left == 0 && right == 0 && left_energy == 0 && right_energy == 0 ||
                error("zero-inversion diagnostic is inconsistent")
        else
            1 <= left <= 49 && right == left + 1 || error("worst inversion indices are not adjacent")
            drop > 0 && isapprox(drop, left_energy - right_energy; atol=1e-14, rtol=1e-12) ||
                error("worst inversion magnitude is inconsistent")
        end
    end
    return rows
end

function validate_recovery_provenance_20260905_v3(root, launch)
    row = read_one_csv_row_20260905(joinpath(root, "recovery_provenance.csv"))
    required = (
        :batch_id, :model_id, :nm, :run_root, :ordering_contract,
        :cache_energy_order_diagnostics_sha256, :cache_config_path,
        :cache_config_sha256, :cache_index_sha256, :base_adapter_sha256,
        :v2_wrapper_sha256, :v2_validator_sha256, :recovery_wrapper_sha256,
        :recovery_contract_sha256, :energy_order_contract_sha256,
        :recovery_validator_sha256,
        :project_sha256, :manifest_sha256, :deployment_manifest_sha256,
        :zero1_manifest_sha256, :zero2_manifest_sha256,
        :zero13_manifest_sha256, :status,
    )
    require_fields_20260905(row, required)
    row[:batch_id] == DQCP_KK_RECOVERY_BATCH_ID_20260905_V3 &&
        row[:model_id] == DQCP_KK_MODEL_ID_20260905 && row[:nm] == "10" &&
        row[:run_root] == DQCP_KK_RECOVERY_ROOT_20260905_V3 || error("v3 provenance identity mismatch")
    row[:ordering_contract] == "state_index_identity_preserved_energy_sorted_only_at_use_sites" &&
        row[:status] == "v3_ordering_contract_and_cache_hashes_bound" || error("v3 provenance status mismatch")
    row[:cache_energy_order_diagnostics_sha256] == sha256_file_streaming_20260905_v2(
        joinpath(root, "cache_energy_order_diagnostics.csv")) || error("v3 diagnostic hash mismatch")
    row[:cache_index_sha256] == sha256_file_streaming_20260905_v2(joinpath(root, "cache_index.tsv")) ||
        error("v3 cache-index hash mismatch")
    for (row_field, launch_field) in (
        (:base_adapter_sha256, :base_adapter_sha256), (:v2_wrapper_sha256, :v2_wrapper_sha256),
        (:v2_validator_sha256, :v2_validator_sha256),
        (:recovery_wrapper_sha256, :worker_sha256), (:recovery_contract_sha256, :recovery_contract_sha256),
        (:energy_order_contract_sha256, :energy_order_contract_sha256),
        (:recovery_validator_sha256, :validator_sha256),
        (:project_sha256, :project_sha256), (:manifest_sha256, :manifest_sha256),
        (:deployment_manifest_sha256, :deployment_manifest_sha256),
        (:cache_config_path, :cache_config_path), (:cache_config_sha256, :cache_config_sha256),
        (:zero1_manifest_sha256, :zero1_manifest_sha256), (:zero2_manifest_sha256, :zero2_manifest_sha256),
        (:zero13_manifest_sha256, :zero13_manifest_sha256),
    )
        row[row_field] == launch[launch_field] || error("v3 launch/provenance mismatch $row_field")
    end
    return row
end

function validate_n10_cached_recovery_20260905_v3(root)
    launch = validate_recovery_launch_20260905_v3(root)
    names = (
        "summary.csv", "k2_spectrum.csv", "k2_sensitivity.csv",
        "generator_coefficients.csv", "sector_diagnostics.csv", "projected_ope.csv",
        "projection_coefficients.jls", "cache_index.tsv", "cache_validation.csv",
        "cache_energy_order_diagnostics.csv", "recovery_provenance.csv",
    )
    all(name -> isfile(joinpath(root, name)) && !islink(joinpath(root, name)) &&
        filesize(joinpath(root, name)) > 0, names) || error("missing v3 recovery output")
    records = read_cache_index_20260905(joinpath(root, "cache_index.tsv"); verify_hashes=false)
    validate_k2_tables_20260905(root, 10)
    validate_generator_table_20260905(root)
    validate_summary_gates_20260905(root, 10)
    cache_rows = validate_n10_cache_table_20260905(joinpath(root, "cache_validation.csv"))
    sector_rows = validate_n10_cache_table_20260905(joinpath(root, "sector_diagnostics.csv"))
    Set(keys(cache_rows)) == Set(keys(sector_rows)) || error("v3 cache/sector diagnostics differ")
    Set(keys(cache_rows)) == Set((record.cache_kind, record.sector_index) for record in records) ||
        error("v3 diagnostics/cache-index keys differ")
    index_by_key = Dict((record.cache_kind, record.sector_index) => record for record in records)
    for key in keys(cache_rows)
        left, right, record = cache_rows[key], sector_rows[key], index_by_key[key]
        for field in (
            :role, :root, :state_file, :state_sha256, :metadata_file,
            :metadata_sha256, :basis_dim, :state_count, :max_h_residual,
            :max_state_norm_error, :payload_status,
        )
            left[field] == right[field] || error("v3 cache/sector diagnostics disagree for $key field $field")
        end
        for field in (:role, :root, :state_file, :state_sha256, :metadata_file, :metadata_sha256)
            left[field] == string(getproperty(record, field)) ||
                error("v3 diagnostic/cache-index provenance disagrees for $key field $field")
        end
    end
    validate_projection_artifact_20260905(joinpath(root, "projection_coefficients.jls"), 10)
    projected = validate_projected_csv_20260905(joinpath(root, "projected_ope.csv"), 10)
    projected[:cache_index_sha256] == sha256_file_streaming_20260905_v2(joinpath(root, "cache_index.tsv")) ||
        error("v3 projected/cache-index provenance mismatch")
    finite_number_20260905(projected, :max_k2_hermiticity_error) <= 1e-12 ||
        error("v3 K2 Hermiticity gate failed")
    finite_number_20260905(projected, :minimum_k2_eigenvalue) >= -1e-10 ||
        error("v3 K2 positivity gate failed")
    validate_energy_order_diagnostics_20260905_v3(joinpath(root, "cache_energy_order_diagnostics.csv"))
    validate_recovery_provenance_20260905_v3(root, launch)
    println("VALID N10 wave3 recovery v3 cache_index=$(projected[:cache_index_sha256])")
end

function validator_recovery_main_20260905_v3(args=ARGS)
    length(args) == 2 || error("usage: validator n10_cached_recovery_v3 RUN_ROOT")
    args[1] == "n10_cached_recovery_v3" || error("wrong v3 validation kind")
    root = abspath(args[2])
    isdir(root) && !islink(root) || error("invalid v3 recovery root")
    validate_n10_cached_recovery_20260905_v3(root)
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && validator_recovery_main_20260905_v3()
