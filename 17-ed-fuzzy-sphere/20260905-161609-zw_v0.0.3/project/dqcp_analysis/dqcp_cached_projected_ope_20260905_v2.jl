#!/usr/bin/env julia

# Recovery wrapper for the single N=10 wave-3 rerun.  It reuses the complete
# v1 numerical adapter and changes only the failed GNU sha256sum parser plus
# durable recovery provenance.  No eigensystem is recomputed.

include(joinpath(@__DIR__, "dqcp_cached_projected_ope_20260905.jl"))
include(joinpath(@__DIR__, "dqcp_kk_recovery_contract_20260905_v2.jl"))

const RECOVERY_HASHED_FILE_IDENTITIES_20260905_V2 =
    Dict{String, NamedTuple{(:size, :mtime), Tuple{Int64, Float64}}}()

function verify_hash_and_record_identity_20260905_v2(path, expected_hash)
    is_sha256_20260905(expected_hash) || error("invalid expected cache SHA-256")
    actual = sha256_file_streaming_20260905_v2(path)
    actual == expected_hash || error("recovery cache hash mismatch: $path")
    file_stat = stat(path)
    RECOVERY_HASHED_FILE_IDENTITIES_20260905_V2[normpath(abspath(path))] = (
        size=Int64(file_stat.size), mtime=Float64(file_stat.mtime),
    )
    return actual
end

function assert_hashed_identity_unchanged_20260905_v2(path)
    normalized = normpath(abspath(path))
    haskey(RECOVERY_HASHED_FILE_IDENTITIES_20260905_V2, normalized) ||
        error("cache file was not hash-verified by recovery adapter: $path")
    file_stat = stat(normalized)
    current = (size=Int64(file_stat.size), mtime=Float64(file_stat.mtime))
    current == RECOVERY_HASHED_FILE_IDENTITIES_20260905_V2[normalized] ||
        error("cache file identity changed after hash verification: $path")
    return true
end

function read_weight11_config_cached_20260905(path::String)
    isfile(path) && !islink(path) || error("invalid weight11 cache config")
    lines = readlines(path)
    length(lines) == 9 || error("weight11 cache config must have header plus eight rows")
    Tuple(split_tsv_line_20260905(lines[1])) == DQCP_CACHE_INDEX_COLUMNS_20260905 ||
        error("weight11 cache header mismatch")
    rows = NamedTuple[]
    for line in lines[2:end]
        values = split_tsv_line_20260905(line)
        length(values) == length(DQCP_CACHE_INDEX_COLUMNS_20260905) ||
            error("malformed weight11 row")
        dict = Dict(Symbol(name) => value for (name, value) in
            zip(DQCP_CACHE_INDEX_COLUMNS_20260905, values))
        parse(Int, dict[:schema_version]) == 1 || error("wrong weight11 schema")
        dict[:model_id] == DQCP_KK_MODEL_ID_20260905 || error("wrong weight11 model")
        parse(Int, dict[:nm]) == 10 && dict[:cache_kind] == "weight11" ||
            error("wrong weight11 identity")
        index = parse(Int, dict[:sector_index])
        weight11_sector_labels_20260905(index)
        dict[:role] == expected_cache_role_cached_20260905("weight11", index) ||
            error("wrong weight11 cache role")
        root = normpath(dict[:root])
        isabspath(root) && isdir(root) && !islink(root) ||
            error("invalid weight11 root: $root")
        state_path = normpath(joinpath(root, dict[:state_file]))
        metadata_path = normpath(joinpath(root, dict[:metadata_file]))
        dirname(state_path) == root && dirname(metadata_path) == root ||
            error("weight11 files must be direct children")
        basename(dict[:state_file]) == dict[:state_file] &&
            basename(dict[:metadata_file]) == dict[:metadata_file] ||
            error("weight11 files must be basenames")
        verify_hash_and_record_identity_20260905_v2(state_path, dict[:state_sha256])
        verify_hash_and_record_identity_20260905_v2(metadata_path, dict[:metadata_sha256])
        push!(rows, (
            schema_version=1, model_id=dict[:model_id], nm=10,
            cache_kind="weight11", sector_index=index, role=dict[:role], root=root,
            state_file=dict[:state_file], state_sha256=dict[:state_sha256],
            metadata_file=dict[:metadata_file], metadata_sha256=dict[:metadata_sha256],
        ))
    end
    sort([row.sector_index for row in rows]) == collect(1:8) ||
        error("weight11 sector set is not 1:8")
    return sort(rows; by=row -> row.sector_index)
end

function zero_manifest_names_20260905_v2(sector_index)
    state_file = "zero_sector_$(lpad(sector_index, 2, '0'))_states.jls"
    metadata_file = "zero_sector_$(lpad(sector_index, 2, '0')).csv"
    return (
        state_file, metadata_file, "launch.meta", "exit.meta", "validation.log",
        "sstat_live.log", "compute_step.id", "validation_step.id",
    )
end

function validate_zero_gate_cached_20260905(root::String, sector_index::Int)
    parent = "/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results"
    dirname(root) == parent || error("zero root is not a direct results child")
    occursin(r"^clusterseu_prod_20260905_kk_n10_zero_s(01|02|13)$", basename(root)) ||
        error("untrusted zero root name: $root")
    isdir(root) && !islink(root) || error("invalid zero root: $root")
    for name in ("VALIDATED", "SUCCESS", "sha256.txt", "launch.meta", "exit.meta")
        path = joinpath(root, name)
        isfile(path) && !islink(path) && filesize(path) > 0 ||
            error("missing zero gate file $path")
    end
    read(joinpath(root, "VALIDATED"), String) == read(joinpath(root, "SUCCESS"), String) ||
        error("zero completion markers disagree")
    launch = meta_dict_cached_20260905(joinpath(root, "launch.meta"))
    exit_meta = meta_dict_cached_20260905(joinpath(root, "exit.meta"))
    expected_job = Dict(1 => "94", 2 => "96", 13 => "97")[sector_index]
    launch["kind"] == "zero" && parse(Int, launch["sector"]) == sector_index &&
        launch["nm"] == "10" && launch["job_id"] == expected_job ||
        error("zero launch identity/job allowlist mismatch")
    exit_meta["exit_code"] == "0" && exit_meta["validation_status"] == "PASS" &&
        exit_meta["kind"] == "zero" && parse(Int, exit_meta["sector"]) == sector_index ||
        error("zero predecessor did not validate")
    manifest_path = joinpath(root, "sha256.txt")
    expected_names = zero_manifest_names_20260905_v2(sector_index)
    entries = parse_gnu_sha256sum_manifest_20260905_v2(
        manifest_path; expected_names=expected_names, allow_binary=false,
    )
    manifest_hash = sha256_file_streaming_20260905_v2(manifest_path)
    manifest_env = "ZERO$(sector_index)_MANIFEST_SHA256"
    allowed_manifest_hash = get(ENV, manifest_env, "")
    is_sha256_20260905(allowed_manifest_hash) && manifest_hash == allowed_manifest_hash ||
        error("zero predecessor manifest is outside the recovery allowlist")
    success = meta_dict_cached_20260905(joinpath(root, "SUCCESS"))
    success["status"] == "PASS" && success["manifest_sha256"] == manifest_hash ||
        error("zero SUCCESS marker is not bound to canonical sha256.txt")
    for name in expected_names
        verify_hash_and_record_identity_20260905_v2(joinpath(root, name), entries[name])
    end
    state_file, metadata_file = expected_names[1:2]
    return (
        schema_version=1, model_id=DQCP_KK_MODEL_ID_20260905, nm=10,
        cache_kind="zero", sector_index=sector_index,
        role=expected_cache_role_cached_20260905("zero", sector_index),
        root=root, state_file=state_file, state_sha256=entries[state_file],
        metadata_file=metadata_file, metadata_sha256=entries[metadata_file],
    )
end

function validate_payload_pair_cached_20260905(record::NamedTuple)
    assert_hashed_identity_unchanged_20260905_v2(record.state_path)
    assert_hashed_identity_unchanged_20260905_v2(record.metadata_path)
    return invoke(validate_payload_pair_cached_20260905, Tuple{Any}, record)
end

function cached_projected_ope_recovery_main_20260905_v2(args=ARGS)
    opt = parse_cached_cli_20260905(args)
    basename(opt.outdir) == DQCP_KK_RECOVERY_ROOT_20260905_V2 ||
        error("recovery adapter requires the exact v2 run root")
    analysis = @__DIR__
    project = dirname(analysis)
    deployment_manifest = get(ENV, "DEPLOYMENT_MANIFEST", "")
    deployment_sha = get(ENV, "DEPLOYMENT_MANIFEST_SHA256", "")
    isfile(deployment_manifest) && is_sha256_20260905(deployment_sha) ||
        error("recovery deployment provenance is missing")
    sha256_file_streaming_20260905_v2(deployment_manifest) == deployment_sha ||
        error("recovery deployment provenance hash mismatch")
    cache_config_sha = validate_bound_cache_config_20260905_v2(
        opt.cache_config, project, deployment_manifest,
    )
    result = cached_projected_ope_main_20260905(args)
    provenance = (
        batch_id=DQCP_KK_RECOVERY_BATCH_ID_20260905_V2,
        model_id=DQCP_KK_MODEL_ID_20260905, nm=10,
        run_root=basename(opt.outdir),
        sha256sum_parser=DQCP_KK_SHA256SUM_FORMAT_20260905_V2,
        sha256_io_contract="SHA2_256_CTX_readbytes_65536",
        cache_hash_verification="completed_once_before_deserialization_with_size_mtime_guard",
        cache_config_path=opt.cache_config,
        cache_config_sha256=cache_config_sha,
        cache_index_sha256=sha256_file_streaming_20260905_v2(joinpath(opt.outdir, "cache_index.tsv")),
        base_adapter_sha256=sha256_file_streaming_20260905_v2(joinpath(analysis, "dqcp_cached_projected_ope_20260905.jl")),
        recovery_wrapper_sha256=sha256_file_streaming_20260905_v2(@__FILE__),
        recovery_contract_sha256=sha256_file_streaming_20260905_v2(joinpath(analysis, "dqcp_kk_recovery_contract_20260905_v2.jl")),
        base_validator_sha256=sha256_file_streaming_20260905_v2(joinpath(analysis, "dqcp_kk_validate_20260905.jl")),
        recovery_validator_sha256=sha256_file_streaming_20260905_v2(joinpath(analysis, "dqcp_kk_validate_20260905_v2.jl")),
        project_sha256=sha256_file_streaming_20260905_v2(joinpath(project, "Project.toml")),
        manifest_sha256=sha256_file_streaming_20260905_v2(joinpath(project, "Manifest.toml")),
        deployment_manifest_sha256=deployment_sha,
        zero1_manifest_sha256=ENV["ZERO1_MANIFEST_SHA256"],
        zero2_manifest_sha256=ENV["ZERO2_MANIFEST_SHA256"],
        zero13_manifest_sha256=ENV["ZERO13_MANIFEST_SHA256"],
        status="recovery_source_and_cache_hashes_bound",
    )
    write_rows_cached_20260905(joinpath(opt.outdir, "recovery_provenance.csv"), [provenance])
    return result
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) &&
    cached_projected_ope_recovery_main_20260905_v2()
