#!/usr/bin/env julia

# Minimal recovery from the v2 false ordering gate.  The original block-cache
# generator preserves solver/state identity; it does not sort all 50 energies.
# All full/compact identity and numerical gates remain fail-closed, while an
# explicit diagnostic records energy inversions.  Physics selections continue
# to sort their filtered subspaces at the existing use sites.

include(joinpath(@__DIR__, "dqcp_cached_projected_ope_20260905_v2.jl"))
include(joinpath(@__DIR__, "dqcp_kk_energy_order_contract_20260905_v3.jl"))

const CACHE_ENERGY_ORDER_DIAGNOSTICS_20260905_V3 =
    Dict{Tuple{String, Int}, NamedTuple}()
const CACHE_RECORD_FIELDS_20260905_V3 = (
    :schema_version, :model_id, :nm, :cache_kind, :sector_index, :role,
    :root, :state_file, :state_path, :state_sha256, :metadata_file,
    :metadata_path, :metadata_sha256,
)

function validate_payload_pair_cached_20260905(
    record::NamedTuple{CACHE_RECORD_FIELDS_20260905_V3},
)
    assert_hashed_identity_unchanged_20260905_v2(record.state_path)
    assert_hashed_identity_unchanged_20260905_v2(record.metadata_path)
    record.role == expected_cache_role_cached_20260905(record.cache_kind, record.sector_index) ||
        error("cache role is not approved for $(record.cache_kind) sector $(record.sector_index)")
    full = open(deserialize, record.state_path)
    if record.cache_kind == "zero"
        full.schema_version == 1 && full.model_id == DQCP_KK_MODEL_ID_20260905 || error("zero payload identity mismatch")
        full.cache_kind == "zero" && full.nm == 10 && full.nf == 4 && full.ne == 20 || error("zero payload model mismatch")
        full.u0 == 1.0 && full.v0 == -0.9437 || error("zero payload Hamiltonian mismatch")
        full.sector_index == record.sector_index || error("zero payload sector mismatch")
        full.sector == zero_sector_labels_20260905(record.sector_index) || error("zero payload labels mismatch")
        full.state_count == 50 && length(full.levels) == 50 || error("zero payload count mismatch")
        metadata = read_one_csv_row_cached_20260905(record.metadata_path)
        required_metadata = (
            :nm, :nf, :ne, :u0, :v0, :sector_index, :particle_hole,
            :cartan_x1, :cartan_x2, :exchange_x, :rotation_y, :basis_dim,
            :state_count, :max_h_residual, :max_state_norm_error, :states_file,
        )
        all(haskey(metadata, field) for field in required_metadata) || error("zero metadata fields are incomplete")
        parse(Int, metadata[:nm]) == 10 && parse(Int, metadata[:nf]) == 4 &&
            parse(Int, metadata[:ne]) == 20 && parse(Int, metadata[:sector_index]) == record.sector_index ||
            error("zero metadata identity mismatch")
        parse(Float64, metadata[:u0]) == 1.0 && parse(Float64, metadata[:v0]) == -0.9437 ||
            error("zero metadata Hamiltonian mismatch")
        labels = zero_sector_labels_20260905(record.sector_index)
        (parse(Int, metadata[:particle_hole]), parse(Int, metadata[:cartan_x1]),
         parse(Int, metadata[:cartan_x2]), parse(Int, metadata[:exchange_x]),
         parse(Int, metadata[:rotation_y])) == Tuple(values(labels)) || error("zero metadata labels mismatch")
        parse(Int, metadata[:basis_dim]) == full.basis_dim && parse(Int, metadata[:state_count]) == 50 ||
            error("zero metadata schema mismatch")
        metadata[:states_file] == record.state_file || error("zero metadata states_file mismatch")
        metadata_residual = parse(Float64, metadata[:max_h_residual])
        metadata_norm_error = parse(Float64, metadata[:max_state_norm_error])
        isfinite(metadata_residual) && 0 <= metadata_residual <= 5e-7 || error("zero metadata residual gate failed")
        isfinite(metadata_norm_error) && 0 <= metadata_norm_error <= 1e-8 || error("zero metadata norm gate failed")
        isapprox(metadata_residual, full.max_h_residual; atol=1e-14, rtol=1e-10) ||
            error("zero metadata/full residual diagnostic mismatch")
        isapprox(metadata_norm_error, full.max_state_norm_error; atol=1e-14, rtol=1e-10) ||
            error("zero metadata/full norm diagnostic mismatch")
    else
        record.cache_kind == "weight11" || error("unapproved cache kind")
        compact = open(deserialize, record.metadata_path)
        full.nm == 10 && compact.nm == 10 || error("weight11 N mismatch")
        full.u0 == 1.0 && compact.u0 == 1.0 && full.v0 == -0.9437 && compact.v0 == -0.9437 ||
            error("weight11 Hamiltonian mismatch")
        full.sector_index == record.sector_index && compact.sector_index == record.sector_index ||
            error("weight11 sector mismatch")
        expected = weight11_sector_labels_20260905(record.sector_index)
        full.sector == expected && compact.sector == expected || error("weight11 labels mismatch")
        full.basis_dim == compact.basis_dim || error("weight11 basis dimension mismatch")
        length(full.levels) == 50 && compact.ncv == 110 && compact.h_nnz > 0 ||
            error("weight11 cache state-count/Krylov/operator schema mismatch")
        raw_indices = [level.state_index for level in full.levels]
        raw_indices == collect(1:length(full.levels)) ||
            error("full cache storage order must equal state_index 1:n")
        by_index = Dict(level.state_index => level for level in full.levels)
        length(by_index) == length(full.levels) || error("duplicate full state_index")
        for level in full.levels
            level.operator_id == "nm10_w11_s$(record.sector_index)_k$(level.state_index)" ||
                error("full cached level operator/state identity mismatch")
        end
        candidate_indices = [candidate.state_index for candidate in compact.candidates]
        length(unique(candidate_indices)) == length(candidate_indices) || error("duplicate compact candidate state_index")
        for candidate in compact.candidates
            candidate.target in ("phi", "current", "tensor") || error("invalid compact candidate target")
            haskey(by_index, candidate.state_index) || error("compact candidate absent from full states")
            level = by_index[candidate.state_index]
            level.energy == candidate.energy && level.ell == candidate.ell &&
                level.l2 == candidate.l2 && level.c2 == candidate.c2 &&
                level.h_residual == candidate.h_residual || error("compact/full candidate labels differ")
            relative_agreement_20260905(norm(level.state - candidate.state), 0.0) <= 1e-12 ||
                error("compact/full candidate state identity differs")
        end
    end
    levels = normalize_level_cached_20260905.(full.levels)
    indices = [level.state_index for level in levels]
    indices == collect(1:length(levels)) ||
        error("full cache storage order must equal state_index 1:n")
    all(level -> length(level.state) == full.basis_dim, levels) || error("cached vector dimension mismatch")
    all(level -> isfinite(level.energy) && isfinite(level.l2) && isfinite(level.c2) &&
        isfinite(level.h_residual) && 0 <= level.h_residual <= 5e-7 &&
        all(isfinite, level.state), levels) || error("nonfinite/invalid cached level")
    maximum(level.h_residual for level in levels) <= 5e-7 || error("cached absolute H residual gate failed")
    maximum(abs(norm(level.state) - 1) for level in levels) <= 1e-8 || error("cached state norm gate failed")
    diagnostic = cache_energy_order_diagnostic_20260905_v3(levels;
        model_id=record.model_id, nm=record.nm, cache_kind=record.cache_kind,
        sector_index=record.sector_index)
    CACHE_ENERGY_ORDER_DIAGNOSTICS_20260905_V3[(record.cache_kind, record.sector_index)] = diagnostic
    return full, levels
end

function cached_projected_ope_recovery_main_20260905_v3(args=ARGS)
    opt = parse_cached_cli_20260905(args)
    basename(opt.outdir) == DQCP_KK_RECOVERY_ROOT_20260905_V3 ||
        error("recovery adapter requires the exact v3 run root")
    analysis = @__DIR__
    project = dirname(analysis)
    deployment_manifest = get(ENV, "DEPLOYMENT_MANIFEST", "")
    deployment_sha = get(ENV, "DEPLOYMENT_MANIFEST_SHA256", "")
    isfile(deployment_manifest) && is_sha256_20260905(deployment_sha) ||
        error("recovery deployment provenance is missing")
    sha256_file_streaming_20260905_v2(deployment_manifest) == deployment_sha ||
        error("recovery deployment provenance hash mismatch")
    cache_config_sha = validate_bound_cache_config_20260905_v2(
        opt.cache_config, project, deployment_manifest)
    empty!(CACHE_ENERGY_ORDER_DIAGNOSTICS_20260905_V3)
    result = cached_projected_ope_main_20260905(args)
    expected_keys = Set(vcat([("weight11", i) for i in 1:8], [("zero", i) for i in (1, 2, 13)]))
    Set(keys(CACHE_ENERGY_ORDER_DIAGNOSTICS_20260905_V3)) == expected_keys ||
        error("energy-order diagnostics do not cover the exact 11-cache set")
    diagnostics = sort(collect(values(CACHE_ENERGY_ORDER_DIAGNOSTICS_20260905_V3));
        by=row -> (row.cache_kind, row.sector_index))
    write_rows_cached_20260905(joinpath(opt.outdir, "cache_energy_order_diagnostics.csv"), diagnostics)
    provenance = (
        batch_id=DQCP_KK_RECOVERY_BATCH_ID_20260905_V3,
        model_id=DQCP_KK_MODEL_ID_20260905, nm=10,
        run_root=basename(opt.outdir),
        ordering_contract="state_index_identity_preserved_energy_sorted_only_at_use_sites",
        cache_energy_order_diagnostics_sha256=sha256_file_streaming_20260905_v2(
            joinpath(opt.outdir, "cache_energy_order_diagnostics.csv")),
        cache_config_path=opt.cache_config, cache_config_sha256=cache_config_sha,
        cache_index_sha256=sha256_file_streaming_20260905_v2(joinpath(opt.outdir, "cache_index.tsv")),
        base_adapter_sha256=sha256_file_streaming_20260905_v2(joinpath(analysis, "dqcp_cached_projected_ope_20260905.jl")),
        v2_wrapper_sha256=sha256_file_streaming_20260905_v2(joinpath(analysis, "dqcp_cached_projected_ope_20260905_v2.jl")),
        v2_validator_sha256=sha256_file_streaming_20260905_v2(joinpath(analysis, "dqcp_kk_validate_20260905_v2.jl")),
        recovery_wrapper_sha256=sha256_file_streaming_20260905_v2(@__FILE__),
        recovery_contract_sha256=sha256_file_streaming_20260905_v2(joinpath(analysis, "dqcp_kk_recovery_contract_20260905_v2.jl")),
        energy_order_contract_sha256=sha256_file_streaming_20260905_v2(joinpath(analysis, "dqcp_kk_energy_order_contract_20260905_v3.jl")),
        recovery_validator_sha256=sha256_file_streaming_20260905_v2(joinpath(analysis, "dqcp_kk_validate_20260905_v3.jl")),
        project_sha256=sha256_file_streaming_20260905_v2(joinpath(project, "Project.toml")),
        manifest_sha256=sha256_file_streaming_20260905_v2(joinpath(project, "Manifest.toml")),
        deployment_manifest_sha256=deployment_sha,
        zero1_manifest_sha256=ENV["ZERO1_MANIFEST_SHA256"],
        zero2_manifest_sha256=ENV["ZERO2_MANIFEST_SHA256"],
        zero13_manifest_sha256=ENV["ZERO13_MANIFEST_SHA256"],
        status="v3_ordering_contract_and_cache_hashes_bound",
    )
    write_rows_cached_20260905(joinpath(opt.outdir, "recovery_provenance.csv"), [provenance])
    return result
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) &&
    cached_projected_ope_recovery_main_20260905_v3()
