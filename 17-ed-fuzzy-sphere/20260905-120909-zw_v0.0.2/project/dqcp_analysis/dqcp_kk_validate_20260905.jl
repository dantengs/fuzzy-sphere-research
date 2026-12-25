#!/usr/bin/env julia

# Fail-closed validator for the three job kinds in the approved 2026-09-05
# ResearchCluster DQCP K-dagger-K batch.  It never writes scientific outputs.

using LinearAlgebra
using Serialization

include(joinpath(@__DIR__, "dqcp_kk_cache_contract_20260905.jl"))

function read_one_csv_row_20260905(path)
    isfile(path) || error("missing CSV: $path")
    islink(path) && error("CSV may not be a symlink: $path")
    lines = readlines(path)
    length(lines) == 2 || error("expected exactly one data row in $path")
    names = split(lines[1], ',')
    values = split(lines[2], ','; keepempty=true)
    length(names) == length(values) || error("malformed CSV: $path")
    length(unique(names)) == length(names) || error("duplicate CSV columns: $path")
    return Dict(Symbol(name) => value for (name, value) in zip(names, values))
end

function require_fields_20260905(row, fields)
    missing = [field for field in fields if !haskey(row, field)]
    isempty(missing) || error("missing fields: $(join(missing, ','))")
end

function finite_number_20260905(row, field)
    value = parse(Float64, row[field])
    isfinite(value) || error("nonfinite $field")
    return value
end

function read_csv_rows_20260905(path)
    isfile(path) || error("missing CSV: $path")
    islink(path) && error("CSV may not be a symlink: $path")
    lines = readlines(path)
    length(lines) >= 2 || error("CSV has no complete data row: $path")
    names = split(lines[1], ',')
    !isempty(names) && all(name -> !isempty(name), names) || error("invalid CSV header: $path")
    length(unique(names)) == length(names) || error("duplicate CSV columns: $path")
    rows = Dict{Symbol, String}[]
    for (offset, line) in enumerate(lines[2:end])
        isempty(line) && error("blank CSV row $(offset + 1): $path")
        values = split(line, ','; keepempty=true)
        length(values) == length(names) || error("truncated CSV row $(offset + 1): $path")
        push!(rows, Dict(Symbol(name) => value for (name, value) in zip(names, values)))
    end
    return rows
end

function strict_bool_20260905(value)
    value == "true" && return true
    value == "false" && return false
    error("invalid boolean: $value")
end

const KK_CHANNEL_REQUIREMENTS_20260905 = Dict(
    "singlet_1" => 2, "vector_5" => 1, "tensor_14" => 1,
)
const KK_THRESHOLDS_20260905 = (0.125, 0.25, 0.5)

function validate_k2_tables_20260905(root, nm)
    spectrum = read_csv_rows_20260905(joinpath(root, "k2_spectrum.csv"))
    sensitivity = read_csv_rows_20260905(joinpath(root, "k2_sensitivity.csv"))
    spectrum_required = (:model_id, :channel, :mode_index, :k2, :below_threshold)
    all(row -> (require_fields_20260905(row, spectrum_required); true), spectrum)
    spectrum_channels = Set(row[:channel] for row in spectrum)
    spectrum_channels == Set(keys(KK_CHANNEL_REQUIREMENTS_20260905)) ||
        error("K2 spectrum channel coverage mismatch")
    counts_at_baseline = Dict{String, Int}()
    mode_counts = Dict{String, Int}()
    for channel in keys(KK_CHANNEL_REQUIREMENTS_20260905)
        rows = filter(row -> row[:channel] == channel, spectrum)
        indices = sort(parse.(Int, getindex.(rows, :mode_index)))
        indices == collect(1:length(rows)) || error("$channel mode_index is not unique contiguous 1:n")
        values = [finite_number_20260905(row, :k2) for row in rows]
        all(value -> value >= -1e-10, values) || error("$channel has materially negative K2")
        for (row, value) in zip(rows, values)
            row[:model_id] == DQCP_KK_MODEL_ID_20260905 || error("wrong K2 model")
            below = strict_bool_20260905(row[:below_threshold])
            below == (value <= 0.25) || error("$channel baseline threshold classification mismatch")
            if haskey(row, :classification)
                allowed = below ? ("primary_supported", "mixed") : ("descendant_dominated",)
                row[:classification] in allowed || error("$channel classification label disagrees with baseline")
            end
        end
        counts_at_baseline[channel] = count(value -> value <= 0.25, values)
        mode_counts[channel] = length(rows)
    end

    sensitivity_required = (
        :model_id, :nm, :channel, :threshold, :count_below,
        :required_primary_count, :baseline, :threshold_sensitive,
        :closure_margin, :closure_status,
    )
    all(row -> (require_fields_20260905(row, sensitivity_required); true), sensitivity)
    length(sensitivity) == 9 || error("K2 sensitivity must have exactly nine rows")
    Set(row[:channel] for row in sensitivity) == Set(keys(KK_CHANNEL_REQUIREMENTS_20260905)) ||
        error("K2 sensitivity channel coverage mismatch")
    for channel in keys(KK_CHANNEL_REQUIREMENTS_20260905)
        rows = filter(row -> row[:channel] == channel, sensitivity)
        length(rows) == 3 || error("$channel sensitivity must have three rows")
        sort([finite_number_20260905(row, :threshold) for row in rows]) == collect(KK_THRESHOLDS_20260905) ||
            error("$channel sensitivity thresholds are not exactly 0.125,0.25,0.5")
        sort!(rows; by=row -> parse(Float64, row[:threshold]))
        counts = [parse(Int, row[:count_below]) for row in rows]
        issorted(counts) && all(count -> 0 <= count <= mode_counts[channel], counts) ||
            error("$channel sensitivity counts are invalid")
        baseline_flags = [strict_bool_20260905(row[:baseline]) for row in rows]
        count(identity, baseline_flags) == 1 && baseline_flags[2] ||
            error("$channel must have one baseline row at 0.25")
        counts[2] == counts_at_baseline[channel] || error("$channel baseline count disagrees with K2 spectrum")
        required = KK_CHANNEL_REQUIREMENTS_20260905[channel]
        all(row -> parse(Int, row[:required_primary_count]) == required, rows) ||
            error("$channel required-primary count mismatch")
        counts[2] >= required || error("$channel baseline primary-count gate failed")
        expected_sensitive = length(unique(counts)) > 1
        all(row -> strict_bool_20260905(row[:threshold_sensitive]) == expected_sensitive, rows) ||
            error("$channel threshold-sensitive flag mismatch")
        closures = [finite_number_20260905(row, :closure_margin) for row in rows]
        all(value -> value > 0, closures) || error("$channel closure margin must be finite positive")
        maximum(abs.(closures .- closures[1])) <= 1e-12 * max(abs(closures[1]), 1.0) ||
            error("$channel closure margin changes across thresholds")
        all(row -> row[:closure_status] == "retained_target_window_positive", rows) ||
            error("$channel closure status is not accepted")
        all(row -> row[:model_id] == DQCP_KK_MODEL_ID_20260905 && parse(Int, row[:nm]) == nm, rows) ||
            error("$channel sensitivity identity mismatch")
    end
    return true
end

function validate_generator_table_20260905(root)
    rows = read_csv_rows_20260905(joinpath(root, "generator_coefficients.csv"))
    length(rows) >= 2 || error("generator table must contain at least two candidates")
    required = (:model_id, :candidate_index, :candidate_name, :fitted_coefficient)
    all(row -> (require_fields_20260905(row, required); true), rows)
    indices = sort(parse.(Int, getindex.(rows, :candidate_index)))
    indices == collect(1:length(rows)) || error("generator candidate_index is not unique contiguous 1:n")
    names = [row[:candidate_name] for row in rows]
    all(name -> !isempty(name), names) && length(unique(names)) == length(names) || error("generator names are empty or duplicated")
    all(row -> row[:model_id] == DQCP_KK_MODEL_ID_20260905, rows) || error("wrong generator model")
    all(row -> isfinite(parse(Float64, row[:fitted_coefficient])), rows) || error("nonfinite generator coefficient")
    return true
end

function validate_summary_gates_20260905(root, nm)
    row = read_one_csv_row_20260905(joinpath(root, "summary.csv"))
    required = (
        :model_id, :nm, :generator_fit_accepted, :generator_holdout_gate,
        :generator_nonregression_gate, :generator_condition_gate,
        :generator_fit_condition, :generator_fit_calibration_residual,
        :generator_fit_imaginary_fraction, :delta_s, :max_h_residual, :status,
    )
    require_fields_20260905(row, required)
    row[:model_id] == DQCP_KK_MODEL_ID_20260905 && parse(Int, row[:nm]) == nm || error("summary identity mismatch")
    for field in (
        :generator_fit_accepted, :generator_holdout_gate,
        :generator_nonregression_gate, :generator_condition_gate,
    )
        strict_bool_20260905(row[field]) || error("summary gate $field is false")
    end
    condition = finite_number_20260905(row, :generator_fit_condition)
    condition >= 1 && condition <= 1e5 || error("generator fit condition exceeds accepted range")
    delta_s = finite_number_20260905(row, :delta_s)
    delta_s >= 0 || error("negative singlet scaling dimension")
    calibration_limit = 1e-8 * max(sqrt(2delta_s), 1.0)
    abs(finite_number_20260905(row, :generator_fit_calibration_residual)) <= calibration_limit ||
        error("generator calibration residual gate failed")
    imaginary_fraction = finite_number_20260905(row, :generator_fit_imaginary_fraction)
    0 <= imaginary_fraction <= 1e-8 ||
        error("generator calibration imaginary-fraction gate failed")
    max_h_residual = finite_number_20260905(row, :max_h_residual)
    0 <= max_h_residual <= 5e-7 || error("summary residual gate failed")
    expected_status = nm == 9 ? "dqcp_generator_fit_passed_pending_ope" :
        "dqcp_cached_generator_and_projection_validated"
    row[:status] == expected_status || error("summary status mismatch")
    return true
end

function validate_n9_sectors_20260905(root)
    rows = read_csv_rows_20260905(joinpath(root, "sector_diagnostics.csv"))
    length(rows) == 6 || error("N9 sector diagnostics must have exactly six rows")
    required = (
        :model_id, :sector, :basis_dimension, :state_count, :ncv,
        :h_nnz, :l2_nnz, :c2_nnz, :max_h_residual, :seconds,
    )
    all(row -> (require_fields_20260905(row, required); true), rows)
    sectors = Set(row[:sector] for row in rows)
    sectors == Set((
        "q00_P+_W+++_Ry+", "q00_P+_W+++_Ry-",
        "q11_P-_X-_Ry+", "q11_P-_X-_Ry-",
        "q11_P+_X+_Ry+", "q11_P+_X+_Ry-",
    )) || error("N9 sector coverage mismatch")
    for row in rows
        row[:model_id] == DQCP_KK_MODEL_ID_20260905 || error("wrong N9 sector model")
        all(field -> parse(Int, row[field]) > 0, (:basis_dimension, :state_count, :ncv, :h_nnz, :l2_nnz, :c2_nnz)) ||
            error("invalid N9 sector size/nnz")
        residual = finite_number_20260905(row, :max_h_residual)
        0 <= residual <= 5e-7 || error("N9 sector residual gate failed")
        finite_number_20260905(row, :seconds) >= 0 || error("invalid N9 sector time")
    end
    return true
end

function validate_n10_cache_table_20260905(path)
    rows = read_csv_rows_20260905(path)
    length(rows) == 11 || error("N10 cache diagnostics must have exactly eleven rows")
    required = (
        :model_id, :nm, :cache_kind, :sector_index, :role, :root,
        :state_file, :state_sha256, :metadata_file, :metadata_sha256,
        :basis_dim, :state_count, :max_h_residual, :max_state_norm_error,
        :payload_status,
    )
    all(row -> (require_fields_20260905(row, required); true), rows)
    keys_seen = Set((row[:cache_kind], parse(Int, row[:sector_index])) for row in rows)
    expected = union(Set(("zero", index) for index in (1, 2, 13)), Set(("weight11", index) for index in 1:8))
    keys_seen == expected || error("N10 cache sector coverage mismatch")
    for row in rows
        row[:model_id] == DQCP_KK_MODEL_ID_20260905 && row[:nm] == "10" || error("N10 cache identity mismatch")
        key = (row[:cache_kind], parse(Int, row[:sector_index]))
        approved_role = key[1] == "zero" ? Dict(
            1 => "singlet_source", 2 => "singlet_target", 13 => "phi00",
        )[key[2]] : Dict(
            1 => "tensor_source", 2 => "tensor_target_current",
            3 => "indexed_unused_initial_scope", 4 => "indexed_unused_initial_scope",
            5 => "indexed_unused_initial_scope", 6 => "indexed_unused_initial_scope",
            7 => "phi_source", 8 => "phi_target",
        )[key[2]]
        row[:role] == approved_role && isabspath(row[:root]) || error("N10 cache role/root invalid")
        basename(row[:state_file]) == row[:state_file] && basename(row[:metadata_file]) == row[:metadata_file] ||
            error("N10 cache file is not a basename")
        is_sha256_20260905(row[:state_sha256]) && is_sha256_20260905(row[:metadata_sha256]) ||
            error("N10 cache hash is invalid")
        parse(Int, row[:basis_dim]) > 0 && parse(Int, row[:state_count]) == 50 || error("N10 cache dimension/count invalid")
        residual = finite_number_20260905(row, :max_h_residual)
        norm_error = finite_number_20260905(row, :max_state_norm_error)
        0 <= residual <= 5e-7 || error("N10 cache residual gate failed")
        0 <= norm_error <= 1e-8 || error("N10 cache norm gate failed")
        row[:payload_status] == "hash_schema_state_identity_validated" || error("N10 cache schema/hash status invalid")
    end
    return Dict((row[:cache_kind], parse(Int, row[:sector_index])) => row for row in rows)
end

function validate_projected_csv_20260905(path, nm)
    row = read_one_csv_row_20260905(path)
    required = (
        :model_id, :nm, :status, :normalization, :k2_threshold,
        :f_phi_phi_s_projected, :f_phi_phi_j_projected,
        :f_phi_phi_t_projected, :f_phi_phi_stress_projected,
        :f_phi_phi_tprime_projected, :f_phi_phi_tprime_projected_back,
        :max_projection_norm_error, :max_projection_orthogonality_error,
        :max_k2_subspace_residual, :tprime_transform_relative_error,
        :max_ope_conjugacy_error, :max_direct_transform_relative_error,
        :signed_normalization_real, :signed_normalization_imag,
        :signed_s_amplitude_real, :signed_s_amplitude_imag,
        :signed_j_amplitude_real, :signed_j_amplitude_imag,
        :signed_t_amplitude_real, :signed_t_amplitude_imag,
        :signed_tprime_amplitude_real, :signed_tprime_amplitude_imag,
        :max_h_residual,
    )
    require_fields_20260905(row, required)
    row[:model_id] == DQCP_KK_MODEL_ID_20260905 || error("wrong model_id")
    parse(Int, row[:nm]) == nm || error("wrong N in projected OPE")
    row[:status] in ("dqcp_projected_ope_validated", "dqcp_cached_projected_ope_validated") ||
        error("projected OPE status is not validated")
    row[:normalization] == "paper_unit_2pt" || error("wrong OPE normalization")
    finite_number_20260905(row, :k2_threshold) == 0.25 || error("wrong K2 threshold")
    for field in (
        :f_phi_phi_s_projected, :f_phi_phi_j_projected,
        :f_phi_phi_t_projected, :f_phi_phi_stress_projected,
        :f_phi_phi_tprime_projected, :f_phi_phi_tprime_projected_back,
    )
        finite_number_20260905(row, field) >= 0 || error("negative magnitude $field")
    end
    finite_number_20260905(row, :max_projection_norm_error) <= 1e-10 ||
        error("projection norm gate failed")
    finite_number_20260905(row, :max_projection_orthogonality_error) <= 1e-10 ||
        error("projection orthogonality gate failed")
    finite_number_20260905(row, :max_k2_subspace_residual) <= 1e-10 ||
        error("K2 subspace gate failed")
    finite_number_20260905(row, :tprime_transform_relative_error) <= 1e-10 ||
        error("Tprime transform gate failed")
    finite_number_20260905(row, :max_ope_conjugacy_error) <= 1e-8 ||
        error("OPE conjugacy gate failed")
    finite_number_20260905(row, :max_direct_transform_relative_error) <= 1e-10 ||
        error("direct/transformed contraction gate failed")
    for field in (
        :signed_normalization_real, :signed_normalization_imag,
        :signed_s_amplitude_real, :signed_s_amplitude_imag,
        :signed_j_amplitude_real, :signed_j_amplitude_imag,
        :signed_t_amplitude_real, :signed_t_amplitude_imag,
        :signed_tprime_amplitude_real, :signed_tprime_amplitude_imag,
    )
        finite_number_20260905(row, field)
    end
    residual = finite_number_20260905(row, :max_h_residual)
    0 <= residual <= 5e-7 ||
        error("absolute H residual gate failed")
    return row
end

function validate_projection_artifact_20260905(path, nm)
    isfile(path) && !islink(path) && filesize(path) > 0 || error("missing projection artifact")
    projected = open(deserialize, path)
    projected.schema_version == DQCP_KK_SCHEMA_VERSION_20260905 || error("wrong projection schema")
    projected.model_id == DQCP_KK_MODEL_ID_20260905 && projected.nm == nm || error("wrong projection identity")
    projected.scalar_wigner_eckart_factor == 3.0 || error("wrong scalar K2 convention")
    requirements = Dict(:singlet => 2, :vector => 1, :tensor => 2)
    for (channel, required) in requirements
        modes = getproperty(projected.channels, channel)
        length(modes) >= required || error("insufficient projected $channel modes")
        mode_indices = sort([mode.mode_index for mode in modes])
        mode_indices == collect(1:length(modes)) || error("$channel projection mode indices are not contiguous")
        reference_indices = first(modes).raw_state_indices
        for mode in modes
            length(mode.raw_state_indices) == length(mode.coefficients) > 0 ||
                error("projection coefficient/index mismatch")
            length(unique(mode.raw_state_indices)) == length(mode.raw_state_indices) ||
                error("duplicated projection raw-state index")
            mode.raw_state_indices == reference_indices ||
                error("$channel projected modes do not share one ordered raw-state basis")
            all(isfinite, real.(mode.coefficients)) && all(isfinite, imag.(mode.coefficients)) ||
                error("nonfinite projection coefficient")
            abs(norm(mode.coefficients) - 1) <= 1e-10 || error("projection coefficient norm gate failed")
            isfinite(mode.energy) && isfinite(mode.energy_variance) && mode.energy_variance >= 0 &&
                isfinite(mode.k2) ||
                error("nonfinite projected mode diagnostic")
            mode.k2 >= -1e-10 || error("negative projected K2")
        end
        coefficients = hcat((ComplexF64.(mode.coefficients) for mode in modes)...)
        gram_error = norm(coefficients' * coefficients - I)
        gram_error <= 1e-10 ||
            error("$channel projection coefficient Gram orthogonality gate failed")
    end
    return projected
end

function validate_n9_20260905(root)
    for name in (
        "summary.csv", "k2_spectrum.csv", "k2_sensitivity.csv", "generator_coefficients.csv",
        "sector_diagnostics.csv", "projection_coefficients.jls", "projected_ope.csv",
    )
        path = joinpath(root, name)
        isfile(path) && !islink(path) && filesize(path) > 0 || error("missing N9 output $name")
    end
    validate_k2_tables_20260905(root, 9)
    validate_generator_table_20260905(root)
    validate_summary_gates_20260905(root, 9)
    validate_n9_sectors_20260905(root)
    validate_projection_artifact_20260905(joinpath(root, "projection_coefficients.jls"), 9)
    row = validate_projected_csv_20260905(joinpath(root, "projected_ope.csv"), 9)
    println("VALID N9 projected OPE max_H_residual=$(row[:max_h_residual])")
end

function validate_zero_20260905(root, sector_index)
    sector_index in (1, 2, 13) || error("zero validator sector must be 1, 2, or 13")
    state_path = joinpath(root, "zero_sector_$(lpad(sector_index, 2, '0'))_states.jls")
    metadata_path = joinpath(root, "zero_sector_$(lpad(sector_index, 2, '0')).csv")
    for path in (state_path, metadata_path)
        isfile(path) && !islink(path) && filesize(path) > 0 || error("missing zero-cache output $path")
    end
    payload = open(deserialize, state_path)
    payload.schema_version == DQCP_KK_SCHEMA_VERSION_20260905 || error("wrong zero schema")
    payload.model_id == DQCP_KK_MODEL_ID_20260905 || error("wrong zero model")
    payload.cache_kind == "zero" || error("wrong zero cache kind")
    payload.nm == 10 && payload.nf == 4 && payload.ne == 20 || error("wrong zero model size")
    payload.u0 == 1.0 && payload.v0 == -0.9437 || error("wrong zero Hamiltonian")
    payload.sector_index == sector_index || error("wrong zero sector")
    payload.sector == zero_sector_labels_20260905(sector_index) || error("wrong zero labels")
    payload.state_count == 50 && length(payload.levels) == 50 || error("zero cache is not fifty states")
    0 <= payload.max_h_residual <= 5e-7 || error("zero absolute H residual gate failed")
    0 <= payload.max_state_norm_error <= 1e-8 || error("zero state normalization gate failed")
    indices = [level.state_index for level in payload.levels]
    sort(indices) == collect(1:50) && length(unique(indices)) == 50 ||
        error("zero cache state indices are not unique contiguous 1:50")
    energies = [level.energy for level in payload.levels]
    issorted(energies) || error("zero cache energies are not sorted")
    all(level ->
        isfinite(level.energy) && isfinite(level.l2) && isfinite(level.c2) &&
        isfinite(level.h_residual) && 0 <= level.h_residual <= 5e-7 &&
        length(level.state) == payload.basis_dim &&
        all(isfinite, level.state), payload.levels,
    ) || error("invalid zero cached level")
    recomputed_norm_errors = [abs(norm(level.state) - 1) for level in payload.levels]
    recomputed_max_h = maximum(level.h_residual for level in payload.levels)
    isapprox(maximum(recomputed_norm_errors), payload.max_state_norm_error; atol=1e-14, rtol=1e-10) ||
        error("zero aggregate state-norm diagnostic mismatch")
    isapprox(recomputed_max_h, payload.max_h_residual; atol=1e-14, rtol=1e-10) ||
        error("zero aggregate H-residual diagnostic mismatch")
    metadata = read_one_csv_row_20260905(metadata_path)
    require_fields_20260905(metadata, (
        :schema_version, :model_id, :nm, :nf, :ne, :u0, :v0,
        :sector_index, :particle_hole, :cartan_x1, :cartan_x2,
        :exchange_x, :rotation_y, :basis_dim, :state_count,
        :max_h_residual, :max_state_norm_error, :states_file,
    ))
    parse(Int, metadata[:schema_version]) == payload.schema_version || error("metadata schema mismatch")
    metadata[:model_id] == payload.model_id || error("metadata model mismatch")
    parse(Int, metadata[:nm]) == 10 && parse(Int, metadata[:nf]) == 4 &&
        parse(Int, metadata[:ne]) == 20 || error("metadata nm/nf/ne mismatch")
    parse(Float64, metadata[:u0]) == 1.0 && parse(Float64, metadata[:v0]) == -0.9437 ||
        error("metadata Hamiltonian mismatch")
    parse(Int, metadata[:sector_index]) == sector_index || error("metadata sector mismatch")
    labels = zero_sector_labels_20260905(sector_index)
    (parse(Int, metadata[:particle_hole]), parse(Int, metadata[:cartan_x1]),
     parse(Int, metadata[:cartan_x2]), parse(Int, metadata[:exchange_x]),
     parse(Int, metadata[:rotation_y])) == Tuple(values(labels)) || error("metadata labels mismatch")
    parse(Int, metadata[:basis_dim]) == payload.basis_dim || error("metadata basis mismatch")
    parse(Int, metadata[:state_count]) == 50 || error("metadata count mismatch")
    metadata_residual = finite_number_20260905(metadata, :max_h_residual)
    metadata_norm_error = finite_number_20260905(metadata, :max_state_norm_error)
    0 <= metadata_residual <= 5e-7 || error("metadata residual gate failed")
    0 <= metadata_norm_error <= 1e-8 || error("metadata norm gate failed")
    isapprox(metadata_residual, payload.max_h_residual; atol=1e-14, rtol=1e-10) ||
        error("metadata H-residual aggregate mismatch")
    isapprox(metadata_norm_error, payload.max_state_norm_error; atol=1e-14, rtol=1e-10) ||
        error("metadata norm aggregate mismatch")
    metadata[:states_file] == basename(state_path) || error("metadata states_file mismatch")
    println("VALID zero cache sector=$sector_index basis_dim=$(payload.basis_dim)")
end

function validate_n10_cached_20260905(root)
    for name in (
        "summary.csv", "k2_spectrum.csv", "k2_sensitivity.csv",
        "generator_coefficients.csv", "sector_diagnostics.csv",
        "projected_ope.csv", "projection_coefficients.jls",
        "cache_index.tsv", "cache_validation.csv",
    )
        path = joinpath(root, name)
        isfile(path) && !islink(path) && filesize(path) > 0 || error("missing N10 output $name")
    end
    index_records = read_cache_index_20260905(joinpath(root, "cache_index.tsv"); verify_hashes=true)
    validate_k2_tables_20260905(root, 10)
    validate_generator_table_20260905(root)
    validate_summary_gates_20260905(root, 10)
    cache_rows = validate_n10_cache_table_20260905(joinpath(root, "cache_validation.csv"))
    sector_rows = validate_n10_cache_table_20260905(joinpath(root, "sector_diagnostics.csv"))
    Set(keys(cache_rows)) == Set(keys(sector_rows)) || error("N10 cache/sector diagnostic keys differ")
    for key in keys(cache_rows)
        left, right = cache_rows[key], sector_rows[key]
        for field in (
            :role, :root, :state_file, :state_sha256, :metadata_file,
            :metadata_sha256, :basis_dim, :state_count, :max_h_residual,
            :max_state_norm_error, :payload_status,
        )
            left[field] == right[field] || error("N10 cache/sector diagnostics disagree for $key field $field")
        end
    end
    index_by_key = Dict((record.cache_kind, record.sector_index) => record for record in index_records)
    Set(keys(cache_rows)) == Set(keys(index_by_key)) || error("N10 diagnostics/cache-index keys differ")
    for key in keys(cache_rows)
        diagnostic, record = cache_rows[key], index_by_key[key]
        for field in (
            :role, :root, :state_file, :state_sha256, :metadata_file, :metadata_sha256,
        )
            diagnostic[field] == string(getproperty(record, field)) ||
                error("N10 diagnostic/cache-index provenance disagrees for $key field $field")
        end
    end
    projected = validate_projection_artifact_20260905(joinpath(root, "projection_coefficients.jls"), 10)
    row = validate_projected_csv_20260905(joinpath(root, "projected_ope.csv"), 10)
    require_fields_20260905(row, (
        :cache_index_sha256, :max_k2_hermiticity_error,
        :minimum_k2_eigenvalue, :max_direct_transform_relative_error,
    ))
    row[:cache_index_sha256] == sha256_file_20260905(joinpath(root, "cache_index.tsv")) ||
        error("cache-index provenance mismatch")
    finite_number_20260905(row, :max_k2_hermiticity_error) <= 1e-12 ||
        error("K2 Hermiticity gate failed")
    finite_number_20260905(row, :minimum_k2_eigenvalue) >= -1e-10 ||
        error("K2 positivity gate failed")
    finite_number_20260905(row, :max_direct_transform_relative_error) <= 1e-10 ||
        error("direct/transformed contraction gate failed")
    println("VALID N10 cache-aware projected OPE cache_index=$(row[:cache_index_sha256])")
end

function validator_main_20260905(args=ARGS)
    length(args) in (2, 3) || error("usage: validator KIND RUN_ROOT [SECTOR]")
    kind, root = args[1], abspath(args[2])
    isdir(root) && !islink(root) || error("invalid run root: $root")
    kind == "n9" && return validate_n9_20260905(root)
    kind == "zero" && length(args) == 3 || kind != "zero" || error("zero requires SECTOR")
    kind == "zero" && return validate_zero_20260905(root, parse(Int, args[3]))
    kind == "n10_cached" && return validate_n10_cached_20260905(root)
    error("unknown validation kind: $kind")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && validator_main_20260905()
