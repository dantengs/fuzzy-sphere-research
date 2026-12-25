"""
N=8 DQCP all-tuple, all-exact-L regression against the pre-Kimi 240-row table.

This is a cluster-example-only batch entry point. It requires SLURM_JOB_ID,
N8_CLUSTER_NAME=cluster-example, and matching SLURM_CLUSTER_NAME and
N8_SLURM_CONFIG_CLUSTER values. Both Slurm names must normalize to the audited
internal name `bootstrapcluster`; `cluster-example` is only the canonical project
marker, not a Slurm name. The wrapper requires and preserves Slurm's existing
SLURM_CLUSTER_NAME rather than synthesizing it. No N=8 solve is run while this
file is included or inspected.

Usage on cluster-example: launch through the N=8 Slurm wrapper. Slurm supplies the
runtime `SLURM_CLUSTER_NAME`; the wrapper validates it against `scontrol` and
leaves it unchanged, while exporting the canonical name and captured config
name separately. Direct invocation must receive those same verified values.
  julia --project=. --threads="\$SLURM_CPUS_PER_TASK" \
    experiments/n8_legacy_regression.jl /shared/input/n8_spectrum_sector_states.csv \
    /shared/scratch/\$USER/n8_legacy

Suggested SLURM shape: one task, one process, allocated Julia threads, and
tuple/L branches processed serially to limit concurrent memory use. Set the
partition, time, and memory request according to cluster-example policy; keep the
CSV input on shared read-only storage and the output root on job scratch. Each
run creates a unique job-scoped directory and refuses to overwrite it.

The script computes only the legacy q=(0,0) discrete-character sectors. It
matches all 20 tuples × 12 raw rows (240 total) after enumerating every
parity-compatible integer L from 0 through the N=8 bound L=32. Atlas 20×72
coverage and the separate q=(1,1) K/OPE request set are reported separately.
The archived q11 diagnostics and derived K2/OPE references are recorded, but
the archived q11 CSVs have no per-state H-spectrum table, although the legacy
source can export those levels from `run(return_context=true)`; the all-ell
q11 global-sector run/export remains a separate unimplemented gate here. This
script never claims q11 spectral matching or overall N=8 physical acceptance.
"""

include(joinpath(@__DIR__, "n8_pipeline.jl"))
include(joinpath(@__DIR__, "n8_cluster_identity.jl"))
include(joinpath(@__DIR__, "n8_l2_witness.jl"))

using LinearAlgebra
using TOML
using Dates
using SHA
using Serialization

const N8_LEGACY_SCHEMA_VERSION = N8_PIPELINE_SCHEMA_VERSION
const N8_LEGACY_MODEL = "dqcp"
const N8_LEGACY_N = 8
const N8_LEGACY_U = 1.0
const N8_LEGACY_THETA = -0.8904
const N8_LEGACY_TARGET_STATES = 12
const N8_LEGACY_LMAX = 32
const N8_LEGACY_EXPECTED_CSV_SHA256 = "2855f26b1a103ab1c78e4ffd0610f94af6c05d532e79da6ecbf8f7f290562838"

const N8_LEGACY_CHARACTER_TRIPLES = (
    (-1, -1, -1),
    (-1, -1,  1),
    ( 1, -1,  0),
    ( 1,  1, -1),
    ( 1,  1,  1),
)

legacy_tuple_id(q::NTuple{5,Int}) = "PH$(q[1])_C1$(q[2])_C2$(q[3])_X$(q[4])_Ry$(q[5])"
legacy_tuple_record(q::NTuple{5,Int}) = Dict{String,Any}(
    "particle_hole" => q[1], "cartan_x1" => q[2], "cartan_x2" => q[3],
    "exchange_x" => q[4], "rotation_y" => q[5])
legacy_tuple_key(ph, c1, c2, x, ry) = (Int(ph), Int(c1), Int(c2), Int(x), Int(ry))

function expected_legacy_tuples()
    NTuple{5,Int}[(ph, c1, c2, x, ry)
        for ph in (-1, 1)
        for (c1, c2, x) in N8_LEGACY_CHARACTER_TRIPLES
        for ry in (-1, 1)]
end

function split_csv_record(line::AbstractString)
    bytes = codeunits(chomp(line))
    cells = String[]
    buffer = IOBuffer()
    quoted = false
    i = 1
    while i <= length(bytes)
        byte = bytes[i]
        if byte == 0x22
            if quoted && i < length(bytes) && bytes[i + 1] == 0x22
                write(buffer, 0x22)
                i += 1
            else
                quoted = !quoted
            end
        elseif byte == 0x2c && !quoted
            push!(cells, String(take!(buffer)))
        else
            write(buffer, byte)
        end
        i += 1
    end
    quoted && error("unterminated quoted CSV field")
    push!(cells, String(take!(buffer)))
    strip.(cells)
end

function read_csv_table(path::AbstractString)
    lines = readlines(path)
    isempty(lines) && error("legacy CSV is empty: $path")
    headers = split_csv_record(first(lines))
    headers[1] = replace(headers[1], "\ufeff" => "")
    length(unique(headers)) == length(headers) || error("legacy CSV has duplicate column names")
    rows = Dict{String,String}[]
    for (data_row_index, line) in enumerate(lines[2:end])
        line_number = data_row_index + 1 # data starts at physical CSV line 2
        isempty(strip(line)) && continue
        values = split_csv_record(line)
        length(values) == length(headers) ||
            error("legacy CSV row $line_number has $(length(values)) fields; expected $(length(headers))")
        push!(rows, Dict(headers[i] => values[i] for i in eachindex(headers)))
    end
    headers, rows
end

function required_float(row, key)
    haskey(row, key) || error("legacy CSV is missing required column '$key'")
    value = parse(Float64, row[key])
    isfinite(value) || error("legacy field $key must be finite")
    value
end

function required_int(row, key)
    value = required_float(row, key)
    nearest = round(Int, value)
    abs(value - nearest) <= 1e-10 || error("legacy field $key is not integral: $(row[key])")
    nearest
end

struct LegacyN8State
    physical_tuple::NTuple{5,Int}
    source_rank::Int
    ell::Int
    so5_rep::String
    c2_label::Int
    c2_raw::Float64
    l2_raw::Float64
    energy::Float64
    zero_weight_multiplicity::Int
end

function read_legacy_spectrum(path::AbstractString)
    source_sha256 = bytes2hex(sha256(read(path)))
    source_sha256 == N8_LEGACY_EXPECTED_CSV_SHA256 || error(
        "legacy raw240 SHA256 mismatch; expected frozen pre-Kimi input " *
        "$(N8_LEGACY_EXPECTED_CSV_SHA256), got $source_sha256")
    headers, rows = read_csv_table(path)
    required = ("nm", "u0", "v0", "calibration", "rank", "energy", "l2", "ell", "c2",
                "so5_rep", "particle_hole", "cartan_x1", "cartan_x2", "exchange_x",
                "rotation_y", "zero_weight_multiplicity")
    missing = filter(name -> !(name in headers), required)
    isempty(missing) || error("legacy CSV lacks required fields: $(join(missing, ", "))")
    isempty(rows) && error("legacy CSV contains no state rows")

    by_tuple = Dict{NTuple{5,Int},Vector{LegacyN8State}}()
    representations_by_c2 = Dict{Int,Set{String}}()
    ranks = Set{Int}()
    for (row_index, row) in enumerate(rows)
        required_int(row, "nm") == N8_LEGACY_N || error("row $row_index is not an N=8 record")
        abs(required_float(row, "u0") - N8_LEGACY_U) <= 1e-12 ||
            error("legacy row $row_index has u0 inconsistent with the N8 request")
        abs(required_float(row, "v0") - N8_LEGACY_THETA) <= 1e-12 ||
            error("legacy row $row_index has v0 inconsistent with theta=$N8_LEGACY_THETA")
        row["calibration"] == "current" || error("legacy row $row_index has non-current calibration")

        ell = required_int(row, "ell")
        0 <= ell <= N8_LEGACY_LMAX || error("legacy ell=$ell is outside the N8 exact-L bound")
        l2 = required_float(row, "l2")
        abs(l2 - ell * (ell + 1)) <= N8_PHYSICS_ACCEPTANCE.l2_match_tol ||
            error("legacy row $row_index has inconsistent ell/L2")
        c2_raw = required_float(row, "c2")
        c2_label = try
            n8_casimir_label(c2_raw)
        catch err
            error("legacy row $row_index has nonintegral SO(5) C2=$c2_raw: $(sprint(showerror, err))")
        end
        rep = strip(row["so5_rep"])
        isempty(rep) && error("legacy row $row_index has no SO(5) representation label")
        push!(get!(representations_by_c2, c2_label, Set{String}()), rep)

        tuple = legacy_tuple_key(required_int(row, "particle_hole"),
            required_int(row, "cartan_x1"), required_int(row, "cartan_x2"),
            required_int(row, "exchange_x"), required_int(row, "rotation_y"))
        tuple[1] in (-1, 1) || error("invalid particle-hole character in legacy tuple $tuple")
        tuple[2] in (-1, 1) || error("invalid first Cartan character in legacy tuple $tuple")
        tuple[3] in (-1, 1) || error("invalid second Cartan character in legacy tuple $tuple")
        tuple[4] in (-1, 0, 1) || error("invalid exchange character in legacy tuple $tuple")
        tuple[5] in (-1, 1) || error("invalid rotation character in legacy tuple $tuple")
        (-1)^ell == tuple[5] || error("legacy row $row_index has L parity inconsistent with Ry")

        source_rank = required_int(row, "rank")
        source_rank in ranks && error("legacy CSV repeats global rank $source_rank")
        push!(ranks, source_rank)
        multiplicity = required_int(row, "zero_weight_multiplicity")
        multiplicity > 0 || error("legacy zero_weight_multiplicity must be positive")
        state = LegacyN8State(tuple, source_rank, ell, rep, c2_label, c2_raw, l2,
            required_float(row, "energy"), multiplicity)
        push!(get!(by_tuple, tuple, LegacyN8State[]), state)
    end

    expected = Set(expected_legacy_tuples())
    Set(keys(by_tuple)) == expected || begin
        missing_tuples = sort!(collect(setdiff(expected, Set(keys(by_tuple)))); by=legacy_tuple_id)
        extra_tuples = sort!(collect(setdiff(Set(keys(by_tuple)), expected)); by=legacy_tuple_id)
        error("legacy tuple inventory mismatch; missing=$(legacy_tuple_id.(missing_tuples)), extra=$(legacy_tuple_id.(extra_tuples))")
    end
    length(rows) == 20 * N8_LEGACY_TARGET_STATES ||
        error("legacy CSV has $(length(rows)) rows; expected 240")
    for tuple in expected_legacy_tuples()
        count = length(by_tuple[tuple])
        count == N8_LEGACY_TARGET_STATES ||
            error("legacy tuple $(legacy_tuple_id(tuple)) has $count rows; expected 12")
        sort!(by_tuple[tuple]; by=state -> (state.energy, state.source_rank))
    end
    ambiguous = Dict(c2 => sort!(collect(reps)) for (c2, reps) in representations_by_c2 if length(reps) != 1)
    isempty(ambiguous) || error("SO(5) C2-to-representation map is ambiguous in legacy data: $ambiguous")
    rep_by_c2 = Dict(c2 => only(reps) for (c2, reps) in representations_by_c2)
    by_tuple, rep_by_c2, Dict{String,Any}(
        "source_sha256" => source_sha256,
        "row_count" => length(rows), "tuple_count" => length(by_tuple),
        "rows_per_tuple" => N8_LEGACY_TARGET_STATES,
        "source_rank_count" => length(ranks), "source_rank_min" => minimum(ranks),
        "source_rank_max" => maximum(ranks),
        "representation_map_by_C2" => Dict(string(c2) => rep for (c2, rep) in rep_by_c2))
end

function cluster_stop(energies::AbstractVector, first_count::Int, tolerance::Real)
    isempty(energies) && return 0
    stop = min(first_count, length(energies))
    while stop < length(energies) && abs(energies[stop + 1] - energies[stop]) <= tolerance
        stop += 1
    end
    stop
end

function cluster_start(energies::AbstractVector, stop::Int, tolerance::Real)
    start = stop
    while start > 1 && abs(energies[start] - energies[start - 1]) <= tolerance
        start -= 1
    end
    start
end

function energy_clusters(states, energy_of; tolerance=N8_PHYSICS_ACCEPTANCE.energy_cluster_tol)
    ordered = sort(collect(states); by=energy_of)
    clusters = Vector{Vector{eltype(ordered)}}()
    for state in ordered
        if isempty(clusters) || abs(energy_of(state) - energy_of(last(clusters[end]))) > tolerance
            push!(clusters, [state])
        else
            push!(clusters[end], state)
        end
    end
    clusters
end

function expected_branch_characters(tuple::NTuple{5,Int}, ell::Int)
    ph, c1, c2, exchange_x, rotation_y = tuple
    (-1)^ell == rotation_y || error("internal tuple/L parity mismatch")
    (; C=ph * rotation_y, X1=c1, X2=c2,
       X=exchange_x == 0 ? nothing : exchange_x)
end

const N8_LEGACY_L2_BOUND_KIND =
    "floating_point_full_exact_L_operator_bound_estimate_not_measured_scalar_or_interval_certificate"

function l2_runner_fail_closed(status::AbstractString, reason::AbstractString;
                               retained_state_count::Int=0,
                               retained_state_dimensions_verified::Bool=false,
                               retained_states_finite::Bool=false,
                               retained_state_norms_verified::Bool=false,
                               retained_state_gram_verified::Bool=false,
                               retained_state_max_norm_error::Real=Inf,
                               retained_state_gram_defect::Real=Inf)
    (; l2_operator_bound_status=String(status),
       l2_operator_bound_estimate=Inf,
       l2_operator_bound_tolerance=N8_PHYSICS_ACCEPTANCE.l2_residual_tol,
       l2_operator_bound_kind=N8_LEGACY_L2_BOUND_KIND,
       l2_isometry_gram_defect_estimate=Inf,
       l2_isometry_tolerance=N8_PHYSICS_ACCEPTANCE.gram_tol,
       l2_measured_scalar_status="not_measured",
       actual_state_space_binding_verified=false,
       l2_retained_state_count=retained_state_count,
       l2_retained_state_dimensions_verified=retained_state_dimensions_verified,
       l2_retained_states_finite=retained_states_finite,
       l2_retained_state_norms_verified=retained_state_norms_verified,
       l2_retained_state_gram_verified=retained_state_gram_verified,
       l2_retained_state_max_norm_error=Float64(retained_state_max_norm_error),
       l2_retained_state_gram_defect=Float64(retained_state_gram_defect),
       l2_cache_used=false,
       l2_binding_identity=Dict{String,Any}(),
       l2_runner_source_sha256=Dict{String,String}(),
       l2_factor_source_sha256=Dict{String,String}(),
       l2_failure_reason=String(reason))
end

function _n8_l2_file_sha256(path::AbstractString)
    isfile(path) || throw(ArgumentError("required L2 runner source is missing: $path"))
    bytes2hex(SHA.sha256(read(path)))
end

function _n8_l2_serialized_sha256(value)
    io = IOBuffer()
    Serialization.serialize(io, value)
    bytes2hex(SHA.sha256(take!(io)))
end

function _n8_l2_matrix_sha256(A::AbstractMatrix{Float64})
    # Hash raw column-major bytes without copying the full state matrix into a
    # second serialized payload. Shape and element type are included separately.
    byte_hash = bytes2hex(SHA.sha256(reinterpret(UInt8, vec(A))))
    bytes2hex(SHA.sha256(codeunits("Float64 $(size(A)) $byte_hash")))
end

function _n8_l2_runner_source_hashes()
    so5_source = dirname(pathof(SO5DQCP))
    Dict{String,String}(
        "legacy_runner_action_verify_full_solve_legacy_branch" =>
            _n8_l2_file_sha256(joinpath(@__DIR__, "n8_legacy_regression.jl")),
        "pipeline_lift_state_columns" =>
            _n8_l2_file_sha256(joinpath(@__DIR__, "n8_pipeline.jl")),
        "so5_symmetry_treecg_and_compact_isometry" =>
            _n8_l2_file_sha256(joinpath(so5_source, "symmetry.jl")),
        "factorized_l2_witness" =>
            _n8_l2_file_sha256(joinpath(@__DIR__, "n8_l2_witness.jl")))
end

function _n8_l2_sector_and_state_identity(sector::SO5DQCP.BlockLazySector,
                                           isometry, V::AbstractMatrix{Float64},
                                           Vfull::AbstractMatrix{Float64})
    isometry isa SO5DQCP.OrbitIsometry || throw(ArgumentError(
        "production L2 binding requires the actual SO5DQCP OrbitIsometry"))
    channel_rows = [(SO5DQCP.channel_key(c), c.offset,
                     SO5DQCP.channel_size(c), c.m1, c.m3, c.m2, c.m4)
                    for c in sector.channels]
    channel_sha256 = _n8_l2_serialized_sha256(channel_rows)
    isometry_payload = (isometry.full_dimension, isometry.compact_dimension,
        isometry.full_to_compact,
        [(orbit.full_ranges, orbit.compact_range, orbit.q) for orbit in isometry.orbits])
    isometry_sha256 = _n8_l2_serialized_sha256(isometry_payload)
    runner_sources = _n8_l2_runner_source_hashes()
    binding = Dict{String,Any}(
        "model" => "dqcp",
        "N" => sector.N, "q1" => sector.q1, "q2" => sector.q2,
        "two_L" => sector.two_L, "full_dimension" => sector.dim,
        "channel_count" => length(sector.channels),
        "channel_key_offset_multiplicity_sha256" => channel_sha256,
        "compact_isometry_type" => string(typeof(isometry)),
        "compact_dimension" => isometry.compact_dimension,
        "compact_isometry_sha256" => isometry_sha256,
        "compact_retained_state_columns_sha256" => _n8_l2_matrix_sha256(V),
        "lifted_retained_state_columns_sha256" => _n8_l2_matrix_sha256(Vfull),
        "retained_state_count" => size(Vfull, 2),
        "runner_source_sha256" => runner_sources,
        "binding_verification_scope" =>
            "runtime_sector_state_and_source_identity_checks_hashes_are_provenance_only",
        "factorized_report_production_mapping_verified" => false,
        "identity_hashes_are_provenance_only_not_mathematical_proof" => true)
    (; binding, runner_sources)
end

function _n8_l2_action_bound(sector, isometry, V::AbstractMatrix{Float64},
                             Vfull::AbstractMatrix{Float64}, norm_errors,
                             orthogonality_defect::Real, orthogonality_tol::Real)
    state_count = size(V, 2)
    dimensions_verified = size(Vfull, 2) == state_count &&
        size(V, 1) == getproperty(isometry, :compact_dimension) &&
        size(Vfull, 1) == length(sector)
    states_finite = all(isfinite, V) && all(isfinite, Vfull)
    max_norm_error = maximum(norm_errors; init=0.0)
    norms_verified = isfinite(max_norm_error) && max_norm_error <= orthogonality_tol
    gram_verified = isfinite(orthogonality_defect) &&
        orthogonality_defect <= orthogonality_tol

    sector isa SO5DQCP.BlockLazySector || return l2_runner_fail_closed(
        "failed_closed_non_BlockLazySector",
        "full action was not supplied a production SO5DQCP.BlockLazySector";
        retained_state_count=state_count, retained_state_dimensions_verified=dimensions_verified,
        retained_states_finite=states_finite, retained_state_norms_verified=norms_verified,
        retained_state_gram_verified=gram_verified,
        retained_state_max_norm_error=max_norm_error,
        retained_state_gram_defect=orthogonality_defect)
    dimensions_verified || return l2_runner_fail_closed(
        "failed_closed_retained_state_dimension_mismatch",
        "compact or lifted retained-state dimensions do not match the actual sector";
        retained_state_count=state_count, retained_states_finite=states_finite,
        retained_state_norms_verified=norms_verified,
        retained_state_gram_verified=gram_verified,
        retained_state_max_norm_error=max_norm_error,
        retained_state_gram_defect=orthogonality_defect)
    states_finite || return l2_runner_fail_closed(
        "failed_closed_nonfinite_retained_state",
        "at least one retained compact or lifted state is nonfinite";
        retained_state_count=state_count, retained_state_dimensions_verified=true,
        retained_state_norms_verified=norms_verified,
        retained_state_gram_verified=gram_verified,
        retained_state_max_norm_error=max_norm_error,
        retained_state_gram_defect=orthogonality_defect)
    norms_verified && gram_verified || return l2_runner_fail_closed(
        "failed_closed_retained_state_norm_or_gram",
        "retained lifted-state norm or full Gram check exceeds the configured tolerance";
        retained_state_count=state_count, retained_state_dimensions_verified=true,
        retained_states_finite=true, retained_state_norms_verified=norms_verified,
        retained_state_gram_verified=gram_verified,
        retained_state_max_norm_error=max_norm_error,
        retained_state_gram_defect=orthogonality_defect)
    state_count > 0 || return l2_runner_fail_closed(
        "failed_closed_no_retained_states",
        "there is no actual lifted state to bind to the full-space estimate";
        retained_state_count=state_count, retained_state_dimensions_verified=true,
        retained_states_finite=true, retained_state_norms_verified=true,
        retained_state_gram_verified=true,
        retained_state_max_norm_error=max_norm_error,
        retained_state_gram_defect=orthogonality_defect)

    factor = try
        N8L2Witness.measure_factorized_l2_witness(sector, view(Vfull, :, 1);
            residual_tolerance=N8_PHYSICS_ACCEPTANCE.l2_residual_tol,
            isometry_tolerance=N8_PHYSICS_ACCEPTANCE.gram_tol)
    catch err
        err isa InterruptException && rethrow()
        return l2_runner_fail_closed("failed_closed_factor_estimate_error",
            sprint(showerror, err); retained_state_count=state_count,
            retained_state_dimensions_verified=true, retained_states_finite=true,
            retained_state_norms_verified=true, retained_state_gram_verified=true,
            retained_state_max_norm_error=max_norm_error,
            retained_state_gram_defect=orthogonality_defect)
    end

    report_matches_sector = factor.N == sector.N && factor.q1 == sector.q1 &&
        factor.q2 == sector.q2 && factor.two_L == sector.two_L &&
        factor.coordinate_dimension == sector.dim && factor.explicit_vector_provided &&
        factor.channel_set_complete && factor.exact_channel_count == length(sector.channels) &&
        factor.expected_channel_count == length(sector.channels) &&
        factor.leaf_mask_partition_verified &&
        factor.channel_multiplicity_checks == 4 * length(sector.channels)
    report_matches_sector || return l2_runner_fail_closed(
        "failed_closed_factor_coverage_mismatch",
        "factorized estimate did not report complete coverage matching the supplied sector";
        retained_state_count=state_count, retained_state_dimensions_verified=true,
        retained_states_finite=true, retained_state_norms_verified=true,
        retained_state_gram_verified=true, retained_state_max_norm_error=max_norm_error,
        retained_state_gram_defect=orthogonality_defect)

    identity = try
        _n8_l2_sector_and_state_identity(sector, isometry, V, Vfull)
    catch err
        err isa InterruptException && rethrow()
        return l2_runner_fail_closed("failed_closed_identity_binding_error",
            sprint(showerror, err); retained_state_count=state_count,
            retained_state_dimensions_verified=true, retained_states_finite=true,
            retained_state_norms_verified=true, retained_state_gram_verified=true,
            retained_state_max_norm_error=max_norm_error,
            retained_state_gram_defect=orthogonality_defect)
    end
    factor_sources = Dict{String,String}(
        string(key) => string(value) for (key, value) in pairs(factor.source_sha256))

    (; l2_operator_bound_status=string(factor.status),
       l2_operator_bound_estimate=factor.normalized_residual_bound_estimate,
       l2_operator_bound_tolerance=factor.residual_tolerance,
       l2_operator_bound_kind=factor.evidence_kind,
       l2_isometry_gram_defect_estimate=factor.isometry_gram_defect_estimate,
       l2_isometry_tolerance=factor.isometry_tolerance,
       l2_measured_scalar_status="not_measured",
       actual_state_space_binding_verified=true,
       l2_retained_state_count=state_count,
       l2_retained_state_dimensions_verified=true,
       l2_retained_states_finite=true,
       l2_retained_state_norms_verified=true,
       l2_retained_state_gram_verified=true,
       l2_retained_state_max_norm_error=max_norm_error,
       l2_retained_state_gram_defect=Float64(orthogonality_defect),
       l2_cache_used=false,
       l2_binding_identity=identity.binding,
       l2_runner_source_sha256=identity.runner_sources,
       l2_factor_source_sha256=factor_sources,
       l2_failure_reason=join(factor.failures, "; "))
end

function _legacy_branch_gates_pass(guards_ok::Bool, verification)
    guards_ok && verification.numerical_status == "passed" &&
        verification.representation_status == "passed" &&
        verification.l2_operator_bound_status == "estimate_within_tolerance" &&
        verification.actual_state_space_binding_verified &&
        verification.l2_retained_state_dimensions_verified &&
        verification.l2_retained_states_finite &&
        verification.l2_retained_state_norms_verified &&
        verification.l2_retained_state_gram_verified
end

function action_verify_full(states, sector, isometry, full_h, full_c2, compact_dimension,
                            representation_by_c2; required_representation_count=length(states.E),
                            h_tol=N8_PHYSICS_ACCEPTANCE.h_residual_tol,
                            c2_tol=N8_PHYSICS_ACCEPTANCE.c2_residual_tol,
                            orthogonality_tol=N8_PHYSICS_ACCEPTANCE.gram_tol)
    V = states.V
    E = states.E
    full_dimension = length(sector)
    dimension_ok = size(V, 1) == compact_dimension && size(V, 2) == length(E) &&
        length(states.C2) == length(E) && length(states.residuals) == length(E) &&
        isometry.compact_dimension == compact_dimension
    real_state_storage_ok = eltype(V) === Float64
    action_types_ok = eltype(full_h) === Float64 && eltype(full_c2) === ComplexF64
    if !(dimension_ok && real_state_storage_ok && action_types_ok &&
         all(isfinite, E) && all(isfinite, V) && all(isfinite, states.C2))
        return merge((; numerical_status="failed", representation_status="failed",
            legacy_representation_mapping_status="not_available",
            dimension_ok, full_dimension_ok=false, finite_ok=false,
            real_state_storage_ok,
            norm_errors=fill(Inf, length(E)), orthogonality_defect=Inf,
            h_expectation_differences=fill(Inf, length(E)),
            h_absolute_residuals=fill(Inf, length(E)),
            c2_expectation_differences=fill(Inf, length(E)),
            c2_full_action_residuals=fill(Inf, length(E)),
            c2_labels=fill(typemin(Int), length(E)),
            casimir_label_errors=fill(Inf, length(E)), casimir_labels_ok=false,
            representations=fill("unavailable", length(E))),
            l2_runner_fail_closed("failed_closed_action_input_invalid",
                "full-action input dimensions, types, or finite-value checks failed";
                retained_state_count=length(E),
                retained_state_dimensions_verified=false,
                retained_states_finite=all(isfinite, E) && all(isfinite, V) &&
                    all(isfinite, states.C2)))
    end

    Vfull = lift_state_columns(isometry, V)
    action_dimension_ok = size(Vfull) == (full_dimension, length(E)) &&
        size(full_h) == (full_dimension, full_dimension) &&
        size(full_c2) == (full_dimension, full_dimension)
    lifted_state_finite = all(isfinite, Vfull)
    if !action_dimension_ok || eltype(Vfull) !== Float64 || !lifted_state_finite
        return merge((; numerical_status="failed", representation_status="failed",
            legacy_representation_mapping_status="not_available",
            dimension_ok, full_dimension_ok=action_dimension_ok, finite_ok=false,
            real_state_storage_ok,
            norm_errors=fill(Inf, length(E)), orthogonality_defect=Inf,
            h_expectation_differences=fill(Inf, length(E)),
            h_absolute_residuals=fill(Inf, length(E)),
            c2_expectation_differences=fill(Inf, length(E)),
            c2_full_action_residuals=fill(Inf, length(E)),
            c2_labels=fill(typemin(Int), length(E)),
            casimir_label_errors=fill(Inf, length(E)), casimir_labels_ok=false,
            representations=fill("unavailable", length(E))),
            l2_runner_fail_closed("failed_closed_lifted_state_invalid",
                "lift_state_columns produced invalid dimensions, type, or finite values";
                retained_state_count=length(E),
                retained_state_dimensions_verified=action_dimension_ok,
                retained_states_finite=lifted_state_finite))
    end

    state_count = length(E)
    norm_errors = Vector{Float64}(undef, state_count)
    h_expectations = Vector{Float64}(undef, state_count)
    c2_expectations = Vector{Float64}(undef, state_count)
    h_absolute_residuals = Vector{Float64}(undef, state_count)
    c2_labels = round.(Int, states.C2)
    casimir_label_errors = abs.(states.C2 .- c2_labels)
    casimir_labels_ok = all(isfinite, casimir_label_errors) &&
        maximum(casimir_label_errors; init=0.0) <= N8_PHYSICS_ACCEPTANCE.casimir_label_tol
    c2_full_action_residuals = Vector{Float64}(undef, state_count)
    h_expectation_imaginary = 0.0
    c2_expectation_imaginary = 0.0
    h_action = Vector{Float64}(undef, full_dimension)
    c2_input = Vector{ComplexF64}(undef, full_dimension)
    c2_action = Vector{ComplexF64}(undef, full_dimension)

    # Keep the O(D × k) state arrays, but stream H/C2 actions through reusable
    # O(D) vectors. Residual norms are accumulated in scalar loops so the
    # verifier never holds full HV, CV, and residual matrices simultaneously.
    gram = Vfull' * Vfull
    @inbounds for j in axes(gram, 1)
        gram[j, j] -= 1
    end
    orthogonality_defect = norm(gram)
    action_finite = true
    @inbounds for j in 1:state_count
        state = view(Vfull, :, j)
        norm_errors[j] = abs(norm(state) - 1)

        mul!(h_action, full_h, state)
        h_diagonal = dot(state, h_action)
        h_expectation_imaginary = max(h_expectation_imaginary, abs(imag(h_diagonal)))
        h_expectations[j] = real(h_diagonal)
        h_residual_sq = 0.0
        for row in 1:full_dimension
            value = h_action[row] - E[j] * state[row]
            h_residual_sq += abs2(value)
            action_finite &= isfinite(h_action[row])
        end
        h_absolute_residuals[j] = sqrt(h_residual_sq)

        c2_input .= state
        mul!(c2_action, full_c2, c2_input)
        c2_diagonal = dot(state, c2_action)
        c2_expectation_imaginary = max(c2_expectation_imaginary, abs(imag(c2_diagonal)))
        c2_expectations[j] = real(c2_diagonal)
        c2_residual_sq = 0.0
        for row in 1:full_dimension
            value = c2_action[row] - c2_labels[j] * state[row]
            c2_residual_sq += abs2(value)
            action_finite &= isfinite(c2_action[row])
        end
        c2_full_action_residuals[j] = sqrt(c2_residual_sq)
    end

    finite_ok = action_finite && all(isfinite, norm_errors) &&
        isfinite(orthogonality_defect) && all(isfinite, h_absolute_residuals) &&
        all(isfinite, c2_full_action_residuals)
    if !finite_ok
        return merge((; numerical_status="failed", representation_status="failed",
            legacy_representation_mapping_status="not_available",
            dimension_ok, full_dimension_ok=action_dimension_ok, finite_ok=false,
            real_state_storage_ok, norm_errors, orthogonality_defect,
            h_expectation_differences=fill(Inf, state_count), h_absolute_residuals,
            c2_expectation_differences=fill(Inf, state_count),
            c2_full_action_residuals, c2_labels, casimir_label_errors,
            casimir_labels_ok=false,
            representations=fill("unavailable", state_count)),
            l2_runner_fail_closed("failed_closed_full_action_nonfinite",
                "full H/C2 action or retained-state geometry contains nonfinite values";
                retained_state_count=state_count,
                retained_state_dimensions_verified=action_dimension_ok,
                retained_states_finite=all(isfinite, V) && all(isfinite, Vfull),
                retained_state_max_norm_error=maximum(norm_errors; init=0.0),
                retained_state_gram_defect=orthogonality_defect))
    end

    h_expectation_differences = abs.(h_expectations .- E)
    c2_expectation_differences = abs.(c2_expectations .- c2_labels)
    representations = [get(representation_by_c2, c2, "not_in_raw240_map_C2_$c2") for c2 in c2_labels]
    numerical_ok = all(isfinite, norm_errors) && isfinite(orthogonality_defect) &&
        all(isfinite, h_expectation_differences) && all(isfinite, h_absolute_residuals) &&
        h_expectation_imaginary <= h_tol &&
        maximum(norm_errors; init=0.0) <= orthogonality_tol &&
        orthogonality_defect <= orthogonality_tol &&
        maximum(h_expectation_differences; init=0.0) <= h_tol &&
        maximum(h_absolute_residuals; init=0.0) <= h_tol
    required_representation_count = clamp(required_representation_count, 0, length(c2_labels))
    required_labels = view(c2_labels, 1:required_representation_count)
    c2_action_ok = all(isfinite, c2_expectation_differences) && all(isfinite, c2_full_action_residuals) &&
        c2_expectation_imaginary <= c2_tol &&
        maximum(c2_expectation_differences; init=0.0) <= c2_tol &&
        maximum(c2_full_action_residuals; init=0.0) <= c2_tol
    representation_map_complete = all(haskey(representation_by_c2, c2) for c2 in required_labels)
    l2_action = _n8_l2_action_bound(sector, isometry, V, Vfull, norm_errors,
        orthogonality_defect, orthogonality_tol)
    merge((; numerical_status=numerical_ok ? "passed" : "failed",
       representation_status=c2_action_ok && casimir_labels_ok ? "passed" : "failed",
       legacy_representation_mapping_status=representation_map_complete ? "complete" :
           "incomplete_for_local_window_states_outside_raw240_map",
       dimension_ok, full_dimension_ok=action_dimension_ok,
       full_dimension, finite_ok=true, norm_errors, orthogonality_defect,
       h_expectation_imaginary, c2_expectation_imaginary,
       h_expectation_differences, h_absolute_residuals,
        c2_expectation_differences, c2_full_action_residuals,
        c2_labels, casimir_label_errors, casimir_labels_ok,
        representations, real_state_storage_ok), l2_action)
end

function toml_safe(x)
    x isa AbstractFloat && !isfinite(x) && return "not_available"
    x isa Symbol && return string(x)
    x isa NamedTuple && return Dict(string(k) => toml_safe(getproperty(x, k)) for k in keys(x))
    x isa AbstractDict && return Dict(string(k) => toml_safe(v) for (k, v) in x)
    x isa Tuple && return [toml_safe(v) for v in x]
    x isa AbstractArray && return [toml_safe(v) for v in x]
    x
end

function write_toml_atomic(path::AbstractString, data)
    temp = path * ".tmp"
    open(temp, "w") do io
        TOML.print(io, toml_safe(data); sorted=true)
    end
    mv(temp, path; force=true)
    path
end

function csv_escape(value)
    text_value = string(value)
    if occursin(',', text_value) || occursin('"', text_value) || occursin('\n', text_value) || occursin('\r', text_value)
        return "\"" * replace(text_value, "\"" => "\"\"") * "\""
    end
    text_value
end

function write_csv_atomic(path::AbstractString, headers, rows)
    temp = path * ".tmp"
    open(temp, "w") do io
        println(io, join(csv_escape.(headers), ','))
        for row in rows
            println(io, join((csv_escape(get(row, header, "")) for header in headers), ','))
        end
    end
    mv(temp, path; force=true)
    path
end

function empty_branch_result(tuple, ell, reason; full_dimension=0, compact_dimension=0,
                             q=(0, 0), physical_record=legacy_tuple_record(tuple),
                             sector_id=nothing, characters=nothing)
    chars = isnothing(characters) ? expected_branch_characters(tuple, ell) : characters
    branch_sector_id = isnothing(sector_id) ?
        "dqcp_N8_2L$(2ell)_q$(q[1])_$(q[2])_$(legacy_tuple_id(tuple))" : string(sector_id)
    record = Dict{String,Any}(
        "schema_version" => N8_LEGACY_SCHEMA_VERSION,
        "record_type" => "n8-legacy-exact-L-branch",
        "model" => N8_LEGACY_MODEL, "N" => N8_LEGACY_N,
        "u" => N8_LEGACY_U, "theta" => N8_LEGACY_THETA,
        "two_L" => 2ell, "L" => ell, "q" => collect(q),
        "physical_tuple" => physical_record,
        "sector_id" => branch_sector_id,
        "compact_characters" => Dict("C" => chars.C,
            "X1" => isnothing(chars.X1) ? "not_requested" : chars.X1,
            "X2" => isnothing(chars.X2) ? "not_requested" : chars.X2,
            "X" => isnothing(chars.X) ? "not_requested" : chars.X),
        "full_dimension" => full_dimension, "basis_dimension" => compact_dimension,
        "branch_status" => reason,
        "window_status" => reason, "window_evidence_grade" => "no_states",
        "published_state_count" => 0, "solved_state_count" => 0,
        "guard_state_count" => 0, "boundary_gap" => "not_available",
        "boundary_cluster_size" => 0, "solver_requested_method" => "not_run",
        "solver_actual_method" => "not_run", "states" => Any[])
    (; record, published=NamedTuple[], pass=true)
end

legacy_is_empty_branch_status(status) = status in
    ("empty_exact_L_sector", "no_states_in_compact_character")

function _record_exact_l_admission!(decision, model)
    println((stage="n8_exact_l_context_admission",
        N=model.N, two_L=model.two_L, q1=model.q1, q2=model.q2,
        max_states=model.max_states, threads=model.threads,
        model_complete=model.complete, model_reason=model.reason,
        dimension=model.dimension, casimir_companion_count=model.casimir_companion_count,
        casimir_plan_term_count=model.casimir_plan_term_count,
        peak_phase=model.peak_phase, peak_bytes=model.peak_bytes,
        phase_components=model.phase_components,
        admitted_array_components=decision.array_components,
        missing_components=model.missing_components,
        status=decision.status, reason=decision.reason,
        requested_bytes=decision.requested_bytes,
        granted_bytes=decision.granted_bytes,
        allocation_limit_bytes=decision.allocation_limit_bytes,
        budget_bytes=decision.budget_bytes,
        baseline_rss_bytes=decision.baseline_rss_bytes,
        baseline_source=decision.baseline_source,
        array_bytes=decision.array_bytes,
        safety_margin_bytes=decision.safety_margin_bytes,
        estimate_bytes=decision.estimate_bytes,
        request_source=decision.request_source,
        grant_source=decision.grant_source,
        claim_scope=decision.claim_scope))
    flush(stdout)
    decision
end

function prepare_exact_l_context(ell::Int; parallel=true, q1::Int=0, q2::Int=0)
    sector = try
        # build_sector owns its default Tower(N); Slurm enforces actual memory.
        SO5DQCP.build_sector(N8_LEGACY_N; two_L=2ell, q1, q2)
    catch err
        message = lowercase(sprint(showerror, err))
        if err isa ArgumentError && occursin("empty sector", message)
            return nothing
        end
        rethrow()
    end
    # Keep only reusable sector ingredients between solves. Verification H/C2
    # execution buffers and C2 companion sectors belong to the phase below.
    (; sector)
end

function _label_legacy_attempt(raw,sector,isometry,representation_by_c2;
                               parallel,k,maxstates,target_states)
    SO5DQCP.with_so5_casimir_workspace(sector;parallel) do full_c2
        full_h=SO5DQCP.hamiltonian(sector,N8_LEGACY_THETA;parallel)
        # Both verification routes execute sequentially and share full_h scratch.
        compact_h=SO5DQCP.CompactAction(full_h,isometry)
        compact_c2=IsometryAction(full_c2,isometry)
        states=labelled(raw,compact_c2,compact_h;
            atol=N8_PHYSICS_ACCEPTANCE.energy_cluster_tol)
        compact_dimension=isometry.compact_dimension
        basis_complete=length(states.E)==compact_dimension
        published_stop=length(states.E)>=target_states ?
            cluster_stop(states.E,target_states,N8_PHYSICS_ACCEPTANCE.energy_cluster_tol) :
            length(states.E)
        guards_ok=length(states.E)-published_stop>=2 || basis_complete
        next_k=min(compact_dimension,maxstates,max(k+2,2k))
        finished=guards_ok || next_k<=k
        verification=finished ? action_verify_full(states,sector,isometry,
            full_h,full_c2,compact_dimension,representation_by_c2;
            required_representation_count=published_stop) : nothing
        (;states,verification,published_stop,basis_complete,guards_ok,next_k,finished)
    end
end

function solve_legacy_branch(tuple::NTuple{5,Int}, ell::Int, representation_by_c2,
                             config; context=nothing, parallel=true, q=(0, 0),
                             characters=nothing, target_states=N8_LEGACY_TARGET_STATES,
                             physical_record=legacy_tuple_record(tuple), sector_id=nothing)
    chars = isnothing(characters) ? expected_branch_characters(tuple, ell) : characters
    context = isnothing(context) ? prepare_exact_l_context(ell; parallel,
        q1=Int(q[1]), q2=Int(q[2])) : context
    isnothing(context) && return empty_branch_result(tuple, ell, "empty_exact_L_sector";
        q, physical_record, sector_id, characters=chars)
    sector = context.sector
    full_dimension = length(sector)
    isometry = SO5DQCP.compact_isometry(sector; C=chars.C, X1=chars.X1,
        X2=chars.X2, X=chars.X)
    compact_dimension = isometry.compact_dimension
    compact_dimension > 0 || return empty_branch_result(tuple, ell,
        "no_states_in_compact_character", full_dimension=full_dimension,
        compact_dimension=compact_dimension, q, physical_record, sector_id,
        characters=chars)

    family = SO5DQCP.affine_family(sector; compact=true, isometry, parallel,
        materialize_terms=false)
    cache = SpectrumCache(family)
    initial_nev = max(14, config.initial_nev)
    k = min(compact_dimension, config.maxstates, initial_nev)
    last_states = nothing
    last_verification = nothing
    published_stop = 0
    basis_complete = false
    solver_actual = "unknown"
    solver_attempts = Dict{String,Any}[]
    while true
        request = (; method=:auto, tol=config.tol, atol=config.atol,
            maxiter=config.maxiter, blocksize=max(k + 2, 4),
            maxspace=max(128, 8k + 32))
        solve_started = time_ns()
        raw = cached_lowest!(cache, N8_LEGACY_THETA; nev=k,
            tol=request.tol, atol=request.atol, method=request.method, maxiter=request.maxiter,
            blocksize=request.blocksize, maxspace=request.maxspace,
            backend=get(config, :backend, :block_ritz))
        push!(solver_attempts, Dict{String,Any}(
            "requested_states" => k,
            "wall_seconds" => (time_ns() - solve_started) * 1e-9,
            "info" => toml_safe(raw.info)))
        attempt=_label_legacy_attempt(raw,sector,isometry,representation_by_c2;
            parallel,k,maxstates=config.maxstates,target_states)
        states=attempt.states
        solver_actual = string(get(raw.info, :method, :unknown))
        basis_complete=attempt.basis_complete
        published_stop=attempt.published_stop
        last_states = states
        if attempt.finished
            last_verification=attempt.verification
            break
        end
        # attempt contains numerical results only; no C2 workspace survives
        # into the next Hamiltonian solve or another compact-character branch.
        k = attempt.next_k
    end
    guard_count = length(last_states.E) - published_stop
    guards_ok = guard_count >= 2 || basis_complete
    window_status = basis_complete ? "sector_basis_complete" :
        guards_ok ? "guarded_low_energy_window" : "guard_budget_exhausted"
    evidence_grade = basis_complete ? "requested_compact_operator_basis_complete" :
        guards_ok ? "guard_heuristic_only" : "insufficient_boundary_evidence"
    branch_pass = _legacy_branch_gates_pass(guards_ok, last_verification)
    boundary_gap = 0 < published_stop < length(last_states.E) ?
        last_states.E[published_stop + 1] - last_states.E[published_stop] : NaN
    boundary_cluster_size = published_stop == 0 ? 0 :
        published_stop - cluster_start(last_states.E, published_stop,
            N8_PHYSICS_ACCEPTANCE.energy_cluster_tol) + 1
    state_records = Dict{String,Any}[]
    published_records = NamedTuple[]
    for j in eachindex(last_states.E)
        c2_label = last_verification.c2_labels[j]
        state = Dict{String,Any}(
            "index" => j, "published_for_global_low12" => target_states == 12 && j <= published_stop,
            "published_for_global_target" => j <= published_stop,
            "energy" => last_states.E[j], "ell" => ell, "l2" => ell * (ell + 1),
            "so5_rep" => last_verification.representations[j], "c2" => c2_label,
            "physical_tuple" => physical_record,
            "zero_weight_multiplicity" => 1,
            "norm_error" => last_verification.norm_errors[j],
            "H_expectation_difference" => last_verification.h_expectation_differences[j],
            "H_absolute_residual" => last_verification.h_absolute_residuals[j],
            "C2_expectation_difference" => last_verification.c2_expectation_differences[j],
            "C2_full_action_residual" => last_verification.c2_full_action_residuals[j],
            "L2_operator_bound_status" => last_verification.l2_operator_bound_status,
            "L2_operator_bound_estimate" => last_verification.l2_operator_bound_estimate,
            "L2_operator_bound_kind" => last_verification.l2_operator_bound_kind,
            "L2_measured_scalar_status" => last_verification.l2_measured_scalar_status,
            "L2_state_dimensions_verified" => last_verification.l2_retained_state_dimensions_verified,
            "L2_state_finite_check" => last_verification.l2_retained_states_finite,
            "L2_state_norm_check" => last_verification.l2_retained_state_norms_verified,
            "L2_state_gram_check" => last_verification.l2_retained_state_gram_verified,
            "numerical_status" => last_verification.numerical_status,
            "representation_status" => haskey(representation_by_c2, c2_label) ? "passed" :
                (j > published_stop ? "guard_representation_not_in_raw240_map" :
                    "local_state_representation_not_in_raw240_map"))
        push!(state_records, state)
        if j <= published_stop
            push!(published_records, (; physical_tuple=tuple, ell,
                so5_rep=last_verification.representations[j], c2_label,
                l2=Float64(ell * (ell + 1)), energy=last_states.E[j],
                zero_weight_multiplicity=1,
                numerical_status=last_verification.numerical_status,
                representation_status=haskey(representation_by_c2, c2_label) ? "passed" :
                    "not_in_raw240_map_C2_$c2_label",
                h_residual=last_verification.h_absolute_residuals[j],
                c2_residual=last_verification.c2_full_action_residuals[j]))
        end
    end
    solver_request_record = Dict{String,Any}(
        "cache_api" => "FuzzySphereCore.cached_lowest!",
        "method_requested" => "auto", "tol" => config.tol,
        "atol" => config.atol, "maxiter" => config.maxiter,
        "maxspace" => max(128, 8k + 32))
    branch_sector_id = isnothing(sector_id) ?
        "dqcp_N8_2L$(2ell)_q$(q[1])_$(q[2])_$(legacy_tuple_id(tuple))" : string(sector_id)
    record = Dict{String,Any}(
        "schema_version" => N8_LEGACY_SCHEMA_VERSION,
        "record_type" => "n8-legacy-exact-L-branch",
        "model" => N8_LEGACY_MODEL, "N" => N8_LEGACY_N,
        "u" => N8_LEGACY_U, "theta" => N8_LEGACY_THETA,
        "hamiltonian_terms" => ["Hden", "Hpair"],
        "hamiltonian_coefficients" => [N8_LEGACY_U, N8_LEGACY_THETA],
        "two_L" => 2ell, "L" => ell, "q" => collect(q),
        "physical_tuple" => physical_record,
        "sector_id" => branch_sector_id,
        "compact_characters" => Dict("C" => chars.C,
            "X1" => isnothing(chars.X1) ? "not_requested" : chars.X1,
            "X2" => isnothing(chars.X2) ? "not_requested" : chars.X2,
            "X" => isnothing(chars.X) ? "not_requested" : chars.X),
        "full_dimension" => full_dimension, "basis_dimension" => compact_dimension,
        "action_verification_basis_dimension" => full_dimension,
        "branch_status" => branch_pass ? "passed" : "not_passed",
        "window_status" => window_status,
        "window_evidence_grade" => evidence_grade,
        "window_closed" => false,
        "cutoff_target_state_count" => target_states,
        "published_state_count" => published_stop,
        "solved_state_count" => length(last_states.E),
        "guard_state_count" => guard_count,
        "boundary_gap" => boundary_gap,
        "boundary_cluster_size" => boundary_cluster_size,
        "state_budget" => min(compact_dimension, config.maxstates),
        "state_budget_reached" => length(last_states.E) >= min(compact_dimension, config.maxstates),
        "state_budget_exhausted" => !guards_ok && !basis_complete,
        "solver_requested" => solver_request_record,
        "solver_actual_method" => solver_actual,
        "solver_attempts" => solver_attempts,
        "solver_total_wall_seconds" => sum(attempt["wall_seconds"] for attempt in solver_attempts),
        "requested_tolerances" => Dict("tol" => config.tol, "atol" => config.atol,
            "physics_acceptance_schema" => N8_PHYSICS_ACCEPTANCE_SCHEMA,
            "physics_acceptance_thresholds" => n8_acceptance_thresholds()),
        "numerical_status" => last_verification.numerical_status,
        "representation_status" => last_verification.representation_status,
        "legacy_representation_mapping_status" => last_verification.legacy_representation_mapping_status,
        "L2_operator_bound_status" => last_verification.l2_operator_bound_status,
        "L2_operator_bound_estimate" => last_verification.l2_operator_bound_estimate,
        "L2_operator_bound_tolerance" => last_verification.l2_operator_bound_tolerance,
        "L2_operator_bound_kind" => last_verification.l2_operator_bound_kind,
        "L2_measured_scalar_status" => last_verification.l2_measured_scalar_status,
        "L2_isometry_gram_defect_estimate" => last_verification.l2_isometry_gram_defect_estimate,
        "L2_actual_state_space_binding_verified" => last_verification.actual_state_space_binding_verified,
        "L2_retained_state_count" => last_verification.l2_retained_state_count,
        "L2_retained_state_dimensions_verified" => last_verification.l2_retained_state_dimensions_verified,
        "L2_retained_states_finite" => last_verification.l2_retained_states_finite,
        "L2_retained_state_norms_verified" => last_verification.l2_retained_state_norms_verified,
        "L2_retained_state_gram_verified" => last_verification.l2_retained_state_gram_verified,
        "L2_retained_state_max_norm_error" => last_verification.l2_retained_state_max_norm_error,
        "L2_retained_state_gram_defect" => last_verification.l2_retained_state_gram_defect,
        "L2_cache_used" => last_verification.l2_cache_used,
        "L2_binding_identity" => last_verification.l2_binding_identity,
        "L2_runner_source_sha256" => last_verification.l2_runner_source_sha256,
        "L2_factor_source_sha256" => last_verification.l2_factor_source_sha256,
        "L2_failure_reason" => last_verification.l2_failure_reason,
        "dimension_ok" => last_verification.dimension_ok,
        "full_dimension_ok" => last_verification.full_dimension_ok,
        "finite_ok" => last_verification.finite_ok,
        "max_norm_error" => maximum(last_verification.norm_errors; init=0.0),
        "orthogonality_defect" => last_verification.orthogonality_defect,
        "max_H_absolute_residual" => maximum(last_verification.h_absolute_residuals; init=0.0),
        "max_C2_full_action_residual" => maximum(last_verification.c2_full_action_residuals; init=0.0),
        "states" => state_records,
        "legacy_output_compatibility" => "Schema-less legacy results are read only as raw comparison rows; they are never accepted as verified new spectra.")
    if Tuple(q) != (0, 0)
        record["legacy_representation_mapping_status"] =
            "legacy_q11_reference_has_C2_values_but_no_named_SO5_representation_labels"
        for state in record["states"]
            state["so5_rep"] = "not_exported_named_representation_C2_$(state["c2"])"
            state["representation_status"] = "full_C2_action_checked_named_representation_unavailable"
        end
    end
    (; record, published=published_records, pass=branch_pass)
end

function state_signature(state)
    q = state.physical_tuple
    (state.ell, state.so5_rep, state.c2_label,
     q[1], q[2], q[3], q[4], q[5], state.zero_weight_multiplicity)
end

function state_signature(state::LegacyN8State)
    q = state.physical_tuple
    (state.ell, state.so5_rep, state.c2_label,
     q[1], q[2], q[3], q[4], q[5], state.zero_weight_multiplicity)
end

state_energy(state::LegacyN8State) = state.energy
state_energy(state) = state.energy

function compare_legacy_tuple(legacy_states::Vector{LegacyN8State}, new_states,
                              tuple::NTuple{5,Int})
    old_ordered = sort(legacy_states; by=state_energy)
    new_ordered = sort(collect(new_states); by=state_energy)
    old_clusters = energy_clusters(old_ordered, state_energy)
    new_clusters = energy_clusters(new_ordered, state_energy)
    cluster_rows = Dict{String,Any}[]
    cluster_ok = length(old_clusters) == length(new_clusters)
    max_cluster_energy_error = 0.0
    cluster_count = max(length(old_clusters), length(new_clusters))
    for cluster_index in 1:cluster_count
        old = cluster_index <= length(old_clusters) ? old_clusters[cluster_index] : LegacyN8State[]
        new = cluster_index <= length(new_clusters) ? new_clusters[cluster_index] : NamedTuple[]
        old_center = isempty(old) ? NaN : sum(state_energy.(old)) / length(old)
        new_center = isempty(new) ? NaN : sum(state_energy.(new)) / length(new)
        energy_error = isempty(old) || isempty(new) ? Inf : abs(old_center - new_center)
        max_cluster_energy_error = max(max_cluster_energy_error,
            isfinite(energy_error) ? energy_error : Inf)
        old_signatures = sort!(state_signature.(old); by=string)
        new_signatures = sort!(state_signature.(new); by=string)
        signatures_ok = old_signatures == new_signatures
        cluster_match = !isempty(old) && !isempty(new) &&
            length(old) == length(new) && isfinite(energy_error) &&
            energy_error <= N8_PHYSICS_ACCEPTANCE.energy_match_tol && signatures_ok
        cluster_ok &= cluster_match
        push!(cluster_rows, Dict{String,Any}(
            "cluster_index" => cluster_index, "legacy_row_count" => length(old),
            "computed_state_count" => length(new),
            "legacy_mean_energy" => old_center, "computed_mean_energy" => new_center,
            "mean_energy_difference" => energy_error,
            "quantum_tuple_and_multiplicity_match" => signatures_ok,
            "cluster_match" => cluster_match))
    end

    matching = n8_maximum_bipartite_match(old_ordered, new_ordered;
        old_signature=state_signature, new_signature=state_signature,
        old_energy=state_energy, new_energy=state_energy,
        old_l2=state -> state.l2_raw, new_l2=state -> state.l2,
        old_c2=state -> state.c2_raw, new_c2=state -> state.c2_label,
        old_cluster=n8_cluster_index_labels(old_clusters),
        new_cluster=n8_cluster_index_labels(new_clusters),
        old_id=(index, state) -> state.source_rank,
        new_id=(index, state) -> index)
    pair_by_old = Dict(old_index => new_index for (old_index, new_index) in matching.matches)
    failure_by_old = Dict(Int(failure["state_position"]) => failure["failure_reason"]
        for failure in matching.failures if failure["failure_side"] == "legacy")
    max_row_energy_error = 0.0
    max_row_l2_error = 0.0
    max_row_c2_error = 0.0
    for (old_index, new_index) in matching.matches
        old_state = old_ordered[old_index]
        new_state = new_ordered[new_index]
        max_row_energy_error = max(max_row_energy_error,
            abs(old_state.energy - new_state.energy))
        max_row_l2_error = max(max_row_l2_error,
            abs(old_state.l2_raw - new_state.l2))
        max_row_c2_error = max(max_row_c2_error,
            abs(old_state.c2_raw - new_state.c2_label))
    end
    matched = Dict{String,Any}[]
    for (old_index, old_state) in enumerate(old_ordered)
        if haskey(pair_by_old, old_index)
            new_state = new_ordered[pair_by_old[old_index]]
            push!(matched, Dict{String,Any}(
                "tuple_id" => legacy_tuple_id(tuple), "legacy_rank" => old_state.source_rank,
                "ell" => old_state.ell, "so5_rep" => old_state.so5_rep,
                "c2" => old_state.c2_label, "particle_hole" => tuple[1],
                "cartan_x1" => tuple[2], "cartan_x2" => tuple[3],
                "exchange_x" => tuple[4], "rotation_y" => tuple[5],
                "zero_weight_multiplicity" => old_state.zero_weight_multiplicity,
                "legacy_energy" => old_state.energy, "computed_energy" => new_state.energy,
                "energy_difference" => abs(old_state.energy - new_state.energy),
                "legacy_l2" => old_state.l2_raw, "computed_l2" => new_state.l2,
                "l2_difference" => abs(old_state.l2_raw - new_state.l2),
                "legacy_C2_raw" => old_state.c2_raw, "computed_C2_label" => new_state.c2_label,
                "C2_difference" => abs(old_state.c2_raw - new_state.c2_label),
                "computed_H_residual" => new_state.h_residual,
                "computed_C2_full_action_residual" => new_state.c2_residual,
                "status" => "matched_by_maximum_bipartite_physical_signature_E_L2_C2"))
        else
            push!(matched, Dict{String,Any}(
                "tuple_id" => legacy_tuple_id(tuple), "legacy_rank" => old_state.source_rank,
                "ell" => old_state.ell, "so5_rep" => old_state.so5_rep,
                "c2" => old_state.c2_label, "particle_hole" => tuple[1],
                "cartan_x1" => tuple[2], "cartan_x2" => tuple[3],
                "exchange_x" => tuple[4], "rotation_y" => tuple[5],
                "zero_weight_multiplicity" => old_state.zero_weight_multiplicity,
                "legacy_energy" => old_state.energy, "computed_energy" => "not_matched",
                "energy_difference" => "not_matched", "legacy_l2" => old_state.l2_raw,
                "computed_l2" => "not_matched", "l2_difference" => "not_matched",
                "legacy_C2_raw" => old_state.c2_raw, "computed_C2_label" => "not_matched",
                "C2_difference" => "not_matched", "computed_H_residual" => "not_available",
                "computed_C2_full_action_residual" => "not_available",
                "status" => "unmatched_legacy:" * get(failure_by_old, old_index,
                    "no_eligible_candidate_edge")))
        end
    end
    extra_count = length(matching.unmatched_new_indices)
    for index in matching.unmatched_new_indices
        state = new_ordered[index]
        push!(matched, Dict{String,Any}(
            "tuple_id" => legacy_tuple_id(tuple), "legacy_rank" => "no_legacy_row",
            "ell" => state.ell, "so5_rep" => state.so5_rep, "c2" => state.c2_label,
            "particle_hole" => tuple[1], "cartan_x1" => tuple[2],
            "cartan_x2" => tuple[3], "exchange_x" => tuple[4], "rotation_y" => tuple[5],
            "zero_weight_multiplicity" => state.zero_weight_multiplicity,
            "legacy_energy" => "not_available", "computed_energy" => state.energy,
            "energy_difference" => "not_matched", "legacy_l2" => "not_available",
            "computed_l2" => state.l2, "l2_difference" => "not_matched",
            "legacy_C2_raw" => "not_available", "computed_C2_label" => state.c2_label,
            "C2_difference" => "not_matched", "computed_H_residual" => state.h_residual,
            "computed_C2_full_action_residual" => state.c2_residual,
            "status" => "extra_computed_without_complete_bipartite_match"))
    end
    row_match_count = matching.matched_count
    counts_ok = length(old_ordered) == N8_LEGACY_TARGET_STATES &&
        length(new_ordered) == N8_LEGACY_TARGET_STATES
    pass = counts_ok && cluster_ok && matching.perfect_match &&
        row_match_count == N8_LEGACY_TARGET_STATES &&
        extra_count == 0 && max_row_energy_error <= N8_PHYSICS_ACCEPTANCE.energy_match_tol &&
        max_row_l2_error <= N8_PHYSICS_ACCEPTANCE.l2_match_tol &&
        max_row_c2_error <= N8_PHYSICS_ACCEPTANCE.c2_match_tol
    (; tuple_id=legacy_tuple_id(tuple), pass, legacy_row_count=length(old_ordered),
       computed_state_count=length(new_ordered), row_match_count, extra_count,
       energy_cluster_count_legacy=length(old_clusters),
       energy_cluster_count_computed=length(new_clusters),
       max_cluster_mean_energy_difference=max_cluster_energy_error,
       max_matched_row_energy_difference=max_row_energy_error,
       max_matched_row_l2_difference=max_row_l2_error,
       max_matched_row_c2_difference=max_row_c2_error,
       candidate_edges=matching.candidate_edges, failures=matching.failures,
       candidate_edge_count=matching.candidate_edge_count,
       eligible_edge_count=matching.eligible_edge_count,
       unmatched_legacy_indices=matching.unmatched_old_indices,
       unmatched_computed_indices=matching.unmatched_new_indices,
       clusters=cluster_rows, rows=matched)
end

function parse_run_config()
    config = (; backend=Symbol(get(ENV, "N8_SOLVER_BACKEND", "block_ritz")),
        initial_nev=parse(Int, get(ENV, "N8_INITIAL_NEV", "14")),
        maxstates=parse(Int, get(ENV, "N8_MAX_STATES", "160")),
        tol=parse(Float64, get(ENV, "N8_SOLVER_TOL", "1e-8")),
        atol=parse(Float64, get(ENV, "N8_SOLVER_ATOL", "1e-7")),
        maxiter=parse(Int, get(ENV, "N8_SOLVER_MAXITER", "1200")))
    config.backend in (:block_ritz, :krylovkit) || error("unknown N8_SOLVER_BACKEND")
    config.initial_nev >= N8_LEGACY_TARGET_STATES + 2 ||
        error("N8_INITIAL_NEV must be at least 14 to include the requested 12 states and two guards")
    config.maxstates >= N8_LEGACY_TARGET_STATES + 2 ||
        error("N8_MAX_STATES must be at least 14")
    isfinite(config.tol) && isfinite(config.atol) &&
        config.tol > 0 && config.atol > 0 && config.maxiter > 0 ||
        error("N8 solver tolerances must be finite and positive, and iteration budget must be positive")
    config
end

function n8_deployment_identity()
    deployment_id = strip(get(ENV, "N8_DEPLOYMENT_ID", ""))
    source_manifest_sha256 = lowercase(strip(get(ENV, "N8_SOURCE_MANIFEST_SHA256", "")))
    base_commit = lowercase(strip(get(ENV, "N8_BASE_COMMIT", "")))
    occursin(r"^[A-Za-z0-9._-]+$", deployment_id) ||
        error("refusing to run without a verified N8_DEPLOYMENT_ID")
    occursin(r"^[0-9a-f]{64}$", source_manifest_sha256) ||
        error("refusing to run without a verified N8_SOURCE_MANIFEST_SHA256")
    occursin(r"^[0-9a-f]{7,64}$", base_commit) ||
        error("refusing to run without a verified N8_BASE_COMMIT")
    (; deployment_id, source_manifest_sha256, base_commit)
end

n8_deployment_identity_record() = begin
    identity = n8_deployment_identity()
    Dict{String,Any}(
        "deployment_id" => identity.deployment_id,
        "source_manifest_sha256" => identity.source_manifest_sha256,
        "base_commit" => identity.base_commit)
end

function n8_write_summary(path::AbstractString, fields::Dict{String,Any})
    write_toml_atomic(path, merge(n8_deployment_identity_record(),
        n8_acceptance_record(), fields))
end

function require_clusterseu_job()
    runtime_identity = N8ClusterIdentity.clusterseu_runtime_identity(ENV)
    identity = n8_deployment_identity()
    (; job_id=runtime_identity.job_id, cluster=runtime_identity.cluster_name,
       slurm_cluster_name=runtime_identity.slurm_cluster_name,
       slurm_config_cluster_name=runtime_identity.slurm_config_cluster_name,
       deployment_id=identity.deployment_id,
       source_manifest_sha256=identity.source_manifest_sha256,
       base_commit=identity.base_commit,
       host=get(ENV, "SLURMD_NODENAME", get(ENV, "HOSTNAME", "unknown")),
       julia_threads=Threads.nthreads(),
       cpus_per_task=get(ENV, "SLURM_CPUS_PER_TASK", "not_set"),
       slurm_partition=get(ENV, "SLURM_JOB_PARTITION", "not_set"),
       slurm_memory_per_node=get(ENV, "SLURM_MEM_PER_NODE", "not_set"),
       slurm_nodes=get(ENV, "SLURM_NNODES", "not_set"),
       restart_count=get(ENV, "SLURM_RESTART_COUNT", "0"))
end

function run_n8_legacy_regression(legacy_csv::AbstractString, output_root::AbstractString)
    job = require_clusterseu_job()
    isfile(legacy_csv) || error("legacy CSV does not exist: $legacy_csv")
    config = parse_run_config()
    timestamp = Dates.format(now(), dateformat"yyyymmdd_HHMMSS")
    run_id = "clusterseu_$(job.job_id)_r$(job.restart_count)_$(timestamp)"
    mkpath(output_root)
    run_directory = joinpath(output_root, run_id)
    mkdir(run_directory) # fail closed if a job-scoped output directory already exists
    branch_directory = joinpath(run_directory, "exact_L_branches")
    mkpath(branch_directory)
    BLAS.set_num_threads(1)

    metadata = Dict{String,Any}(
        "schema_version" => N8_LEGACY_SCHEMA_VERSION,
        "record_type" => "n8-legacy-240-regression-run",
        "run_id" => run_id, "cluster" => job.cluster,
        "slurm_cluster_name" => job.slurm_cluster_name,
        "slurm_config_cluster_name" => job.slurm_config_cluster_name,
        "slurm_job_id" => job.job_id,
        "deployment_id" => job.deployment_id,
        "source_manifest_sha256" => job.source_manifest_sha256,
        "base_commit" => job.base_commit,
        "host" => job.host, "julia_version" => string(VERSION),
        "julia_threads" => job.julia_threads, "cpus_per_task" => job.cpus_per_task,
        "slurm_partition" => job.slurm_partition,
        "slurm_memory_per_node" => job.slurm_memory_per_node,
        "slurm_nodes" => job.slurm_nodes, "blas_threads" => BLAS.get_num_threads(),
        "created" => string(now()), "legacy_csv" => abspath(legacy_csv),
        "expected_legacy_csv_sha256" => N8_LEGACY_EXPECTED_CSV_SHA256,
        "output_directory" => abspath(run_directory),
        "run_status" => "running", "execution_status" => "running",
        "run_status_semantics" => "execution completion only; use raw240_gate_status for archive comparison outcome",
        "legacy_spectrum_comparison_status" => "not_passed",
        "raw240_gate_status" => "not_passed",
        "raw240_gate_exit_code" => 1,
        "legacy_raw_comparison_status" => "not_passed",
        "raw240_gate_scope" => "pre-Kimi raw SO5 archived spectrum only: all 20 physical tuples and all 240 rows",
        "n8_full_physical_acceptance_status" => "not_passed",
        "model" => N8_LEGACY_MODEL, "N" => N8_LEGACY_N,
        "u" => N8_LEGACY_U, "theta" => N8_LEGACY_THETA,
        "hamiltonian_terms" => ["Hden", "Hpair"],
        "hamiltonian_coefficients" => [N8_LEGACY_U, N8_LEGACY_THETA],
        "legacy_table_required_rows" => 240,
        "legacy_table_required_tuples" => 20,
        "legacy_rows_per_tuple" => N8_LEGACY_TARGET_STATES,
        "q11_additional_gate_status" => "supplemental_incomplete",
        "q11_global_supplemental_status" => "supplemental_incomplete",
        "q11_k_ope_supplemental_status" => "supplemental_incomplete",
        "atlas_supplemental_status" => "supplemental_incomplete",
        "supplemental_statuses_are_independent_of_raw240_gate" => true,
        "q11_global_sectors_required" => 8,
        "q11_global_sectors_computed" => 0,
        "q11_global_exact_L_branch_count_required" => 132,
        "q11_global_exact_L_branch_count_computed" => 0,
        "q11_global_reference_state_count_minimum" => 320,
        "q11_global_reference_state_count_matched" => 0,
        "q11_global_spectrum_status" => "not_run_all_ell_entrypoint_required",
        "q11_archived_per_state_spectrum_rows_available" => false,
        "q11_legacy_per_state_spectrum_reproducible_from_source" => true,
        "q11_legacy_per_state_spectrum_export_status" => "not_generated",
        "q11_k_ope_exact_L_requests_required" => 4,
        "q11_k_ope_exact_L_requests_computed" => 0,
        "q11_legacy_diagnostic_comparison_status" => "not_run",
        "q11_legacy_derived_comparison_status" => "not_run",
        "q11_additional_gate_contract" => dqcp_n8_q11_gate_contract(),
        "atlas_validation_states_required" => 1440,
        "atlas_validation_states_compared" => 0,
        "atlas_validation_status" => "not_run_separate",
        "exact_L_upper_bound" => N8_LEGACY_LMAX,
        "exact_L_upper_bound_derivation" => "N=8 with four flavors fills highest single-particle m: 4*(7/2+5/2+3/2+1/2)=32; enumerate every integer L=0:32 compatible with each tuple's Ry=(-1)^L.",
        "full_Hilbert_spectrum_certified" => false,
        "resource_policy" => "One SLURM task; process tuple/L branches serially; Julia threads are bounded by SLURM_CPUS_PER_TASK; BLAS threads fixed to one; job-scoped non-overwriting output directory.",
        "solver_configuration" => Dict("api" => "FuzzySphereCore.cached_lowest!",
            "method_requested" => "auto", "initial_nev" => max(14, config.initial_nev),
            "maxstates_per_exact_L" => config.maxstates, "tol" => config.tol,
            "atol" => config.atol, "maxiter" => config.maxiter,
            "minimum_guards_after_local_low12_cluster" => 2),
        "full_action_tolerances" => Dict("H_absolute_residual" => N8_PHYSICS_ACCEPTANCE.h_residual_tol,
            "C2_full_action_residual" => N8_PHYSICS_ACCEPTANCE.c2_residual_tol,
            "Gram_defect" => N8_PHYSICS_ACCEPTANCE.gram_tol),
        "energy_match_tolerance" => N8_PHYSICS_ACCEPTANCE.energy_match_tol,
        "energy_cluster_tolerance" => N8_PHYSICS_ACCEPTANCE.energy_cluster_tol)
    merge!(metadata, n8_acceptance_record())
    write_toml_atomic(joinpath(run_directory, "run_manifest.toml"), metadata)

    legacy_by_tuple, representation_by_c2, source_inventory = read_legacy_spectrum(legacy_csv)
    merge!(metadata, Dict("legacy_source_inventory" => source_inventory,
        "run_status" => "running", "execution_status" => "running",
        "run_status_semantics" => "execution completion only; use raw240_gate_status for archive comparison outcome",
        "legacy_spectrum_comparison_status" => "not_passed",
        "raw240_gate_status" => "not_passed",
        "raw240_gate_exit_code" => 1,
        "legacy_raw_comparison_status" => "not_passed",
        "legacy_rows_matched" => 0, "legacy_tuples_matched" => 0))
    write_toml_atomic(joinpath(run_directory, "run_manifest.toml"), metadata)
    parallel = Threads.nthreads() > 1
    expected_tuples = expected_legacy_tuples()
    branch_summaries = Dict{String,Any}[]
    branches_by_tuple = Dict{NTuple{5,Int},Vector{Dict{String,Any}}}(
        tuple => Dict{String,Any}[] for tuple in expected_tuples)
    states_by_tuple = Dict{NTuple{5,Int},Vector{NamedTuple}}(
        tuple => NamedTuple[] for tuple in expected_tuples)
    tuple_branch_ready = Dict{NTuple{5,Int},Bool}(tuple => true for tuple in expected_tuples)
    tuple_comparisons = Dict{String,Any}[]
    matched_rows = Dict{String,Any}[]
    match_candidate_rows = Dict{String,Any}[]
    match_failure_rows = Dict{String,Any}[]
    legacy_rows_matched = 0
    legacy_tuples_matched = 0
    all_branches_ready = true
    completed_branch_count = 0
    expected_branch_count = sum(length([ell for ell in 0:N8_LEGACY_LMAX if (-1)^ell == tuple[5]])
        for tuple in expected_tuples)

    n8_write_summary(joinpath(run_directory, "summary.toml"), Dict{String,Any}(
        "schema_version" => N8_LEGACY_SCHEMA_VERSION, "run_id" => run_id,
        "run_status" => "running", "execution_status" => "running",
        "run_status_semantics" => "execution completion only; use raw240_gate_status for archive comparison outcome",
        "legacy_spectrum_comparison_status" => "not_passed",
        "raw240_gate_status" => "not_passed",
        "raw240_gate_exit_code" => 1,
        "legacy_raw_comparison_status" => "not_passed",
        "raw240_gate_scope" => "pre-Kimi raw SO5 archived spectrum only: all 20 physical tuples and all 240 rows",
        "n8_full_physical_acceptance_status" => "not_passed",
        "legacy_rows_required" => 240, "legacy_rows_matched" => 0,
        "legacy_tuples_required" => 20, "legacy_tuples_matched" => 0,
        "atlas_validation_state_count_required" => 1440,
        "atlas_validation_state_count_compared" => 0,
        "atlas_validation_status" => "not_run_separate",
        "full_Hilbert_spectrum_certified" => false,
        "q11_additional_gate_status" => "supplemental_incomplete",
        "q11_global_supplemental_status" => "supplemental_incomplete",
        "q11_k_ope_supplemental_status" => "supplemental_incomplete",
        "atlas_supplemental_status" => "supplemental_incomplete",
        "supplemental_statuses_are_independent_of_raw240_gate" => true,
        "q11_global_sectors_required" => 8,
        "q11_global_sectors_computed" => 0,
        "q11_global_exact_L_branch_count_required" => 132,
        "q11_global_exact_L_branch_count_computed" => 0,
        "q11_global_reference_state_count_minimum" => 320,
        "q11_global_reference_state_count_matched" => 0,
        "q11_global_spectrum_status" => "not_run_all_ell_entrypoint_required",
        "q11_archived_per_state_spectrum_rows_available" => false,
        "q11_legacy_per_state_spectrum_reproducible_from_source" => true,
        "q11_legacy_per_state_spectrum_export_status" => "not_generated",
        "q11_k_ope_exact_L_requests_required" => 4,
        "q11_k_ope_exact_L_requests_computed" => 0,
        "q11_legacy_diagnostic_comparison_status" => "not_run",
        "q11_legacy_derived_comparison_status" => "not_run",
        "q11_additional_gate_contract" => dqcp_n8_q11_gate_contract(),
        "physical_comparison_status" => "not_passed"))

    for ell in 0:N8_LEGACY_LMAX
        eligible_tuples = filter(tuple -> (-1)^ell == tuple[5], expected_tuples)
        context_result = try
            (; context=prepare_exact_l_context(ell; parallel), failure=nothing)
        catch err
            (; context=nothing, failure=sprint(showerror, err, catch_backtrace()))
        end
        for tuple in eligible_tuples
            branch = if !isnothing(context_result.failure)
                (; record=Dict{String,Any}(
                    "schema_version" => N8_LEGACY_SCHEMA_VERSION,
                    "record_type" => "n8-legacy-exact-L-branch",
                    "model" => N8_LEGACY_MODEL, "N" => N8_LEGACY_N,
                    "theta" => N8_LEGACY_THETA, "L" => ell, "two_L" => 2ell,
                    "q" => [0, 0], "physical_tuple" => legacy_tuple_record(tuple),
                    "sector_id" => "dqcp_N8_2L$(2ell)_q0_0_$(legacy_tuple_id(tuple))",
                    "branch_status" => "failed", "failure" => context_result.failure,
                    "window_status" => "not_available", "window_evidence_grade" => "none",
                    "solver_requested_method" => "FuzzySphereCore.cached_lowest!",
                    "solver_actual_method" => "not_available", "full_dimension" => 0,
                    "basis_dimension" => 0, "states" => Any[]),
                 published=NamedTuple[], pass=false)
            elseif isnothing(context_result.context)
                empty_branch_result(tuple, ell, "empty_exact_L_sector")
            else
                try
                    solve_legacy_branch(tuple, ell, representation_by_c2, config;
                        context=context_result.context, parallel)
                catch err
                    (; record=Dict{String,Any}(
                        "schema_version" => N8_LEGACY_SCHEMA_VERSION,
                        "record_type" => "n8-legacy-exact-L-branch",
                        "model" => N8_LEGACY_MODEL, "N" => N8_LEGACY_N,
                        "theta" => N8_LEGACY_THETA, "L" => ell, "two_L" => 2ell,
                        "q" => [0, 0], "physical_tuple" => legacy_tuple_record(tuple),
                        "sector_id" => "dqcp_N8_2L$(2ell)_q0_0_$(legacy_tuple_id(tuple))",
                        "branch_status" => "failed", "failure" => sprint(showerror, err, catch_backtrace()),
                        "window_status" => "not_available", "window_evidence_grade" => "none",
                        "solver_requested_method" => "FuzzySphereCore.cached_lowest!",
                        "solver_actual_method" => "not_available",
                        "full_dimension" => length(context_result.context.sector),
                        "basis_dimension" => 0, "states" => Any[]),
                     published=NamedTuple[], pass=false)
                end
            end

            branch_id = legacy_tuple_id(tuple)
            filename = "branch_$(branch_id)_L$(lpad(string(ell), 2, '0')).toml"
            write_toml_atomic(joinpath(branch_directory, filename), branch.record)
            push!(branches_by_tuple[tuple], branch.record)
            push!(branch_summaries, Dict{String,Any}(
                "tuple_id" => branch_id, "L" => ell, "two_L" => 2ell,
                "branch_status" => get(branch.record, "branch_status", "unknown"),
                "full_dimension" => get(branch.record, "full_dimension", 0),
                "basis_dimension" => get(branch.record, "basis_dimension", 0),
                "window_status" => get(branch.record, "window_status", "unknown"),
                "window_evidence_grade" => get(branch.record, "window_evidence_grade", "unknown"),
                "published_state_count" => get(branch.record, "published_state_count", 0),
                "solved_state_count" => get(branch.record, "solved_state_count", 0),
                "guard_state_count" => get(branch.record, "guard_state_count", 0),
                "boundary_gap" => get(branch.record, "boundary_gap", "not_available"),
                "solver_actual_method" => get(branch.record, "solver_actual_method", "unknown")))
            tuple_branch_ready[tuple] &= branch.pass
            append!(states_by_tuple[tuple], branch.published)
            all_branches_ready &= branch.pass
            completed_branch_count += 1
        end
        println((stage="exact_L_batch_complete", ell, completed_branch_count,
            expected_branch_count, branches_in_L=length(eligible_tuples)))
        flush(stdout)
        n8_write_summary(joinpath(run_directory, "summary.toml"), Dict{String,Any}(
            "schema_version" => N8_LEGACY_SCHEMA_VERSION, "run_id" => run_id,
            "run_status" => "running", "execution_status" => "running",
            "run_status_semantics" => "execution completion only; use raw240_gate_status for archive comparison outcome",
            "legacy_spectrum_comparison_status" => "not_passed",
            "raw240_gate_status" => "not_passed",
            "raw240_gate_exit_code" => 1,
            "legacy_raw_comparison_status" => "not_passed",
            "raw240_gate_scope" => "pre-Kimi raw SO5 archived spectrum only: all 20 physical tuples and all 240 rows",
            "n8_full_physical_acceptance_status" => "not_passed",
            "legacy_rows_required" => 240, "legacy_rows_matched" => 0,
            "legacy_tuples_required" => 20, "legacy_tuples_matched" => 0,
            "exact_L_batches_completed" => ell + 1,
            "branch_count_expected" => expected_branch_count,
            "branch_count_completed" => completed_branch_count,
            "branch_count_passed" => count(branch -> branch["branch_status"] == "passed" ||
                legacy_is_empty_branch_status(branch["branch_status"]), branch_summaries),
            "branch_count_empty" => count(branch ->
                legacy_is_empty_branch_status(branch["branch_status"]), branch_summaries),
            "branch_count_failed" => count(branch -> branch["branch_status"] != "passed" &&
                !legacy_is_empty_branch_status(branch["branch_status"]), branch_summaries),
            "high_L_branch_dimension_records" => filter(branch -> get(branch, "L", -1) >= 30, branch_summaries),
            "atlas_validation_state_count_required" => 1440,
            "atlas_validation_state_count_compared" => 0,
            "atlas_validation_status" => "not_run_separate",
            "q11_additional_gate_status" => "supplemental_incomplete",
            "q11_global_supplemental_status" => "supplemental_incomplete",
            "q11_k_ope_supplemental_status" => "supplemental_incomplete",
            "atlas_supplemental_status" => "supplemental_incomplete",
            "supplemental_statuses_are_independent_of_raw240_gate" => true,
            "q11_global_sectors_required" => 8,
            "q11_global_sectors_computed" => 0,
            "q11_global_exact_L_branch_count_required" => 132,
            "q11_global_exact_L_branch_count_computed" => 0,
            "q11_global_reference_state_count_minimum" => 320,
            "q11_global_reference_state_count_matched" => 0,
            "q11_global_spectrum_status" => "not_run_all_ell_entrypoint_required",
            "q11_archived_per_state_spectrum_rows_available" => false,
            "q11_legacy_per_state_spectrum_reproducible_from_source" => true,
            "q11_legacy_per_state_spectrum_export_status" => "not_generated",
            "q11_k_ope_exact_L_requests_required" => 4,
            "q11_k_ope_exact_L_requests_computed" => 0,
            "q11_legacy_diagnostic_comparison_status" => "not_run",
            "q11_legacy_derived_comparison_status" => "not_run",
            "q11_additional_gate_contract" => dqcp_n8_q11_gate_contract(),
            "physical_comparison_status" => "not_passed",
            "full_Hilbert_spectrum_certified" => false))
        # Drop the last context before clearing task-local operator workspaces:
        # the fallback arena keys Casimir workspaces by the operator, which
        # otherwise retains this sector and its action buffers across L batches.
        context_result = nothing
        FuzzySphereCore.MemoryGovernance.clear_workspace_caches!()
        SO5DQCP.clear_atomic_caches!()
        GC.gc()
    end

    for tuple in expected_tuples
        tuple_states = sort(states_by_tuple[tuple]; by=state_energy)
        if length(tuple_states) >= N8_LEGACY_TARGET_STATES
            global_stop = cluster_stop([state.energy for state in tuple_states],
                N8_LEGACY_TARGET_STATES, N8_PHYSICS_ACCEPTANCE.energy_cluster_tol)
            tuple_states = tuple_states[1:global_stop]
        end
        tuple_ready = tuple_branch_ready[tuple]
        comparison = if tuple_ready
            compare_legacy_tuple(legacy_by_tuple[tuple], tuple_states, tuple)
        else
            not_compared = [Dict{String,Any}(
                "tuple_id" => legacy_tuple_id(tuple), "legacy_rank" => state.source_rank,
                "ell" => state.ell, "so5_rep" => state.so5_rep, "c2" => state.c2_label,
                "particle_hole" => tuple[1], "cartan_x1" => tuple[2],
                "cartan_x2" => tuple[3], "exchange_x" => tuple[4], "rotation_y" => tuple[5],
                "zero_weight_multiplicity" => state.zero_weight_multiplicity,
                "legacy_energy" => state.energy, "computed_energy" => "not_compared",
                "energy_difference" => "not_compared", "legacy_l2" => state.l2_raw,
                "computed_l2" => "not_compared", "l2_difference" => "not_compared",
                "legacy_C2_raw" => state.c2_raw, "computed_C2_label" => "not_compared",
                "C2_difference" => "not_compared", "computed_H_residual" => "not_available",
                "computed_C2_full_action_residual" => "not_available",
                "status" => "not_compared_incomplete_exact_L_or_action_gate")
                for state in legacy_by_tuple[tuple]]
            not_compared_failures = [Dict{String,Any}(
                "failure_side" => "legacy", "state_position" => index,
                "state_id" => state.source_rank, "strict_signature_candidate_count" => 0,
                "eligible_edge_count" => 0,
                "failure_reason" => "not_compared_incomplete_exact_L_or_action_gate")
                for (index, state) in enumerate(legacy_by_tuple[tuple])]
            (; tuple_id=legacy_tuple_id(tuple), pass=false,
               legacy_row_count=length(legacy_by_tuple[tuple]),
               computed_state_count=length(tuple_states), row_match_count=0, extra_count=0,
               energy_cluster_count_legacy=0, energy_cluster_count_computed=0,
               max_cluster_mean_energy_difference=NaN,
               max_matched_row_energy_difference=NaN,
               max_matched_row_l2_difference=NaN,
               max_matched_row_c2_difference=NaN,
               candidate_edges=Dict{String,Any}[], failures=not_compared_failures,
               candidate_edge_count=0, eligible_edge_count=0,
               unmatched_legacy_indices=collect(eachindex(legacy_by_tuple[tuple])),
               unmatched_computed_indices=collect(eachindex(tuple_states)),
               clusters=Dict{String,Any}[], rows=not_compared)
        end
        comparison_dict = Dict{String,Any}(
            "tuple_id" => comparison.tuple_id, "physical_tuple" => legacy_tuple_record(tuple),
            "allowed_exact_L" => [ell for ell in 0:N8_LEGACY_LMAX if (-1)^ell == tuple[5]],
            "all_exact_L_branches_passed" => tuple_ready,
            "legacy_row_count" => comparison.legacy_row_count,
            "computed_state_count" => comparison.computed_state_count,
            "row_match_count" => comparison.row_match_count,
            "extra_count" => comparison.extra_count,
            "candidate_edge_count" => comparison.candidate_edge_count,
            "eligible_edge_count" => comparison.eligible_edge_count,
            "unmatched_legacy_count" => length(comparison.unmatched_legacy_indices),
            "unmatched_computed_count" => length(comparison.unmatched_computed_indices),
            "match_failure_count" => length(comparison.failures),
            "energy_cluster_count_legacy" => comparison.energy_cluster_count_legacy,
            "energy_cluster_count_computed" => comparison.energy_cluster_count_computed,
            "max_cluster_mean_energy_difference" => comparison.max_cluster_mean_energy_difference,
            "max_matched_row_energy_difference" => comparison.max_matched_row_energy_difference,
            "max_matched_row_l2_difference" => comparison.max_matched_row_l2_difference,
            "max_matched_row_c2_difference" => comparison.max_matched_row_c2_difference,
            "comparison_status" => comparison.pass ? "passed" : "not_passed",
            "energy_clusters" => comparison.clusters)
        push!(tuple_comparisons, comparison_dict)
        append!(matched_rows, comparison.rows)
        append!(match_candidate_rows, [merge(Dict{String,Any}(
            "tuple_id" => comparison.tuple_id), row) for row in comparison.candidate_edges])
        append!(match_failure_rows, [merge(Dict{String,Any}(
            "tuple_id" => comparison.tuple_id), row) for row in comparison.failures])
        if comparison.pass
            legacy_tuples_matched += 1
            legacy_rows_matched += comparison.row_match_count
        else
            all_branches_ready = false
        end
        write_toml_atomic(joinpath(run_directory, "tuple_$(legacy_tuple_id(tuple)).toml"),
            Dict{String,Any}("schema_version" => N8_LEGACY_SCHEMA_VERSION,
                "record_type" => "n8-legacy-tuple-comparison",
                "model" => N8_LEGACY_MODEL, "N" => N8_LEGACY_N,
                "u" => N8_LEGACY_U, "theta" => N8_LEGACY_THETA,
                "hamiltonian_terms" => ["Hden", "Hpair"],
                "hamiltonian_coefficients" => [N8_LEGACY_U, N8_LEGACY_THETA],
                "tuple_comparison" => comparison_dict,
                "exact_L_branch_records" => branches_by_tuple[tuple]))
    end

    raw240_pass = all_branches_ready &&
        completed_branch_count == expected_branch_count &&
        length(branch_summaries) == expected_branch_count &&
        length(tuple_comparisons) == 20 &&
        legacy_tuples_matched == 20 && legacy_rows_matched == 240
    raw240_status = raw240_pass ? "passed" : "not_passed"
    physical_blockers = [
        "The independent raw-basis L2 action witness is not measured; complete N8 physical acceptance and N10 readiness remain blocked.",
        "The eight q=(1,1) global sectors are not run across all allowed ell=0:32; matching 40 levels per sector requires a separate all-ell batch, not only the four L=0/1 K/OPE targets.",
        "The archived q11 CSVs omit per-state H rows; the legacy source can export global levels via run(return_context=true), but that export and row-level comparison are not complete.",
        "Applicable comparisons against nm8_default/nm8_projected_ope diagnostics and derived K2/OPE values are not run.",
        "The six q=(0,0)/(1,1) K/OPE target requests, independent J spectrum, stress holdout, and their channel mappings have not all been accepted by this raw-q00 regression entry point.",
        "No full Hilbert-space spectrum certification is claimed; exact-L windows use guard eigenpairs or compact-operator-basis completion."
    ]
    final_summary = Dict{String,Any}(
        "schema_version" => N8_LEGACY_SCHEMA_VERSION,
        "record_type" => "n8-legacy-240-regression-summary",
        "run_id" => run_id, "run_status" => "completed", "execution_status" => "completed",
        "cluster" => job.cluster,
        "slurm_cluster_name" => job.slurm_cluster_name,
        "slurm_config_cluster_name" => job.slurm_config_cluster_name,
        "slurm_job_id" => job.job_id,
        "run_status_semantics" => "execution completion only; use raw240_gate_status for archive comparison outcome",
        "model" => N8_LEGACY_MODEL, "N" => N8_LEGACY_N,
        "u" => N8_LEGACY_U, "theta" => N8_LEGACY_THETA,
        "hamiltonian_terms" => ["Hden", "Hpair"],
        "hamiltonian_coefficients" => [N8_LEGACY_U, N8_LEGACY_THETA],
        "legacy_source" => abspath(legacy_csv),
        "legacy_source_inventory" => source_inventory,
        "legacy_tuple_fields" => ["particle_hole", "cartan_x1", "cartan_x2", "exchange_x", "rotation_y"],
        "legacy_rows_required" => 240, "legacy_rows_matched" => legacy_rows_matched,
        "match_candidate_edge_count" => length(match_candidate_rows),
        "match_eligible_edge_count" => count(row -> row["candidate_status"] == "eligible", match_candidate_rows),
        "match_failure_count" => length(match_failure_rows),
        "match_candidates_path" => "legacy_raw_match_candidates.csv",
        "match_failures_path" => "legacy_raw_match_failures.csv",
        "legacy_tuples_required" => 20, "legacy_tuples_matched" => legacy_tuples_matched,
        "legacy_spectrum_comparison_status" => raw240_status,
        "raw240_gate_status" => raw240_status,
        "raw240_gate_exit_code" => raw240_pass ? 0 : 1,
        "raw240_gate_scope" => "pre-Kimi raw SO5 archived spectrum only: all 20 physical tuples and all 240 rows",
        "raw240_gate_pass_condition" => "All expected exact-L branches pass; all 20 legacy tuples match; all 240 archived rows match by energy cluster, multiplicity, exact-L L2 label, and C2 within separate comparison tolerances. This is only the raw240 spectrum gate; no independent raw-basis L2 action is measured.",
        "legacy_raw_comparison_status" => raw240_status,
        "q11_additional_gate_status" => "supplemental_incomplete",
        "q11_global_supplemental_status" => "supplemental_incomplete",
        "q11_k_ope_supplemental_status" => "supplemental_incomplete",
        "atlas_supplemental_status" => "supplemental_incomplete",
        "supplemental_statuses_are_independent_of_raw240_gate" => true,
        "q11_global_sectors_required" => 8,
        "q11_global_sectors_computed" => 0,
        "q11_global_exact_L_branch_count_required" => 132,
        "q11_global_exact_L_branch_count_computed" => 0,
        "q11_global_reference_state_count_minimum" => 320,
        "q11_global_reference_state_count_matched" => 0,
        "q11_global_spectrum_status" => "not_run_all_ell_entrypoint_required",
        "q11_archived_per_state_spectrum_rows_available" => false,
        "q11_legacy_per_state_spectrum_reproducible_from_source" => true,
        "q11_legacy_per_state_spectrum_export_status" => "not_generated",
        "q11_k_ope_exact_L_requests_required" => 4,
        "q11_k_ope_exact_L_requests_computed" => 0,
        "q11_legacy_diagnostic_comparison_status" => "not_run",
        "q11_legacy_k2_derived_comparison_status" => "not_run",
        "q11_legacy_projected_ope_comparison_status" => "not_run",
        "q11_additional_gate_contract" => dqcp_n8_q11_gate_contract(),
        "n8_physical_comparison_status" => "not_passed",
        "n8_full_physical_acceptance_status" => "not_passed",
        "physical_comparison_status" => "not_passed",
        "physical_comparison_blockers" => physical_blockers,
        "atlas_validation_state_count_required" => 1440,
        "atlas_validation_state_count_compared" => 0,
        "atlas_validation_status" => "not_run_separate",
        "atlas_coverage_note" => "The pre-Kimi raw 240-row comparison is distinct from the Atlas 20x72 validation data set. This run does not read or compare Atlas rows; Atlas coverage is reported separately and is not implied by raw240 PASS.",
        "exact_L_upper_bound" => N8_LEGACY_LMAX,
        "exact_L_upper_bound_derivation" => "N=8; four flavors fill m=7/2,5/2,3/2,1/2, giving Lmax=4*sum(m)=32.",
        "allowed_exact_L_enumeration" => "For each old PH/C1/C2/X/Ry tuple enumerate every integer ell in 0:32 satisfying (-1)^ell=Ry; two_L=2ell, q=(0,0), C=PH*Ry, X1=C1, X2=C2; omit X when the old exchange_x=0.",
        "per_tuple_exact_L_enumeration" => [Dict("tuple_id" => legacy_tuple_id(tuple),
            "physical_tuple" => legacy_tuple_record(tuple),
            "allowed_ell" => [ell for ell in 0:N8_LEGACY_LMAX if (-1)^ell == tuple[5]],
            "branches_passed" => count(branch -> branch["tuple_id"] == legacy_tuple_id(tuple) && branch["branch_status"] == "passed", branch_summaries))
            for tuple in expected_tuples],
        "solver_requested_method" => "FuzzySphereCore.cached_lowest! (method=:auto)",
        "solver_actual_methods" => sort!(unique!(getindex.(branch_summaries, "solver_actual_method"))),
        "solver_tolerances" => Dict("tol" => config.tol, "atol" => config.atol,
            "H_full_action" => N8_PHYSICS_ACCEPTANCE.h_residual_tol,
            "L2_full_action" => "not_measured_independent_raw_basis_action_witness_absent",
            "C2_full_action" => N8_PHYSICS_ACCEPTANCE.c2_residual_tol,
            "Gram_defect" => N8_PHYSICS_ACCEPTANCE.gram_tol,
            "energy_match" => N8_PHYSICS_ACCEPTANCE.energy_match_tol,
            "L2_match" => N8_PHYSICS_ACCEPTANCE.l2_match_tol,
            "C2_match" => N8_PHYSICS_ACCEPTANCE.c2_match_tol,
            "Casimir_label" => N8_PHYSICS_ACCEPTANCE.casimir_label_tol,
            "energy_cluster" => N8_PHYSICS_ACCEPTANCE.energy_cluster_tol),
        "window_evidence_policy" => "Boundary clusters are extended. Each exact-L branch must have at least two guards after its local lowest-12 cluster or solve its requested compact operator basis completely. A guard does not certify the full Hilbert spectrum.",
        "high_L_dimensions" => filter(branch -> get(branch, "L", -1) >= 30, branch_summaries),
        "full_Hilbert_spectrum_certified" => false,
        "branch_count_expected" => sum(length([ell for ell in 0:N8_LEGACY_LMAX if (-1)^ell == tuple[5]]) for tuple in expected_tuples),
        "branch_count_completed" => length(branch_summaries),
        "branch_count_passed" => count(branch -> branch["branch_status"] == "passed" ||
            legacy_is_empty_branch_status(branch["branch_status"]), branch_summaries),
        "branch_count_empty" => count(branch ->
            legacy_is_empty_branch_status(branch["branch_status"]), branch_summaries),
        "branch_count_failed" => count(branch -> branch["branch_status"] != "passed" &&
            !legacy_is_empty_branch_status(branch["branch_status"]), branch_summaries),
        "failed_branches" => [branch for branch in branch_summaries
            if branch["branch_status"] != "passed" &&
               !legacy_is_empty_branch_status(branch["branch_status"])],
        "tuple_comparisons" => tuple_comparisons,
        "legacy_output_compatibility" => "The old CSV is treated as a raw SO(5) reference only. Schema-less result caches are never loaded as verified spectra.",
        "job" => Dict("cluster" => job.cluster,
            "slurm_cluster_name" => job.slurm_cluster_name,
            "slurm_config_cluster_name" => job.slurm_config_cluster_name,
            "slurm_job_id" => job.job_id,
            "host" => job.host, "julia_threads" => job.julia_threads,
            "cpus_per_task" => job.cpus_per_task,
            "slurm_partition" => job.slurm_partition,
            "slurm_memory_per_node" => job.slurm_memory_per_node),
        "output_directory" => abspath(run_directory))
    write_csv_atomic(joinpath(run_directory, "legacy_raw_match.csv"),
        ["tuple_id", "legacy_rank", "ell", "so5_rep", "c2", "particle_hole",
         "cartan_x1", "cartan_x2", "exchange_x", "rotation_y",
         "zero_weight_multiplicity", "legacy_energy", "computed_energy",
         "energy_difference", "legacy_l2", "computed_l2", "l2_difference",
         "legacy_C2_raw", "computed_C2_label", "C2_difference",
         "computed_H_residual", "computed_C2_full_action_residual", "status"],
        matched_rows)
    write_csv_atomic(joinpath(run_directory, "legacy_raw_match_candidates.csv"),
        ["tuple_id", "legacy_position", "legacy_state_id", "computed_position",
         "computed_state_id", "legacy_cluster_index", "computed_cluster_index",
         "legacy_energy", "computed_energy", "energy_difference", "legacy_L2",
         "computed_L2", "L2_difference", "legacy_C2", "computed_C2",
         "C2_difference", "candidate_status", "failure_reason"], match_candidate_rows)
    write_csv_atomic(joinpath(run_directory, "legacy_raw_match_failures.csv"),
        ["tuple_id", "failure_side", "state_position", "state_id",
         "strict_signature_candidate_count", "eligible_edge_count", "failure_reason"], match_failure_rows)
    write_csv_atomic(joinpath(run_directory, "exact_L_branch_manifest.csv"),
        ["tuple_id", "L", "two_L", "branch_status", "full_dimension", "basis_dimension",
         "window_status", "window_evidence_grade", "published_state_count", "solved_state_count",
         "guard_state_count", "boundary_gap", "solver_actual_method"], branch_summaries)
    merge!(final_summary, n8_acceptance_record())
    n8_write_summary(joinpath(run_directory, "summary.toml"), final_summary)
    write_toml_atomic(joinpath(run_directory, "run_manifest.toml"), merge(metadata,
        Dict("run_status" => final_summary["run_status"],
             "execution_status" => final_summary["execution_status"],
             "run_status_semantics" => final_summary["run_status_semantics"],
             "legacy_spectrum_comparison_status" => raw240_status,
             "raw240_gate_status" => raw240_status,
             "raw240_gate_exit_code" => raw240_pass ? 0 : 1,
             "legacy_raw_comparison_status" => raw240_status,
             "raw240_gate_scope" => final_summary["raw240_gate_scope"],
             "n8_full_physical_acceptance_status" => "not_passed",
             "q11_additional_gate_status" => "supplemental_incomplete",
             "q11_global_supplemental_status" => "supplemental_incomplete",
             "q11_k_ope_supplemental_status" => "supplemental_incomplete",
             "atlas_supplemental_status" => "supplemental_incomplete",
             "supplemental_statuses_are_independent_of_raw240_gate" => true,
             "legacy_rows_matched" => legacy_rows_matched,
             "legacy_tuples_matched" => legacy_tuples_matched,
             "summary_path" => joinpath(run_directory, "summary.toml"))))
    println((stage="n8_legacy_regression_completed", run_id, raw240_gate_status=raw240_status,
        legacy_rows_matched, legacy_tuples_matched,
        physical_comparison_status=final_summary["physical_comparison_status"],
        output=abspath(run_directory)))
    final_summary
end

function main(args=ARGS)
    if length(args) == 1 && args[1] in ("-h", "--help")
        println("Usage: julia --project=. --threads=\$SLURM_CPUS_PER_TASK experiments/n8_legacy_regression.jl LEGACY240.csv OUTPUT_ROOT")
        println("Requires SLURM_JOB_ID, N8_CLUSTER_NAME=cluster-example, and matching SLURM_CLUSTER_NAME/N8_SLURM_CONFIG_CLUSTER=bootstrapcluster.")
        println("Optional environment: N8_INITIAL_NEV, N8_MAX_STATES, N8_SOLVER_TOL, N8_SOLVER_ATOL, N8_SOLVER_MAXITER.")
        return nothing
    end
    length(args) == 2 || error("expected LEGACY240.csv and OUTPUT_ROOT; run with --help for cluster-example usage")
    summary = run_n8_legacy_regression(args[1], args[2])
    summary["raw240_gate_status"] == "passed" ? 0 : 1
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit_code = main()
    isnothing(exit_code) || exit(exit_code)
end
