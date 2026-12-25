"""
N=8 DQCP q=(0,0) Atlas 20-tuple x 72-state comparison.

This is a separate cluster-example-only gate. It requires the Atlas v6
`physical_multiplet_membership.csv`, `spectrum_sector_states.csv`, and
`spectrum_normalized.csv` files,
enumerates every parity-compatible exact-L branch for all 20 physical tuples,
and conservatively requests at least 72 states per nonempty branch. Each local
window is extended through its boundary cluster and must retain two guards or
complete its compact operator basis. The per-tuple low-72 windows are merged
and compared with the 1,440 Atlas rows. A PASS applies only to this Atlas gate;
raw240, q11, K/OPE, J, stress, and overall N=8 acceptance remain separate.

Run only in a cluster-example SLURM job with canonical `N8_CLUSTER_NAME=cluster-example`
and runtime `SLURM_CLUSTER_NAME` matching wrapper-captured
`N8_SLURM_CONFIG_CLUSTER` (`bootstrapcluster`, case-insensitive):
  julia --project=. --threads="\$SLURM_CPUS_PER_TASK" \
    experiments/n8_atlas_regression.jl /shared/atlas/nm8 \
    /shared/scratch/\$USER/n8_atlas

The Atlas directory must contain all three frozen CSV inputs. Sector-state
energy, L2, C2 and archived action residuals join membership rows by
(raw_key, sector_index, state_index); normalized multiplets join by
(physical_key == raw_key). No local calculation or schema-less cache is used
by this entry point.
"""

include(joinpath(@__DIR__, "n8_legacy_regression.jl"))

using SHA

const N8_ATLAS_SCHEMA_VERSION = "n8-atlas-regression/v2"
const N8_ATLAS_MODEL_ID = "so5_dqcp_sp4_half_filled"
const N8_ATLAS_MEMBERSHIP_SHA256 = "3c8be9a1694cb4d8ba48ab137f70f3bef653400486bd81c0767aa39d1903888b"
const N8_ATLAS_SPECTRUM_SHA256 = "607f5da87e622d83639a1e58e81afe6432135e7aeb833269623130b9edbdd1f0"
const N8_ATLAS_NORMALIZED_SHA256 = "c0ad89b130be3ab8f81bb7b62c7cf843bc00b0cbbe6370cee28164ac9286b353"
const N8_ATLAS_NORMALIZED_MULTIPLET_COUNT = 975
const N8_ATLAS_STATES_PER_TUPLE = 72
const N8_ATLAS_REQUIRED_ROWS = 20 * N8_ATLAS_STATES_PER_TUPLE
const N8_ATLAS_TARGET_STATES_PER_EXACT_L = N8_ATLAS_STATES_PER_TUPLE
const N8_ATLAS_MIN_GUARDS = 2

struct AtlasN8State
    physical_tuple::NTuple{5,Int}
    physical_key::String
    physical_rank::Int
    raw_key::String
    sector_index::Int
    state_index::Int
    ell::Int
    so5_rep::String
    parity::String
    physical_key_member_count::Int
    c2_label::Int
    c2_raw::Float64
    l2_raw::Float64
    energy::Float64
    delta::Float64
    source_h_residual::Float64
    source_l2_residual::Float64
    source_c2_residual::Float64
end

struct ComputedAtlasN8State
    physical_tuple::NTuple{5,Int}
    ell::Int
    so5_rep::String
    parity::String
    c2_label::Int
    l2::Float64
    energy::Float64
    norm_error::Float64
    h_residual::Float64
    c2_residual::Float64
    numerical_status::String
    representation_status::String
end

function atlas_tuple_from_row(row)
    legacy_tuple_key(required_int(row, "particle_hole"),
        required_int(row, "cartan_x1"), required_int(row, "cartan_x2"),
        required_int(row, "exchange_x"), required_int(row, "rotation_y"))
end

function atlas_parity_from_tuple(tuple::NTuple{5,Int})
    # Frozen Atlas/KK export contract maps particle_hole directly to parity.
    tuple[1] in (-1, 1) || error("particle-hole character must be +/-1, got $(tuple[1])")
    tuple[1] == 1 ? "+" : "-"
end

function atlas_require_headers(headers, required, label)
    missing = filter(name -> !(name in headers), required)
    isempty(missing) || error("$label is missing required fields: $(join(missing, ", "))")
end

function atlas_validate_source_identity(row, label, row_index)
    required_int(row, "nm") == N8_LEGACY_N || error("$label row $row_index is not N=8")
    row["model_id"] == N8_ATLAS_MODEL_ID ||
        error("$label row $row_index has unexpected model_id=$(row["model_id"])")
end

function atlas_validate_membership_expansion(membership_rows, spectrum_by_key,
        normalized_by_key)
    expected_tuples = Set(expected_legacy_tuples())
    normalized_tuple_by_key = Dict{String,NTuple{5,Int}}()
    for (physical_key, normalized_row) in normalized_by_key
        # The normalized row stores the first (energy-ordered) cluster member
        # as its representative; other members may have different sector tuples.
        normalized_tuple = atlas_tuple_from_row(normalized_row)
        normalized_tuple in expected_tuples ||
            error("Atlas normalized-spectrum row for physical_key=$physical_key has unexpected representative tuple $normalized_tuple")
        normalized_tuple_by_key[physical_key] = normalized_tuple
    end

    seen_membership_keys = Set{Tuple{String,Int,Int}}()
    membership_count_by_physical_key = Dict{String,Int}()
    normalized_representatives_found = Set{String}()
    for (row_index, row) in enumerate(membership_rows)
        atlas_validate_source_identity(row, "Atlas membership", row_index)
        key = (row["raw_key"], required_int(row, "sector_index"),
            required_int(row, "state_index"))
        key in seen_membership_keys && error("Atlas membership key is duplicated: $key")
        push!(seen_membership_keys, key)
        haskey(spectrum_by_key, key) ||
            error("Atlas membership row $row_index has no sector-state row: $key")

        tuple = atlas_tuple_from_row(row)
        tuple in expected_tuples ||
            error("Atlas membership row $row_index has unexpected physical tuple $tuple")
        spectrum_tuple = atlas_tuple_from_row(spectrum_by_key[key])
        tuple == spectrum_tuple || error("Atlas tuple mismatch for membership key $key")

        physical_key = strip(row["physical_key"])
        haskey(normalized_by_key, physical_key) ||
            error("Atlas membership row $row_index has no normalized multiplet for physical_key=$physical_key")
        tuple == normalized_tuple_by_key[physical_key] &&
            push!(normalized_representatives_found, physical_key)
        get!(membership_count_by_physical_key, physical_key, 0)
        membership_count_by_physical_key[physical_key] += 1
    end

    length(membership_rows) == N8_ATLAS_REQUIRED_ROWS ||
        error("Atlas membership has $(length(membership_rows)) rows; expected $N8_ATLAS_REQUIRED_ROWS")
    Set(keys(membership_count_by_physical_key)) == Set(keys(normalized_by_key)) ||
        error("Atlas membership and normalized-spectrum physical-key inventories differ")
    for (physical_key, normalized_row) in normalized_by_key
        normalized_multiplicity = required_int(normalized_row, "zero_weight_multiplicity")
        membership_count = get(membership_count_by_physical_key, physical_key, 0)
        membership_count == normalized_multiplicity ||
            error("Atlas physical_key=$physical_key has $membership_count membership rows, normalized multiplicity=$normalized_multiplicity")
        physical_key in normalized_representatives_found ||
            error("Atlas normalized representative tuple is not a member of physical_key=$physical_key")
    end
    sum(required_int(row, "zero_weight_multiplicity") for row in values(normalized_by_key)) ==
        length(membership_rows) || error("Atlas normalized zero-weight multiplicities do not sum to the membership row count")
    membership_count_by_physical_key
end

function read_atlas_n8_reference(atlas_directory::AbstractString)
    membership_path = joinpath(atlas_directory, "physical_multiplet_membership.csv")
    spectrum_path = joinpath(atlas_directory, "spectrum_sector_states.csv")
    normalized_path = joinpath(atlas_directory, "spectrum_normalized.csv")
    isfile(membership_path) || error("Atlas membership file does not exist: $membership_path")
    isfile(spectrum_path) || error("Atlas sector-state file does not exist: $spectrum_path")
    isfile(normalized_path) || error("Atlas normalized-spectrum file does not exist: $normalized_path")
    membership_sha256 = bytes2hex(SHA.sha256(read(membership_path)))
    spectrum_sha256 = bytes2hex(SHA.sha256(read(spectrum_path)))
    normalized_sha256 = bytes2hex(SHA.sha256(read(normalized_path)))
    membership_sha256 == N8_ATLAS_MEMBERSHIP_SHA256 ||
        error("Atlas membership SHA-256 does not match the frozen Atlas v6 input")
    spectrum_sha256 == N8_ATLAS_SPECTRUM_SHA256 ||
        error("Atlas spectrum SHA-256 does not match the frozen Atlas v6 input")
    normalized_sha256 == N8_ATLAS_NORMALIZED_SHA256 ||
        error("Atlas normalized-spectrum SHA-256 does not match the frozen Atlas v6 input")

    membership_headers, membership_rows = read_csv_table(membership_path)
    spectrum_headers, spectrum_rows = read_csv_table(spectrum_path)
    normalized_headers, normalized_rows = read_csv_table(normalized_path)
    atlas_require_headers(membership_headers,
        ("nm", "model_id", "physical_key", "physical_rank", "raw_key", "sector_index",
         "state_index", "delta", "ell", "so5_rep", "parity", "particle_hole",
         "cartan_x1", "cartan_x2", "exchange_x", "rotation_y"),
        "physical_multiplet_membership.csv")
    atlas_require_headers(spectrum_headers,
        ("nm", "model_id", "raw_key", "sector_index", "state_index", "energy", "delta",
         "l2", "ell", "c2", "so5_rep", "parity", "particle_hole", "cartan_x1", "cartan_x2",
         "exchange_x", "rotation_y", "h_residual", "l2_residual", "c2_residual"),
        "spectrum_sector_states.csv")
    atlas_require_headers(normalized_headers,
        ("nm", "model_id", "rank", "raw_key", "delta", "energy", "l2", "ell", "c2",
         "so5_rep", "parity", "particle_hole", "cartan_x1", "cartan_x2", "exchange_x",
         "rotation_y", "zero_weight_multiplicity"),
        "spectrum_normalized.csv")
    isempty(membership_rows) && error("Atlas membership file contains no rows")
    isempty(spectrum_rows) && error("Atlas sector-state file contains no rows")
    isempty(normalized_rows) && error("Atlas normalized-spectrum file contains no rows")
    length(normalized_rows) == N8_ATLAS_NORMALIZED_MULTIPLET_COUNT ||
        error("Atlas normalized-spectrum has $(length(normalized_rows)) rows; expected $N8_ATLAS_NORMALIZED_MULTIPLET_COUNT")

    normalized_by_key = Dict{String,Dict{String,String}}()
    for (row_index, row) in enumerate(normalized_rows)
        atlas_validate_source_identity(row, "Atlas normalized-spectrum", row_index)
        physical_key = strip(row["raw_key"])
        isempty(physical_key) && error("Atlas normalized-spectrum row $row_index has no physical raw_key")
        haskey(normalized_by_key, physical_key) &&
            error("Atlas normalized-spectrum physical key is duplicated: $physical_key")
        tuple = atlas_tuple_from_row(row)
        parity = strip(row["parity"])
        parity in ("+", "-") || error("Atlas normalized-spectrum row $row_index has invalid parity '$parity'")
        parity == atlas_parity_from_tuple(tuple) ||
            error("Atlas normalized-spectrum row $row_index parity does not equal particle-hole parity")
        ell = required_int(row, "ell")
        0 <= ell <= N8_LEGACY_LMAX || error("Atlas normalized-spectrum ell=$ell is outside the N=8 exact-L bound")
        abs(required_float(row, "l2") - ell * (ell + 1)) <= N8_PHYSICS_ACCEPTANCE.l2_match_tol ||
            error("Atlas normalized-spectrum row $row_index has L2 inconsistent with ell")
        rep = strip(row["so5_rep"])
        isempty(rep) && error("Atlas normalized-spectrum row $row_index has no SO(5) representation")
        c2 = required_float(row, "c2")
        c2_label = try
            n8_casimir_label(c2)
        catch err
            error("Atlas normalized-spectrum row $row_index has nonintegral C2=$c2: $(sprint(showerror, err))")
        end
        required_int(row, "zero_weight_multiplicity") > 0 ||
            error("Atlas normalized-spectrum row $row_index has nonpositive zero_weight_multiplicity")
        normalized_by_key[physical_key] = row
    end

    spectrum_by_key = Dict{Tuple{String,Int,Int},Dict{String,String}}()
    representations_by_c2 = Dict{Int,Set{String}}()
    for (row_index, row) in enumerate(spectrum_rows)
        atlas_validate_source_identity(row, "Atlas sector-state", row_index)
        key = (row["raw_key"], required_int(row, "sector_index"),
            required_int(row, "state_index"))
        haskey(spectrum_by_key, key) && error("Atlas sector-state key is duplicated: $key")
        spectrum_by_key[key] = row
        c2_raw = required_float(row, "c2")
        c2_label = try
            n8_casimir_label(c2_raw)
        catch err
            error("Atlas sector-state row $row_index has nonintegral C2=$c2_raw: $(sprint(showerror, err))")
        end
        rep = strip(row["so5_rep"])
        isempty(rep) && error("Atlas sector-state row $row_index has no SO(5) representation")
        push!(get!(representations_by_c2, c2_label, Set{String}()), rep)
    end
    ambiguous_representations = Dict(c2 => sort!(collect(reps))
        for (c2, reps) in representations_by_c2 if length(reps) != 1)
    isempty(ambiguous_representations) ||
        error("Atlas sector-state C2-to-representation map is ambiguous: $ambiguous_representations")
    representation_by_c2 = Dict(c2 => only(reps)
        for (c2, reps) in representations_by_c2)

    by_tuple = Dict{NTuple{5,Int},Vector{AtlasN8State}}(
        tuple => AtlasN8State[] for tuple in expected_legacy_tuples())
    membership_count_by_physical_key = atlas_validate_membership_expansion(
        membership_rows, spectrum_by_key, normalized_by_key)
    for (row_index, row) in enumerate(membership_rows)
        atlas_validate_source_identity(row, "Atlas membership", row_index)
        key = (row["raw_key"], required_int(row, "sector_index"),
            required_int(row, "state_index"))
        spectrum_row = spectrum_by_key[key]
        tuple = atlas_tuple_from_row(row)
        haskey(by_tuple, tuple) || error("Atlas membership row $row_index has unexpected physical tuple $tuple")
        physical_key = strip(row["physical_key"])
        normalized_row = normalized_by_key[physical_key]

        ell = required_int(row, "ell")
        0 <= ell <= N8_LEGACY_LMAX || error("Atlas ell=$ell is outside the N=8 exact-L bound")
        ell == required_int(spectrum_row, "ell") || error("Atlas ell mismatch for membership key $key")
        (-1)^ell == tuple[5] || error("Atlas row $row_index has L parity inconsistent with Ry")
        rep = strip(row["so5_rep"])
        rep == strip(spectrum_row["so5_rep"]) || error("Atlas representation mismatch for key $key")
        parity = strip(row["parity"])
        parity in ("+", "-") || error("Atlas row $row_index has invalid parity '$parity'")
        parity == strip(spectrum_row["parity"]) || error("Atlas parity mismatch for key $key")
        parity == atlas_parity_from_tuple(tuple) ||
            error("Atlas membership row $row_index parity does not equal particle-hole parity")
        parity == strip(normalized_row["parity"]) ||
            error("Atlas normalized-spectrum parity mismatch for physical_key=$physical_key")
        required_int(normalized_row, "rank") == required_int(row, "physical_rank") ||
            error("Atlas normalized-spectrum rank mismatch for physical_key=$physical_key")
        required_int(normalized_row, "ell") == ell ||
            error("Atlas normalized-spectrum ell mismatch for physical_key=$physical_key")
        strip(normalized_row["so5_rep"]) == rep ||
            error("Atlas normalized-spectrum representation mismatch for physical_key=$physical_key")
        delta = required_float(row, "delta")
        abs(delta - required_float(spectrum_row, "delta")) <= N8_PHYSICS_ACCEPTANCE.energy_match_tol ||
            error("Atlas delta mismatch for key $key")
        abs(delta - required_float(normalized_row, "delta")) <= N8_PHYSICS_ACCEPTANCE.energy_match_tol ||
            error("Atlas normalized-spectrum delta mismatch for physical_key=$physical_key")

        c2_raw = required_float(spectrum_row, "c2")
        c2_label = n8_casimir_label(c2_raw)
        l2 = required_float(spectrum_row, "l2")
        abs(l2 - ell * (ell + 1)) <= N8_PHYSICS_ACCEPTANCE.l2_match_tol ||
            error("Atlas L2 is inconsistent with ell for key $key")
        abs(required_float(normalized_row, "l2") - l2) <= N8_PHYSICS_ACCEPTANCE.l2_match_tol ||
            error("Atlas normalized-spectrum L2 mismatch for physical_key=$physical_key")
        abs(required_float(normalized_row, "c2") - c2_raw) <= N8_PHYSICS_ACCEPTANCE.c2_match_tol ||
            error("Atlas normalized-spectrum C2 mismatch for physical_key=$physical_key")
        abs(required_float(normalized_row, "energy") - required_float(spectrum_row, "energy")) <=
            N8_PHYSICS_ACCEPTANCE.energy_match_tol ||
            error("Atlas normalized-spectrum energy mismatch for physical_key=$physical_key")
        source_h_residual = abs(required_float(spectrum_row, "h_residual"))
        source_l2_residual = abs(required_float(spectrum_row, "l2_residual"))
        source_c2_residual = abs(required_float(spectrum_row, "c2_residual"))
        source_h_residual <= N8_PHYSICS_ACCEPTANCE.source_atlas_h_residual_tol ||
            error("Atlas source H residual exceeds tolerance for key $key")
        source_l2_residual <= N8_PHYSICS_ACCEPTANCE.source_l2_residual_tol ||
            error("Atlas source L2 residual exceeds tolerance for key $key")
        source_c2_residual <= N8_PHYSICS_ACCEPTANCE.source_c2_residual_tol ||
            error("Atlas source C2 residual exceeds tolerance for key $key")

        state = AtlasN8State(tuple, physical_key, required_int(row, "physical_rank"),
            row["raw_key"], key[2], key[3], ell, rep, parity,
            required_int(normalized_row, "zero_weight_multiplicity"), c2_label, c2_raw, l2,
            required_float(spectrum_row, "energy"), delta, source_h_residual,
            source_l2_residual, source_c2_residual)
        push!(by_tuple[tuple], state)
    end

    length(membership_rows) == N8_ATLAS_REQUIRED_ROWS ||
        error("Atlas membership has $(length(membership_rows)) rows; expected $N8_ATLAS_REQUIRED_ROWS")
    Set(keys(membership_count_by_physical_key)) == Set(keys(normalized_by_key)) ||
        error("Atlas membership and normalized-spectrum physical-key inventories differ")
    for (physical_key, normalized_row) in normalized_by_key
        normalized_multiplicity = required_int(normalized_row, "zero_weight_multiplicity")
        membership_count = get(membership_count_by_physical_key, physical_key, 0)
        membership_count == normalized_multiplicity ||
            error("Atlas physical_key=$physical_key has $membership_count membership rows, normalized multiplicity=$normalized_multiplicity")
    end
    sum(required_int(row, "zero_weight_multiplicity") for row in values(normalized_by_key)) ==
        length(membership_rows) || error("Atlas normalized zero-weight multiplicities do not sum to the membership row count")
    expected_tuples = Set(expected_legacy_tuples())
    Set(keys(by_tuple)) == expected_tuples || error("Atlas tuple inventory is incomplete")
    for tuple in expected_legacy_tuples()
        length(by_tuple[tuple]) == N8_ATLAS_STATES_PER_TUPLE ||
            error("Atlas tuple $(legacy_tuple_id(tuple)) has $(length(by_tuple[tuple])) rows; expected $N8_ATLAS_STATES_PER_TUPLE")
        sort!(by_tuple[tuple]; by=state -> (state.energy, state.physical_rank, state.raw_key, state.state_index))
    end
    inventory = Dict{String,Any}(
        "membership_path" => abspath(membership_path),
        "spectrum_path" => abspath(spectrum_path),
        "normalized_spectrum_path" => abspath(normalized_path),
        "membership_sha256" => membership_sha256,
        "spectrum_sha256" => spectrum_sha256,
        "normalized_spectrum_sha256" => normalized_sha256,
        "membership_row_count" => length(membership_rows),
        "sector_state_row_count" => length(spectrum_rows),
        "normalized_multiplet_row_count" => length(normalized_rows),
        "tuple_count" => length(by_tuple),
        "states_per_tuple" => N8_ATLAS_STATES_PER_TUPLE,
        "physical_key_count" => length(normalized_by_key),
        "membership_expansion_count_checked" => true,
        "normalized_representative_membership_checked" => true,
        "normalized_representative_tuple_semantics" => "spectrum_normalized stores the physical-key cluster anchor tuple; each member keeps its full sector tuple, and the anchor tuple must occur among the membership rows for its physical_key",
        "zero_weight_multiplicity_semantics" => "number of Atlas membership rows sharing a physical_key; it is checked at the physical-multiplet level and is not an individual computed Exact-L state label",
        "atlas_parity_mapping" => "parity = sign(particle_hole) = sign(physical_tuple[1]); validated in normalized-spectrum, membership, and sector-state joins",
        "atlas_parity_alias_checked" => true,
        "representation_map_by_C2" => Dict(string(c2) => rep for (c2, rep) in representation_by_c2),
        "source_action_residuals_checked" => true)
    by_tuple, representation_by_c2, normalized_by_key, membership_count_by_physical_key, inventory
end

function atlas_state_signature(state::AtlasN8State)
    q = state.physical_tuple
    # The normalized Atlas multiplicity is a physical_key expansion count,
    # not a label attached to each computed exact-L eigenvector.
    (state.ell, state.so5_rep, state.parity, state.c2_label,
        q[1], q[2], q[3], q[4], q[5])
end

function atlas_state_signature(state::ComputedAtlasN8State)
    q = state.physical_tuple
    (state.ell, state.so5_rep, state.parity, state.c2_label,
        q[1], q[2], q[3], q[4], q[5])
end

atlas_state_energy(state) = state.energy
atlas_is_empty_branch_status(status) = status in ("empty_exact_L_sector", "no_states_in_compact_character")

function atlas_mark_generic_multiplicity_not_in_contract!(record::AbstractDict)
    for state_record in get(record, "states", Any[])
        state_record isa AbstractDict || continue
        if haskey(state_record, "zero_weight_multiplicity")
            state_record["zero_weight_multiplicity"] = "not_in_contract"
        end
        state_record["zero_weight_multiplicity_semantics"] =
            "generic single-state placeholder; Atlas physical_key expansion count is validated separately"
    end
    record["zero_weight_multiplicity_semantics"] =
        "generic helper multiplicity field is not an Atlas physical-multiplet count"
    record
end

function computed_atlas_state(tuple::NTuple{5,Int}, state_record::AbstractDict)
    ComputedAtlasN8State(tuple, Int(state_record["ell"]), string(state_record["so5_rep"]),
        atlas_parity_from_tuple(tuple), Int(state_record["c2"]),
        Float64(state_record["ell"] * (state_record["ell"] + 1)),
        Float64(state_record["energy"]), Float64(state_record["norm_error"]),
        Float64(state_record["H_absolute_residual"]),
        Float64(state_record["C2_full_action_residual"]),
        string(state_record["numerical_status"]), string(state_record["representation_status"]))
end

function compare_atlas_tuple(atlas_states::Vector{AtlasN8State}, computed_window,
                             tuple::NTuple{5,Int}; window_evidence_ok::Bool)
    old_ordered = sort(atlas_states; by=atlas_state_energy)
    new_ordered = sort(collect(computed_window); by=atlas_state_energy)
    old_clusters = energy_clusters(old_ordered, atlas_state_energy)
    new_clusters = energy_clusters(new_ordered, atlas_state_energy)
    cluster_rows = Dict{String,Any}[]
    cluster_ok = length(old_clusters) == length(new_clusters)
    max_cluster_energy_error = 0.0
    cluster_count = max(length(old_clusters), length(new_clusters))
    for cluster_index in 1:cluster_count
        old = cluster_index <= length(old_clusters) ? old_clusters[cluster_index] : AtlasN8State[]
        new = cluster_index <= length(new_clusters) ? new_clusters[cluster_index] : ComputedAtlasN8State[]
        old_center = isempty(old) ? NaN : sum(atlas_state_energy.(old)) / length(old)
        new_center = isempty(new) ? NaN : sum(atlas_state_energy.(new)) / length(new)
        energy_error = isempty(old) || isempty(new) ? Inf : abs(old_center - new_center)
        max_cluster_energy_error = max(max_cluster_energy_error,
            isfinite(energy_error) ? energy_error : Inf)
        old_signatures = sort!(atlas_state_signature.(old); by=string)
        new_signatures = sort!(atlas_state_signature.(new); by=string)
        signatures_ok = old_signatures == new_signatures
        cluster_match = !isempty(old) && !isempty(new) && length(old) == length(new) &&
            isfinite(energy_error) &&
            energy_error <= N8_PHYSICS_ACCEPTANCE.energy_match_tol && signatures_ok
        cluster_ok &= cluster_match
        push!(cluster_rows, Dict{String,Any}(
            "cluster_index" => cluster_index, "atlas_row_count" => length(old),
            "computed_state_count" => length(new), "atlas_mean_energy" => old_center,
            "computed_mean_energy" => new_center, "mean_energy_difference" => energy_error,
            "tuple_ell_representation_C2_parity_match" => signatures_ok,
            "cluster_match" => cluster_match))
    end

    matching = n8_maximum_bipartite_match(old_ordered, new_ordered;
        old_signature=atlas_state_signature, new_signature=atlas_state_signature,
        old_energy=state -> state.energy, new_energy=state -> state.energy,
        old_l2=state -> state.l2_raw, new_l2=state -> state.l2,
        old_c2=state -> state.c2_raw, new_c2=state -> state.c2_label,
        old_cluster=n8_cluster_index_labels(old_clusters),
        new_cluster=n8_cluster_index_labels(new_clusters),
        old_id=(index, state) -> string(state.physical_key, ":", state.physical_rank),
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
    rows = Dict{String,Any}[]
    for (old_index, old_state) in enumerate(old_ordered)
        if haskey(pair_by_old, old_index)
            new_state = new_ordered[pair_by_old[old_index]]
            push!(rows, Dict{String,Any}(
                "tuple_id" => legacy_tuple_id(tuple), "atlas_physical_key" => old_state.physical_key,
                "atlas_physical_rank" => old_state.physical_rank, "atlas_raw_key" => old_state.raw_key,
                "atlas_state_index" => old_state.state_index, "ell" => old_state.ell,
                "so5_rep" => old_state.so5_rep, "parity" => old_state.parity,
                "computed_parity" => new_state.parity,
                "atlas_zero_weight_multiplicity" => old_state.physical_key_member_count,
                "C2" => old_state.c2_label,
                "L2" => old_state.l2_raw, "energy" => old_state.energy,
                "computed_energy" => new_state.energy,
                "energy_difference" => abs(old_state.energy - new_state.energy),
                "computed_L2" => new_state.l2,
                "L2_difference" => abs(old_state.l2_raw - new_state.l2),
                "computed_C2" => new_state.c2_label,
                "C2_difference" => abs(old_state.c2_raw - new_state.c2_label),
                "source_H_residual" => old_state.source_h_residual,
                "source_L2_residual" => old_state.source_l2_residual,
                "source_C2_residual" => old_state.source_c2_residual,
                "computed_norm_error" => new_state.norm_error,
                "computed_H_residual" => new_state.h_residual,
                "computed_C2_full_action_residual" => new_state.c2_residual,
                "computed_numerical_status" => new_state.numerical_status,
                "computed_representation_status" => new_state.representation_status,
                "status" => "matched_by_maximum_bipartite_physical_signature_E_L2_C2"))
        else
            push!(rows, Dict{String,Any}(
                "tuple_id" => legacy_tuple_id(tuple), "atlas_physical_key" => old_state.physical_key,
                "atlas_physical_rank" => old_state.physical_rank, "atlas_raw_key" => old_state.raw_key,
                "atlas_state_index" => old_state.state_index, "ell" => old_state.ell,
                "so5_rep" => old_state.so5_rep, "parity" => old_state.parity,
                "computed_parity" => "not_matched",
                "atlas_zero_weight_multiplicity" => old_state.physical_key_member_count,
                "C2" => old_state.c2_label,
                "L2" => old_state.l2_raw, "energy" => old_state.energy,
                "computed_energy" => "not_matched", "energy_difference" => "not_matched",
                "computed_L2" => "not_matched", "L2_difference" => "not_matched",
                "computed_C2" => "not_matched", "C2_difference" => "not_matched",
                "source_H_residual" => old_state.source_h_residual,
                "source_L2_residual" => old_state.source_l2_residual,
                "source_C2_residual" => old_state.source_c2_residual,
                "computed_H_residual" => "not_available",
                "computed_C2_full_action_residual" => "not_available",
                "computed_numerical_status" => "not_available",
                "computed_representation_status" => "not_available",
                "status" => "unmatched_Atlas:" * get(failure_by_old, old_index,
                    "no_eligible_candidate_edge")))
        end
    end
    extra_count = length(matching.unmatched_new_indices)
    for index in matching.unmatched_new_indices
        state = new_ordered[index]
        push!(rows, Dict{String,Any}(
            "tuple_id" => legacy_tuple_id(tuple), "atlas_physical_key" => "no_atlas_row",
            "atlas_physical_rank" => "no_atlas_row", "atlas_raw_key" => "no_atlas_row",
            "atlas_state_index" => "no_atlas_row", "ell" => state.ell,
            "so5_rep" => state.so5_rep, "parity" => "no_atlas_row",
            "computed_parity" => state.parity, "atlas_zero_weight_multiplicity" => "no_atlas_row",
            "C2" => state.c2_label, "L2" => state.l2,
            "energy" => "not_available", "computed_energy" => state.energy,
            "energy_difference" => "not_matched", "computed_L2" => state.l2,
            "L2_difference" => "not_matched", "computed_C2" => state.c2_label,
            "C2_difference" => "not_matched", "computed_norm_error" => state.norm_error,
            "computed_H_residual" => state.h_residual,
            "computed_C2_full_action_residual" => state.c2_residual,
            "computed_numerical_status" => state.numerical_status,
            "computed_representation_status" => state.representation_status,
            "status" => "extra_computed_without_complete_bipartite_match"))
    end

    numeric_ok = all(state -> state.numerical_status == "passed" &&
        state.representation_status == "passed" && isfinite(state.norm_error) &&
        state.norm_error <= N8_PHYSICS_ACCEPTANCE.gram_tol &&
        isfinite(state.h_residual) && state.h_residual <= N8_PHYSICS_ACCEPTANCE.h_residual_tol &&
        isfinite(state.c2_residual) && state.c2_residual <= N8_PHYSICS_ACCEPTANCE.c2_residual_tol, new_ordered)
    counts_ok = length(old_ordered) == N8_ATLAS_STATES_PER_TUPLE &&
        length(new_ordered) == N8_ATLAS_STATES_PER_TUPLE
    row_match_count = matching.matched_count
    pass = counts_ok && window_evidence_ok && numeric_ok && cluster_ok &&
        matching.perfect_match && row_match_count == N8_ATLAS_STATES_PER_TUPLE && extra_count == 0 &&
        max_row_energy_error <= N8_PHYSICS_ACCEPTANCE.energy_match_tol &&
        max_row_l2_error <= N8_PHYSICS_ACCEPTANCE.l2_match_tol &&
        max_row_c2_error <= N8_PHYSICS_ACCEPTANCE.c2_match_tol
    (; tuple_id=legacy_tuple_id(tuple), pass, atlas_row_count=length(old_ordered),
       computed_state_count=length(new_ordered), row_match_count, extra_count,
       energy_cluster_count_atlas=length(old_clusters),
       energy_cluster_count_computed=length(new_clusters),
       max_cluster_mean_energy_difference=max_cluster_energy_error,
       max_matched_row_energy_difference=max_row_energy_error,
       max_matched_row_l2_difference=max_row_l2_error,
       max_matched_row_c2_difference=max_row_c2_error,
       window_evidence_ok, numeric_ok,
       candidate_edges=matching.candidate_edges, failures=matching.failures,
       candidate_edge_count=matching.candidate_edge_count,
       eligible_edge_count=matching.eligible_edge_count,
       unmatched_legacy_indices=matching.unmatched_old_indices,
       unmatched_computed_indices=matching.unmatched_new_indices,
       clusters=cluster_rows, rows)
end

function atlas_failed_branch(tuple, ell, failure; full_dimension=0)
    record = Dict{String,Any}(
        "schema_version" => N8_ATLAS_SCHEMA_VERSION,
        "record_type" => "n8-atlas-exact-L-branch",
        "model" => N8_LEGACY_MODEL, "N" => N8_LEGACY_N,
        "u" => N8_LEGACY_U, "theta" => N8_LEGACY_THETA,
        "L" => ell, "two_L" => 2ell, "q" => [0, 0],
        "physical_tuple" => legacy_tuple_record(tuple),
        "sector_id" => "dqcp_N8_2L$(2ell)_q0_0_$(legacy_tuple_id(tuple))",
        "branch_status" => "failed", "failure" => failure,
        "window_status" => "not_available", "window_evidence_grade" => "none",
        "published_state_count" => 0, "solved_state_count" => 0,
        "guard_state_count" => 0, "boundary_gap" => "not_available",
        "solver_actual_method" => "not_available", "full_dimension" => full_dimension,
        "basis_dimension" => 0, "states" => Any[])
    (; record, pass=false)
end

function run_n8_atlas_regression(atlas_directory::AbstractString, output_root::AbstractString)
    job = require_clusterseu_job()
    isdir(atlas_directory) || error("Atlas directory does not exist: $atlas_directory")
    config = parse_run_config()
    config.maxstates >= N8_ATLAS_TARGET_STATES_PER_EXACT_L + N8_ATLAS_MIN_GUARDS ||
        error("N8_MAX_STATES must be at least $(N8_ATLAS_TARGET_STATES_PER_EXACT_L + N8_ATLAS_MIN_GUARDS) to certify the Atlas 72-state window with guards")
    timestamp = Dates.format(now(), dateformat"yyyymmdd_HHMMSS")
    run_id = "clusterseu_n8_atlas_$(job.job_id)_r$(job.restart_count)_$(timestamp)"
    mkpath(output_root)
    run_directory = joinpath(output_root, run_id)
    mkdir(run_directory)
    branch_directory = joinpath(run_directory, "exact_L_branches")
    mkpath(branch_directory)
    BLAS.set_num_threads(1)

    metadata = Dict{String,Any}(
        "schema_version" => N8_ATLAS_SCHEMA_VERSION,
        "record_type" => "n8-atlas-regression-run",
        "run_id" => run_id, "run_status" => "running", "execution_status" => "running",
        "cluster" => job.cluster,
        "slurm_cluster_name" => job.slurm_cluster_name,
        "slurm_config_cluster_name" => job.slurm_config_cluster_name,
        "slurm_job_id" => job.job_id, "host" => job.host,
        "deployment_id" => job.deployment_id,
        "source_manifest_sha256" => job.source_manifest_sha256,
        "base_commit" => job.base_commit,
        "julia_version" => string(VERSION), "julia_threads" => job.julia_threads,
        "cpus_per_task" => job.cpus_per_task, "slurm_partition" => job.slurm_partition,
        "slurm_memory_per_node" => job.slurm_memory_per_node,
        "slurm_nodes" => job.slurm_nodes, "blas_threads" => BLAS.get_num_threads(),
        "created" => string(now()), "atlas_directory" => abspath(atlas_directory),
        "output_directory" => abspath(run_directory),
        "model" => N8_LEGACY_MODEL, "model_id" => N8_ATLAS_MODEL_ID,
        "N" => N8_LEGACY_N, "u" => N8_LEGACY_U, "theta" => N8_LEGACY_THETA,
        "hamiltonian_terms" => ["Hden", "Hpair"],
        "hamiltonian_coefficients" => [N8_LEGACY_U, N8_LEGACY_THETA],
        "atlas_tuples_required" => 20,
        "atlas_states_per_tuple_required" => N8_ATLAS_STATES_PER_TUPLE,
        "atlas_rows_required" => N8_ATLAS_REQUIRED_ROWS,
        "atlas_normalized_multiplets_required" => N8_ATLAS_NORMALIZED_MULTIPLET_COUNT,
        "atlas_rows_compared" => 0, "atlas_gate_status" => "not_passed",
        "atlas_gate_exit_code" => 1,
        "atlas_comparison_status" => "not_passed",
        "atlas_window_completeness_status" => "not_passed",
        "atlas_validation_coverage_status" => "not_passed",
        "atlas_parity_comparison_status" => "pending_particle_hole_alias_comparison",
        "atlas_zero_weight_multiplicity_comparison_status" => "pending_physical_key_expansion_comparison",
        "raw240_gate_status" => "not_evaluated_by_atlas_gate",
        "q11_global_supplemental_status" => "supplemental_incomplete",
        "q11_k_ope_supplemental_status" => "supplemental_incomplete",
        "j_spectrum_supplemental_status" => "supplemental_incomplete",
        "stress_holdout_supplemental_status" => "supplemental_incomplete",
        "overall_n8_physical_comparison_status" => "not_passed",
        "full_Hilbert_spectrum_certified" => false,
        "solver_configuration" => Dict("api" => "FuzzySphereCore.cached_lowest!",
            "method_requested" => "auto", "target_states_per_exact_L" => N8_ATLAS_TARGET_STATES_PER_EXACT_L,
            "initial_nev" => config.initial_nev, "maxstates_per_exact_L" => config.maxstates,
            "tol" => config.tol, "atol" => config.atol, "maxiter" => config.maxiter,
            "minimum_guards_after_local_boundary_cluster" => N8_ATLAS_MIN_GUARDS),
        "action_tolerances" => Dict("H_full_action_residual" => N8_PHYSICS_ACCEPTANCE.h_residual_tol,
            "L2_full_action_residual" => "not_measured_independent_raw_basis_action_witness_absent",
            "C2_full_action_residual" => N8_PHYSICS_ACCEPTANCE.c2_residual_tol,
            "Gram_defect" => N8_PHYSICS_ACCEPTANCE.gram_tol,
            "atlas_source_H_residual" => N8_PHYSICS_ACCEPTANCE.source_atlas_h_residual_tol,
            "atlas_source_L2_residual" => N8_PHYSICS_ACCEPTANCE.source_l2_residual_tol,
            "atlas_L2_value_match" => N8_PHYSICS_ACCEPTANCE.l2_match_tol,
            "atlas_source_C2_residual" => N8_PHYSICS_ACCEPTANCE.source_c2_residual_tol,
            "energy_match" => N8_PHYSICS_ACCEPTANCE.energy_match_tol,
            "C2_row_match" => N8_PHYSICS_ACCEPTANCE.c2_match_tol,
            "Casimir_label" => N8_PHYSICS_ACCEPTANCE.casimir_label_tol),
        "energy_match_tolerance" => N8_PHYSICS_ACCEPTANCE.energy_match_tol,
        "energy_cluster_tolerance" => N8_PHYSICS_ACCEPTANCE.energy_cluster_tol,
        "window_evidence_policy" => "Every q00 tuple and parity-compatible exact-L branch requests 72 local states; local boundary clusters are extended and each branch must retain at least two guards or complete its compact operator basis. The merged per-tuple global low-72 cutoff must also have at least two states beyond its complete boundary cluster. This does not certify the full Hilbert spectrum.")
    merge!(metadata, n8_acceptance_record())
    write_toml_atomic(joinpath(run_directory, "run_manifest.toml"), metadata)

    atlas_by_tuple, representation_by_c2, normalized_by_key,
        membership_count_by_physical_key, source_inventory =
        read_atlas_n8_reference(atlas_directory)
    merge!(metadata, Dict("atlas_source_inventory" => source_inventory,
        "membership_row_count" => N8_ATLAS_REQUIRED_ROWS,
        "atlas_gate_status" => "not_passed", "atlas_comparison_status" => "not_passed"))
    write_toml_atomic(joinpath(run_directory, "run_manifest.toml"), metadata)

    parallel = Threads.nthreads() > 1
    expected_tuples = expected_legacy_tuples()
    branch_summaries = Dict{String,Any}[]
    branches_by_tuple = Dict{NTuple{5,Int},Vector{Dict{String,Any}}}(
        tuple => Dict{String,Any}[] for tuple in expected_tuples)
    states_by_tuple = Dict{NTuple{5,Int},Vector{ComputedAtlasN8State}}(
        tuple => ComputedAtlasN8State[] for tuple in expected_tuples)
    tuple_branch_ready = Dict{NTuple{5,Int},Bool}(tuple => true for tuple in expected_tuples)
    completed_branch_count = 0
    expected_branch_count = sum(length([ell for ell in 0:N8_LEGACY_LMAX if (-1)^ell == tuple[5]])
        for tuple in expected_tuples)

    n8_write_summary(joinpath(run_directory, "summary.toml"), Dict{String,Any}(
        "schema_version" => N8_ATLAS_SCHEMA_VERSION, "run_id" => run_id,
        "run_status" => "running", "execution_status" => "running",
        "atlas_tuples_required" => 20, "atlas_tuples_matched" => 0,
        "atlas_rows_required" => N8_ATLAS_REQUIRED_ROWS, "atlas_rows_compared" => 0,
        "atlas_normalized_multiplets_required" => N8_ATLAS_NORMALIZED_MULTIPLET_COUNT,
        "atlas_gate_status" => "not_passed", "atlas_comparison_status" => "not_passed",
        "atlas_gate_exit_code" => 1,
        "atlas_parity_comparison_status" => "pending_particle_hole_alias_comparison",
        "atlas_zero_weight_multiplicity_comparison_status" => "pending_physical_key_expansion_comparison",
        "raw240_gate_status" => "not_evaluated_by_atlas_gate",
        "q11_global_supplemental_status" => "supplemental_incomplete",
        "q11_k_ope_supplemental_status" => "supplemental_incomplete",
        "j_spectrum_supplemental_status" => "supplemental_incomplete",
        "stress_holdout_supplemental_status" => "supplemental_incomplete",
        "overall_n8_physical_comparison_status" => "not_passed",
        "branch_count_expected" => expected_branch_count,
        "branch_count_completed" => 0, "full_Hilbert_spectrum_certified" => false))

    for ell in 0:N8_LEGACY_LMAX
        eligible_tuples = filter(tuple -> (-1)^ell == tuple[5], expected_tuples)
        context_result = try
            (; context=prepare_exact_l_context(ell; parallel), failure=nothing)
        catch err
            (; context=nothing, failure=sprint(showerror, err, catch_backtrace()))
        end
        for tuple in eligible_tuples
            branch = if !isnothing(context_result.failure)
                atlas_failed_branch(tuple, ell, context_result.failure)
            elseif isnothing(context_result.context)
                empty_branch_result(tuple, ell, "empty_exact_L_sector")
            else
                try
                    solve_legacy_branch(tuple, ell, representation_by_c2, config;
                        context=context_result.context, parallel,
                        target_states=N8_ATLAS_TARGET_STATES_PER_EXACT_L)
                catch err
                    atlas_failed_branch(tuple, ell,
                        sprint(showerror, err, catch_backtrace());
                        full_dimension=length(context_result.context.sector))
                end
            end
            filename = "branch_$(legacy_tuple_id(tuple))_L$(lpad(string(ell), 2, '0')).toml"
            atlas_mark_generic_multiplicity_not_in_contract!(branch.record)
            write_toml_atomic(joinpath(branch_directory, filename), branch.record)
            push!(branches_by_tuple[tuple], branch.record)
            push!(branch_summaries, Dict{String,Any}(
                "tuple_id" => legacy_tuple_id(tuple), "L" => ell, "two_L" => 2ell,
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
            for state_record in get(branch.record, "states", Any[])
                push!(states_by_tuple[tuple], computed_atlas_state(tuple, state_record))
            end
            completed_branch_count += 1
        end
        println((stage="atlas_exact_L_batch_complete", ell, completed_branch_count,
            expected_branch_count, branches_in_L=length(eligible_tuples)))
        flush(stdout)
        n8_write_summary(joinpath(run_directory, "summary.toml"), Dict{String,Any}(
            "schema_version" => N8_ATLAS_SCHEMA_VERSION, "run_id" => run_id,
            "run_status" => "running", "execution_status" => "running",
            "atlas_tuples_required" => 20, "atlas_tuples_matched" => 0,
            "atlas_rows_required" => N8_ATLAS_REQUIRED_ROWS, "atlas_rows_compared" => 0,
            "atlas_normalized_multiplets_required" => N8_ATLAS_NORMALIZED_MULTIPLET_COUNT,
            "atlas_gate_status" => "not_passed", "atlas_comparison_status" => "not_passed",
            "atlas_gate_exit_code" => 1,
            "atlas_parity_comparison_status" => "pending_particle_hole_alias_comparison",
            "atlas_zero_weight_multiplicity_comparison_status" => "pending_physical_key_expansion_comparison",
            "raw240_gate_status" => "not_evaluated_by_atlas_gate",
            "q11_global_supplemental_status" => "supplemental_incomplete",
            "q11_k_ope_supplemental_status" => "supplemental_incomplete",
            "j_spectrum_supplemental_status" => "supplemental_incomplete",
            "stress_holdout_supplemental_status" => "supplemental_incomplete",
            "overall_n8_physical_comparison_status" => "not_passed",
            "branch_count_expected" => expected_branch_count,
            "branch_count_completed" => completed_branch_count,
            "branch_count_passed" => count(branch -> branch["branch_status"] == "passed", branch_summaries),
            "branch_count_empty" => count(branch -> atlas_is_empty_branch_status(branch["branch_status"]), branch_summaries),
            "branch_count_failed" => count(branch -> branch["branch_status"] != "passed" &&
                !atlas_is_empty_branch_status(branch["branch_status"]), branch_summaries),
            "high_L_branch_dimension_records" => filter(branch -> get(branch, "L", -1) >= 30, branch_summaries),
            "exact_L_batches_completed" => ell + 1,
            "full_Hilbert_spectrum_certified" => false))
        context_result = nothing
        FuzzySphereCore.MemoryGovernance.clear_workspace_caches!()
        SO5DQCP.clear_atomic_caches!()
        GC.gc()
    end

    tuple_comparisons = Dict{String,Any}[]
    matched_rows = Dict{String,Any}[]
    match_candidate_rows = Dict{String,Any}[]
    match_failure_rows = Dict{String,Any}[]
    atlas_rows_compared = 0
    atlas_tuples_matched = 0
    all_branches_ready = completed_branch_count == expected_branch_count &&
        length(branch_summaries) == expected_branch_count &&
        all(values(tuple_branch_ready))
    per_tuple_windows = Dict{String,Any}[]
    for tuple in expected_tuples
        ordered = sort(states_by_tuple[tuple]; by=atlas_state_energy)
        global_stop = cluster_stop(getfield.(ordered, :energy),
            N8_ATLAS_STATES_PER_TUPLE, N8_PHYSICS_ACCEPTANCE.energy_cluster_tol)
        guard_count = max(0, length(ordered) - global_stop)
        tuple_all_bases_complete = all(branch ->
            get(branch, "window_status", "") in ("sector_basis_complete", "empty_exact_L_sector",
                "no_states_in_compact_character"), branches_by_tuple[tuple])
        window_evidence_ok = global_stop >= N8_ATLAS_STATES_PER_TUPLE &&
            (guard_count >= N8_ATLAS_MIN_GUARDS || tuple_all_bases_complete)
        global_boundary_gap = 0 < global_stop < length(ordered) ?
            ordered[global_stop + 1].energy - ordered[global_stop].energy : NaN
        global_evidence_grade = guard_count >= N8_ATLAS_MIN_GUARDS ? "global_union_guards" :
            tuple_all_bases_complete ? "all_contributing_compact_bases_complete" :
            "insufficient_global_boundary_evidence"
        computed_window = global_stop > 0 ? ordered[1:global_stop] : ComputedAtlasN8State[]
        comparison = compare_atlas_tuple(atlas_by_tuple[tuple], computed_window, tuple;
            window_evidence_ok)
        comparison.pass && tuple_branch_ready[tuple] && (atlas_tuples_matched += 1)
        atlas_rows_compared += comparison.row_match_count
        append!(matched_rows, comparison.rows)
        append!(match_candidate_rows, [merge(Dict{String,Any}(
            "tuple_id" => comparison.tuple_id), row) for row in comparison.candidate_edges])
        append!(match_failure_rows, [merge(Dict{String,Any}(
            "tuple_id" => comparison.tuple_id), row) for row in comparison.failures])
        comparison_dict = Dict{String,Any}(
            "tuple_id" => comparison.tuple_id,
            "physical_tuple" => legacy_tuple_record(tuple),
            "atlas_row_count" => comparison.atlas_row_count,
            "computed_state_count" => comparison.computed_state_count,
            "row_match_count" => comparison.row_match_count,
            "extra_computed_count" => comparison.extra_count,
            "candidate_edge_count" => comparison.candidate_edge_count,
            "eligible_edge_count" => comparison.eligible_edge_count,
            "unmatched_legacy_count" => length(comparison.unmatched_legacy_indices),
            "unmatched_computed_count" => length(comparison.unmatched_computed_indices),
            "match_failure_count" => length(comparison.failures),
            "atlas_energy_cluster_count" => comparison.energy_cluster_count_atlas,
            "computed_energy_cluster_count" => comparison.energy_cluster_count_computed,
            "max_cluster_mean_energy_difference" => comparison.max_cluster_mean_energy_difference,
            "max_matched_row_energy_difference" => comparison.max_matched_row_energy_difference,
            "max_matched_row_l2_difference" => comparison.max_matched_row_l2_difference,
            "max_matched_row_c2_difference" => comparison.max_matched_row_c2_difference,
            "global_cutoff_state_count_including_boundary_cluster" => global_stop,
            "global_guard_state_count" => guard_count,
            "global_boundary_gap" => global_boundary_gap,
            "window_evidence_grade" => global_evidence_grade,
            "window_evidence_status" => window_evidence_ok ? "passed" : "failed",
            "tuple_branch_solvers_status" => tuple_branch_ready[tuple] ? "passed" : "failed",
            "comparison_status" => comparison.pass && tuple_branch_ready[tuple] ? "passed" : "not_passed",
            "clusters" => comparison.clusters)
        push!(tuple_comparisons, comparison_dict)
        push!(per_tuple_windows, Dict{String,Any}(
            "tuple_id" => legacy_tuple_id(tuple), "physical_tuple" => legacy_tuple_record(tuple),
            "atlas_reference_state_count" => length(atlas_by_tuple[tuple]),
            "computed_states_in_merged_window" => length(computed_window),
            "global_cutoff_state_count_including_cluster" => global_stop,
            "global_guard_state_count" => guard_count,
            "global_boundary_gap" => global_boundary_gap,
            "window_evidence_grade" => global_evidence_grade,
            "window_evidence_status" => window_evidence_ok ? "passed" : "failed"))
        write_toml_atomic(joinpath(run_directory, "tuple_$(legacy_tuple_id(tuple)).toml"),
            Dict{String,Any}("schema_version" => N8_ATLAS_SCHEMA_VERSION,
                "record_type" => "n8-atlas-tuple-comparison",
                "tuple_comparison" => comparison_dict,
                "exact_L_branch_records" => branches_by_tuple[tuple]))
    end

    computed_member_match_count = Dict{String,Int}(physical_key => 0
        for physical_key in keys(normalized_by_key))
    successful_row_status = "matched_by_tuple_energy_cluster_parity_and_full_actions"
    for row in matched_rows
        get(row, "status", "") == successful_row_status || continue
        physical_key = string(row["atlas_physical_key"])
        haskey(computed_member_match_count, physical_key) ||
            error("computed Atlas match references unknown physical_key=$physical_key")
        computed_member_match_count[physical_key] += 1
    end
    multiplet_comparisons = Dict{String,Any}[]
    for physical_key in sort!(collect(keys(normalized_by_key)))
        normalized_row = normalized_by_key[physical_key]
        expected_member_count = required_int(normalized_row, "zero_weight_multiplicity")
        membership_count = get(membership_count_by_physical_key, physical_key, 0)
        computed_match_count = get(computed_member_match_count, physical_key, 0)
        passed = membership_count == expected_member_count &&
            computed_match_count == expected_member_count
        push!(multiplet_comparisons, Dict{String,Any}(
            "physical_key" => physical_key,
            "physical_rank" => required_int(normalized_row, "rank"),
            "ell" => required_int(normalized_row, "ell"),
            "so5_rep" => strip(normalized_row["so5_rep"]),
            "parity" => strip(normalized_row["parity"]),
            "normalized_zero_weight_multiplicity" => expected_member_count,
            "membership_member_count" => membership_count,
            "computed_member_match_count" => computed_match_count,
            "status" => passed ? "passed" : "not_passed"))
    end
    atlas_multiplets_matched = count(item -> item["status"] == "passed", multiplet_comparisons)
    multiplicity_gate_pass = length(multiplet_comparisons) == N8_ATLAS_NORMALIZED_MULTIPLET_COUNT &&
        atlas_multiplets_matched == N8_ATLAS_NORMALIZED_MULTIPLET_COUNT
    matched_parity_rows = count(row -> get(row, "status", "") == successful_row_status &&
        get(row, "parity", "") == get(row, "computed_parity", ""), matched_rows)
    parity_gate_pass = get(source_inventory, "atlas_parity_alias_checked", false) &&
        matched_parity_rows == N8_ATLAS_REQUIRED_ROWS && atlas_rows_compared == N8_ATLAS_REQUIRED_ROWS
    multiplicity_status = multiplicity_gate_pass ? "passed" : "not_passed"
    parity_status = parity_gate_pass ? "passed_particle_hole_alias_and_row_match" : "not_passed"

    atlas_gate_pass = all_branches_ready && atlas_tuples_matched == 20 &&
        atlas_rows_compared == N8_ATLAS_REQUIRED_ROWS &&
        length(tuple_comparisons) == 20 && all(item -> item["comparison_status"] == "passed", tuple_comparisons) &&
        multiplicity_gate_pass && parity_gate_pass
    atlas_gate_status = atlas_gate_pass ? "passed" : "not_passed"
    physical_blockers = [
        "The independent raw-basis L2 action witness is not measured; complete N8 physical acceptance and N10 readiness remain blocked.",
        "The independent pre-Kimi raw240 gate was not evaluated by this Atlas runner.",
        "The eight q=(1,1) global spectra, four L=0/1 K/OPE requests, six-request K/OPE comparison, and archived derived K2/OPE comparisons remain supplemental and incomplete.",
        "The independent J and stress holdout spectrum requests remain supplemental and incomplete.",
        "Atlas PASS certifies only the q=(0,0) 20x72 comparison with exact-L window/action checks; no full Hilbert-space spectrum certification is made."
    ]
    multiplicity_gate_pass || push!(physical_blockers,
        "Atlas zero_weight_multiplicity is checked only as normalized physical_key member expansion; its source join or computed member count did not pass.")
    parity_gate_pass || push!(physical_blockers,
        "Atlas parity must equal the physical particle-hole sign and match every computed member; this label gate did not pass.")
    final_summary = Dict{String,Any}(
        "schema_version" => N8_ATLAS_SCHEMA_VERSION,
        "record_type" => "n8-atlas-regression-summary",
        "run_id" => run_id, "run_status" => "completed", "execution_status" => "completed",
        "cluster" => job.cluster,
        "slurm_cluster_name" => job.slurm_cluster_name,
        "slurm_config_cluster_name" => job.slurm_config_cluster_name,
        "slurm_job_id" => job.job_id,
        "model" => N8_LEGACY_MODEL, "model_id" => N8_ATLAS_MODEL_ID,
        "N" => N8_LEGACY_N, "u" => N8_LEGACY_U, "theta" => N8_LEGACY_THETA,
        "hamiltonian_terms" => ["Hden", "Hpair"],
        "hamiltonian_coefficients" => [N8_LEGACY_U, N8_LEGACY_THETA],
        "atlas_source_inventory" => source_inventory,
        "atlas_tuples_required" => 20, "atlas_tuples_matched" => atlas_tuples_matched,
        "atlas_states_per_tuple_required" => N8_ATLAS_STATES_PER_TUPLE,
        "atlas_rows_required" => N8_ATLAS_REQUIRED_ROWS,
        "atlas_rows_compared" => atlas_rows_compared,
        "atlas_normalized_multiplets_required" => N8_ATLAS_NORMALIZED_MULTIPLET_COUNT,
        "atlas_normalized_multiplets_matched" => atlas_multiplets_matched,
        "atlas_zero_weight_multiplicity_comparison_status" => multiplicity_status,
        "zero_weight_multiplicity_contract" => "spectrum_normalized.zero_weight_multiplicity equals the number of membership rows sharing physical_key; membership expansion and successful computed member matches are checked per physical_key. The generic exact-L per-state placeholder is not used.",
        "atlas_parity_comparison_status" => parity_status,
        "atlas_parity_definition" => "Atlas parity is the particle-hole character: parity = sign(PH) = sign(physical_tuple[1]); this mapping is checked in source rows and compared as an explicit computed state label.",
        "atlas_parity_rows_matched" => matched_parity_rows,
        "atlas_gate_status" => atlas_gate_status,
        "atlas_gate_exit_code" => atlas_gate_pass ? 0 : 1,
        "atlas_comparison_status" => atlas_gate_status,
        "atlas_window_completeness_status" => atlas_gate_status,
        "atlas_validation_coverage_status" => atlas_gate_status,
        "atlas_coverage_level" => "q00_exact_L_global_low72_per_each_of_20_physical_tuples",
        "raw240_gate_status" => "not_evaluated_by_atlas_gate",
        "q11_global_supplemental_status" => "supplemental_incomplete",
        "q11_k_ope_supplemental_status" => "supplemental_incomplete",
        "j_spectrum_supplemental_status" => "supplemental_incomplete",
        "stress_holdout_supplemental_status" => "supplemental_incomplete",
        "overall_n8_physical_comparison_status" => "not_passed",
        "physical_comparison_blockers" => physical_blockers,
        "exact_L_upper_bound" => N8_LEGACY_LMAX,
        "exact_L_upper_bound_derivation" => "N=8; four flavors fill m=7/2,5/2,3/2,1/2, giving Lmax=32.",
        "exact_L_enumeration" => "All 20 physical tuples, every integer ell=0:32 satisfying (-1)^ell=Ry, q=(0,0), C=PH*Ry, X1=C1, X2=C2; omit X projection when legacy exchange_x=0.",
        "branch_count_expected" => expected_branch_count,
        "branch_count_completed" => completed_branch_count,
        "branch_count_passed" => count(branch -> branch["branch_status"] == "passed", branch_summaries),
        "branch_count_empty" => count(branch -> atlas_is_empty_branch_status(branch["branch_status"]), branch_summaries),
        "branch_count_failed" => count(branch -> branch["branch_status"] != "passed" &&
            !atlas_is_empty_branch_status(branch["branch_status"]), branch_summaries),
        "failed_branches" => [branch for branch in branch_summaries if
            branch["branch_status"] != "passed" && !atlas_is_empty_branch_status(branch["branch_status"])],
        "per_tuple_windows" => per_tuple_windows,
        "tuple_comparisons" => tuple_comparisons,
        "match_candidate_edge_count" => length(match_candidate_rows),
        "match_eligible_edge_count" => count(row -> row["candidate_status"] == "eligible", match_candidate_rows),
        "match_failure_count" => length(match_failure_rows),
        "match_candidates_path" => "atlas_match_candidates.csv",
        "match_failures_path" => "atlas_match_failures.csv",
        "solver_requested_method" => "FuzzySphereCore.cached_lowest! (method=:auto)",
        "solver_actual_methods" => sort!(unique!(getindex.(branch_summaries, "solver_actual_method"))),
        "solver_tolerances" => Dict("tol" => config.tol, "atol" => config.atol,
            "H_full_action" => N8_PHYSICS_ACCEPTANCE.h_residual_tol,
            "L2_full_action" => "not_measured_independent_raw_basis_action_witness_absent",
            "C2_full_action" => N8_PHYSICS_ACCEPTANCE.c2_residual_tol,
            "Gram_defect" => N8_PHYSICS_ACCEPTANCE.gram_tol,
            "Atlas_source_H_residual" => N8_PHYSICS_ACCEPTANCE.source_atlas_h_residual_tol,
            "Atlas_source_L2_residual" => N8_PHYSICS_ACCEPTANCE.source_l2_residual_tol,
            "Atlas_source_C2_residual" => N8_PHYSICS_ACCEPTANCE.source_c2_residual_tol,
            "energy_match" => N8_PHYSICS_ACCEPTANCE.energy_match_tol,
            "L2_match" => N8_PHYSICS_ACCEPTANCE.l2_match_tol,
            "C2_match" => N8_PHYSICS_ACCEPTANCE.c2_match_tol,
            "Casimir_label" => N8_PHYSICS_ACCEPTANCE.casimir_label_tol,
            "energy_cluster" => N8_PHYSICS_ACCEPTANCE.energy_cluster_tol),
        "all_states_full_H_C2_action_checked" => true,
        "L2_validation" => "Source Atlas L2 action residual is accepted up to 5e-7; computed exact-L ell*(ell+1) is compared to the archived L2 value at 1e-8. This model interface does not apply a separate computed full-L2 action.",
        "window_evidence_policy" => "Each exact-L branch computes at least 72 local states and extends the boundary cluster; retain two guards or complete the compact basis. Merge the complete local windows and require two states beyond each tuple's global 72-state boundary cluster. A failed or budget-limited branch makes atlas_gate_status not_passed.",
        "global_merge_bound" => "Every omitted exact-L state is above at least 72 computed states from that same branch, so it cannot precede per-tuple global rank 72; local boundary clusters are extended before omission. The merged global cutoff and its guards are checked independently.",
        "cutoff_policy" => "Fixed conservative 72-state target per exact-L branch; adaptive lower per-branch cutoffs are not implemented. Any branch unable to retain guards or complete its compact basis fails the Atlas gate.",
        "full_Hilbert_spectrum_certified" => false,
        "n10_gate_effect" => "This Atlas gate is independent; it does not satisfy raw240, q11, K/OPE, J, stress, or overall N8 gates.",
        "output_directory" => abspath(run_directory))

    write_csv_atomic(joinpath(run_directory, "atlas_1440_match.csv"),
        ["tuple_id", "atlas_physical_key", "atlas_physical_rank", "atlas_raw_key",
         "atlas_state_index", "ell", "so5_rep", "parity", "computed_parity",
         "atlas_zero_weight_multiplicity", "C2", "L2", "energy", "computed_energy",
         "energy_difference", "computed_L2", "L2_difference", "computed_C2", "C2_difference",
         "source_H_residual", "source_L2_residual", "source_C2_residual", "computed_norm_error",
         "computed_H_residual", "computed_C2_full_action_residual",
         "computed_numerical_status", "computed_representation_status", "status"], matched_rows)
    write_csv_atomic(joinpath(run_directory, "atlas_match_candidates.csv"),
        ["tuple_id", "legacy_position", "legacy_state_id", "computed_position",
         "computed_state_id", "legacy_cluster_index", "computed_cluster_index",
         "legacy_energy", "computed_energy", "energy_difference", "legacy_L2",
         "computed_L2", "L2_difference", "legacy_C2", "computed_C2",
         "C2_difference", "candidate_status", "failure_reason"], match_candidate_rows)
    write_csv_atomic(joinpath(run_directory, "atlas_match_failures.csv"),
        ["tuple_id", "failure_side", "state_position", "state_id",
         "strict_signature_candidate_count", "eligible_edge_count", "failure_reason"], match_failure_rows)
    write_csv_atomic(joinpath(run_directory, "atlas_physical_multiplet_match.csv"),
        ["physical_key", "physical_rank", "ell", "so5_rep", "parity",
         "normalized_zero_weight_multiplicity", "membership_member_count",
         "computed_member_match_count", "status"], multiplet_comparisons)
    write_csv_atomic(joinpath(run_directory, "exact_L_branch_manifest.csv"),
        ["tuple_id", "L", "two_L", "branch_status", "full_dimension", "basis_dimension",
         "window_status", "window_evidence_grade", "published_state_count", "solved_state_count",
         "guard_state_count", "boundary_gap", "solver_actual_method"], branch_summaries)
    merge!(final_summary, n8_acceptance_record())
    n8_write_summary(joinpath(run_directory, "summary.toml"), final_summary)
    write_toml_atomic(joinpath(run_directory, "run_manifest.toml"), merge(metadata,
        Dict("run_status" => "completed", "execution_status" => "completed",
            "atlas_rows_compared" => atlas_rows_compared,
            "atlas_normalized_multiplets_matched" => atlas_multiplets_matched,
            "atlas_zero_weight_multiplicity_comparison_status" => multiplicity_status,
            "atlas_parity_comparison_status" => parity_status,
            "atlas_tuples_matched" => atlas_tuples_matched,
            "atlas_gate_status" => atlas_gate_status,
            "atlas_gate_exit_code" => atlas_gate_pass ? 0 : 1,
            "atlas_comparison_status" => atlas_gate_status,
            "atlas_window_completeness_status" => atlas_gate_status,
            "atlas_validation_coverage_status" => atlas_gate_status,
            "raw240_gate_status" => "not_evaluated_by_atlas_gate",
            "overall_n8_physical_comparison_status" => "not_passed",
            "summary_path" => joinpath(run_directory, "summary.toml"))))
    println((stage="n8_atlas_regression_completed", run_id,
        atlas_gate_status, atlas_rows_compared, atlas_multiplets_matched,
        atlas_tuples_matched,
        overall_n8_physical_comparison_status=final_summary["overall_n8_physical_comparison_status"],
        output=abspath(run_directory)))
    final_summary
end

function atlas_main(args=ARGS)
    if length(args) == 1 && args[1] in ("-h", "--help")
        println("Usage: julia --project=. --threads=\$SLURM_CPUS_PER_TASK experiments/n8_atlas_regression.jl ATLAS_DIRECTORY OUTPUT_ROOT")
        println("ATLAS_DIRECTORY must contain physical_multiplet_membership.csv, spectrum_sector_states.csv, and spectrum_normalized.csv.")
        println("Requires SLURM_JOB_ID, N8_CLUSTER_NAME=cluster-example, and matching SLURM_CLUSTER_NAME/N8_SLURM_CONFIG_CLUSTER=bootstrapcluster.")
        println("N8_MAX_STATES must be at least 74 for 72 requested states plus two guards.")
        return nothing
    end
    length(args) == 2 || error("expected ATLAS_DIRECTORY and OUTPUT_ROOT; run with --help for cluster-example usage")
    summary = run_n8_atlas_regression(args[1], args[2])
    summary["atlas_gate_status"] == "passed" ? 0 : 1
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit_code = atlas_main()
    isnothing(exit_code) || exit(exit_code)
end
