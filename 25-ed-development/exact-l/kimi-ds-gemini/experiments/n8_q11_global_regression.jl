"""
N=8 DQCP q=(1,1) global exact-L spectrum regression against the frozen
pre-Kimi exporter output.

This is an independent supplemental gate to `n8_legacy_regression.jl`'s
q=(0,0) raw240 comparison. It computes all eight global P/X/Ry sectors by
enumerating every compatible ell=0:32 exact-L branch (132 branches total),
merges each sector's spectrum, and matches energies, ell, C2, energy-cluster
multiplicity, and physical labels against the legacy CSV. The L=0/1 K/OPE
requests and K2/OPE derived observables are outside this entry point.

Run only as a cluster-example Slurm job with canonical `N8_CLUSTER_NAME=cluster-example`
and runtime `SLURM_CLUSTER_NAME` matching wrapper-captured
`N8_SLURM_CONFIG_CLUSTER` (`bootstrapcluster`, case-insensitive):
  julia --project=. --threads="\$SLURM_CPUS_PER_TASK" \
    experiments/n8_q11_global_regression.jl /shared/baselines/legacy-q11 \
    /shared/scratch/\$USER/n8-q11

The legacy directory must contain q11_states.csv, manifest.tsv,
manifest.tsv.sha256, and q11_vectors.jls from `legacy_n8_q11_export.jl`.
Exit code zero certifies the exact-L windows/actions and spectral label,
energy-cluster, and multiplicity comparison only. The exporter stores vectors
in a legacy global M=0 basis while the current solver uses exact-L coupled
multiplicity coordinates; with no audited basis isometry in the export
contract, cross-code degenerate-projector overlap is reported as unavailable.
Consequently this script never marks the complete q11/overall N=8 physical
comparison as passed.

The job writes `summary.toml`, `run_manifest.toml`, one TOML record per
exact-L branch, `exact_L_branch_manifest.csv`,
`q11_global_state_match.csv`, and `q11_global_energy_clusters.csv` below a
unique run directory. The independent q=(0,0) raw240 and Atlas 20x72 gates
remain separate; raw240 covers 240 rows while Atlas requires 1,440 states.
The v6 q11 export publishes at least 40 states per sector, extending the
published window through the complete energy cluster that contains state 40.
Each reference sector also retains at least two solved, reverified guard
vectors after that boundary cluster. The computed global window is compared
through the complete cluster at the actual published reference count and also
requires two guards unless every contributing exact-L compact basis is complete.

The runner requires `SLURM_JOB_ID`, canonical `N8_CLUSTER_NAME=cluster-example`,
and matching runtime `SLURM_CLUSTER_NAME` / wrapper-captured
`N8_SLURM_CONFIG_CLUSTER`. Both Slurm values must normalize to the audited
internal name `bootstrapcluster`; `cluster-example` is not a Slurm cluster name.
"""

include(joinpath(@__DIR__, "n8_legacy_regression.jl"))
include(joinpath(@__DIR__, "legacy_q11_joint_refinement.jl"))

using Serialization

const N8_Q11_SCHEMA_VERSION = "n8-q11-global-regression/v2"
const N8_Q11_EXPORT_SCHEMA_VERSION = "legacy-n8-q11-export/v6"
const N8_Q11_EXPECTED_SOURCE_SHA256 = "93b82e44e3535d79b84d499df170dbf30f9bb0fe889f8d07afd970ea4256eecf"
const N8_Q11_EXPECTED_SECTOR_CONTRACT_SHA256 = "f0304316f710da8f5462747f9ff4df056d1e19a9e3604bac3d2c6d1b5e0e4038"
const N8_Q11_EXPECTED_SECTOR_HELPER_SHA256 = "d8c84d0b9d5523ef0edcbd2ba526275a6858d93ea29fbb96c380dc0d3f691a9f"
const N8_Q11_EXPECTED_PROJECT_SHA256 = "906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514"
const N8_Q11_EXPECTED_MANIFEST_SHA256 = "228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d"
const N8_Q11_EXPECTED_SOURCE_COMMIT = "6cf69dcfa098160a646ac9f014f343f737becc12"
const N8_Q11_EXPECTED_MODEL_ID = "so5_dqcp_sp4_half_filled"
const N8_Q11_REQUIRED_BRANCHES = 132
const N8_Q11_MINIMUM_STATES_PER_SECTOR = 40
const N8_Q11_INITIAL_SOLVER_REQUEST = 48
const N8_Q11_MAXIMUM_SOLVER_REQUEST = 160
const N8_Q11_MINIMUM_GUARDS = 2
const N8_Q11_MINIMUM_REFERENCE_ROWS = 8 * N8_Q11_MINIMUM_STATES_PER_SECTOR

const N8_Q11_SECTORS = (
    (index=1, name="P+_X+_Ry+", tag="q11_P+_X+_Ry+", request="q11_global_P+_X+_Ry+",
        P=1, X=1, Ry=1, target=40, basis_dimension=261_498),
    (index=2, name="P+_X+_Ry-", tag="q11_P+_X+_Ry-", request="q11_global_P+_X+_Ry-",
        P=1, X=1, Ry=-1, target=40, basis_dimension=261_498),
    (index=3, name="P+_X-_Ry+", tag="q11_P+_X-_Ry+", request="q11_global_P+_X-_Ry+",
        P=1, X=-1, Ry=1, target=40, basis_dimension=258_638),
    (index=4, name="P+_X-_Ry-", tag="q11_P+_X-_Ry-", request="q11_global_P+_X-_Ry-",
        P=1, X=-1, Ry=-1, target=40, basis_dimension=258_638),
    (index=5, name="P-_X+_Ry+", tag="q11_P-_X+_Ry+", request="q11_global_P-_X+_Ry+",
        P=-1, X=1, Ry=1, target=40, basis_dimension=258_638),
    (index=6, name="P-_X+_Ry-", tag="q11_P-_X+_Ry-", request="q11_global_P-_X+_Ry-",
        P=-1, X=1, Ry=-1, target=40, basis_dimension=258_638),
    (index=7, name="P-_X-_Ry+", tag="q11_P-_X-_Ry+", request="q11_global_P-_X-_Ry+",
        P=-1, X=-1, Ry=1, target=40, basis_dimension=261_498),
    (index=8, name="P-_X-_Ry-", tag="q11_P-_X-_Ry-", request="q11_global_P-_X-_Ry-",
        P=-1, X=-1, Ry=-1, target=40, basis_dimension=261_498),
)

function q11_external_gate_contract()
    Dict{String,Any}(
        "q00_raw240_scope" => "pre-Kimi q=(0,0): 20 physical tuples x 12 rows each = 240 rows, evaluated by experiments/n8_legacy_regression.jl",
        "q00_raw240_tuple_count_required" => 20,
        "q00_raw240_rows_per_tuple_required" => 12,
        "q00_raw240_row_count_required" => 240,
        "q00_raw240_gate_status_in_this_runner" => "not_evaluated_by_q11_runner",
        "q00_raw240_implies_atlas_pass" => false,
        "atlas_validation_tuple_count_required" => 20,
        "atlas_validation_states_per_tuple_required" => 72,
        "atlas_validation_states_required" => 1440,
        "atlas_validation_states_compared" => 0,
        "atlas_validation_state_count_required" => 1440,
        "atlas_validation_state_count_compared" => 0,
        "atlas_validation_status" => "not_run_separate",
        "atlas_supplemental_status" => "supplemental_incomplete",
        "atlas_coverage_note" => "The pre-Kimi q=(0,0) Atlas window is 20 tuples x 72 states = 1,440 states. This runner only evaluates q=(1,1) global spectra. The q=(0,0) raw240 gate evaluates 20 x 12 = 240 rows and does not satisfy the separate Atlas gate.",
        "atlas_extension_plan" => [
            "Read and schema-check the pre-Kimi physical_multiplet_membership.csv Atlas reference, requiring 72 states for each of the 20 q=(0,0) physical tuples.",
            "Extend the cluster-example-only q=(0,0) exact-L runner to request 72 lowest states per tuple across every parity-compatible ell=0:32 branch, extending the boundary cluster and retaining at least two global guards unless all contributing compact bases are complete.",
            "Reuse the existing q=(0,0) cached exact-L solver and full H/C2 action checks; compare each 72-state tuple by physical characters, ell, SO(5) representation/C2, L2, energy clusters, and multiplicities.",
            "Write one 1,440-row Atlas match table, per-tuple cluster summaries, solver residual/window evidence, and an independent Atlas gate status; leave Atlas incomplete until all required rows and clusters match."],
        "n8_full_q00_reference_window_status" => "incomplete_atlas_gate_not_run",
        "n10_execution_gate" => "blocked_until_n8_raw240_q11_atlas_and_required_physical_gates_pass")
end

function q11_write_summary(path::AbstractString, fields::Dict{String,Any})
    write_toml_atomic(path, merge(n8_deployment_identity_record(),
        q11_external_gate_contract(), n8_acceptance_record(), fields))
end

struct LegacyN8Q11State
    sector_name::String
    sector_tag::String
    index::Int
    ell::Int
    c2_label::Int
    c2_raw::Float64
    l2_raw::Float64
    energy::Float64
    h_residual::Float64
    l2_residual::Float64
    c2_residual::Float64
    vector_norm::Float64
end

q11_sector_spec(name::AbstractString) = begin
    matches = filter(spec -> spec.name == name, N8_Q11_SECTORS)
    length(matches) == 1 || error("unexpected legacy q11 sector name: $name")
    only(matches)
end

q11_physical_record(spec) = Dict{String,Any}(
    "q1" => 1, "q2" => 1, "particle_hole" => spec.P,
    "exchange_x" => spec.X, "rotation_y" => spec.Ry,
    "cartan_x1" => "not_applicable_for_q11",
    "cartan_x2" => "not_applicable_for_q11",
    "legacy_sector_tag" => spec.tag)

function q11_sha256_file(path::AbstractString)
    isfile(path) || error("required q11 export file is missing: $path")
    bytes2hex(sha256(read(path)))
end

function q11_safe_basename(manifest, key)
    haskey(manifest, key) || error("q11 export manifest lacks '$key'")
    name = manifest[key]
    basename(name) == name || error("unsafe path in q11 manifest field $key: $name")
    name
end

function q11_read_manifest(path::AbstractString)
    lines = readlines(path)
    !isempty(lines) || error("q11 export manifest is empty: $path")
    split(chomp(first(lines)), '\t') == ["key", "value"] ||
        error("q11 export manifest header must be 'key<TAB>value'")
    result = Dict{String,String}()
    for line_number in 2:length(lines)
        line = lines[line_number]
        isempty(strip(line)) && continue
        cells = split(chomp(line), '\t'; limit=2)
        length(cells) == 2 || error("malformed q11 manifest line $line_number")
        key, value = strip.(cells)
        isempty(key) && error("q11 manifest line $line_number has an empty key")
        haskey(result, key) && error("duplicate q11 manifest key '$key'")
        result[key] = value
    end
    result
end

function q11_required_manifest_value(manifest, key, expected)
    actual = get(manifest, key, nothing)
    actual == string(expected) || error("q11 manifest $key=$actual, expected $(string(expected))")
    actual
end

function q11_required_manifest_float(manifest, key, expected::Real)
    actual_text = get(manifest, key, nothing)
    actual_text === nothing && error("q11 export manifest lacks '$key'")
    actual = tryparse(Float64, actual_text)
    actual === nothing && error("q11 manifest $key is not a Float64: $actual_text")
    isfinite(actual) && isequal(actual, Float64(expected)) || error(
        "q11 manifest $key=$actual_text, expected $(repr(Float64(expected)))",
    )
    actual
end

function q11_validate_export_provenance(payload, manifest)
    hasproperty(payload, :request) || error("q11 vector payload lacks request metadata")
    hasproperty(payload, :postprocessing) || error("q11 vector payload lacks postprocessing provenance")
    postprocessing = payload.postprocessing
    required_postprocessing = (
        :joint_refinement_version,
        :joint_refinement_source_relative_path,
        :joint_refinement_source_sha256,
        :exporter_source_sha256,
    )
    all(field -> hasproperty(postprocessing, field), required_postprocessing) || error(
        "q11 vector payload postprocessing provenance is incomplete",
    )

    exporter_sha = q11_sha256_file(joinpath(@__DIR__, "legacy_n8_q11_export.jl"))
    refinement_path = "legacy_q11_joint_refinement.jl"
    refinement_sha = q11_sha256_file(joinpath(@__DIR__, refinement_path))
    q11_required_manifest_value(manifest, "exporter_source_sha256", exporter_sha)
    q11_required_manifest_value(manifest, "joint_refinement_source_relative_path", refinement_path)
    q11_required_manifest_value(manifest, "joint_refinement_source_sha256", refinement_sha)
    q11_required_manifest_value(manifest, "joint_refinement_version",
        LegacyQ11JointRefinement.REFINEMENT_VERSION)
    postprocessing.exporter_source_sha256 == manifest["exporter_source_sha256"] || error(
        "q11 payload exporter hash differs from its manifest",
    )
    postprocessing.joint_refinement_source_relative_path ==
        manifest["joint_refinement_source_relative_path"] || error(
        "q11 payload refinement path differs from its manifest",
    )
    postprocessing.joint_refinement_source_sha256 ==
        manifest["joint_refinement_source_sha256"] || error(
        "q11 payload refinement hash differs from its manifest",
    )
    postprocessing.joint_refinement_version == manifest["joint_refinement_version"] || error(
        "q11 payload refinement version differs from its manifest",
    )

    request = payload.request
    request_fields = (
        :eig_tol, :ncv, :num_th, :minimum_states_per_sector,
        :initial_solver_requested_states, :maximum_solver_requested_states,
        :minimum_guard_states, :sector_count, :total_state_count,
        :solver_total_state_count,
    )
    all(field -> hasproperty(request, field), request_fields) || error(
        "q11 vector payload request metadata is incomplete",
    )
    q11_required_manifest_float(manifest, "eig_tol", request.eig_tol)
    q11_required_manifest_value(manifest, "ncv_requested", request.ncv)
    q11_required_manifest_value(manifest, "num_th", request.num_th)
    q11_required_manifest_value(manifest, "minimum_states_per_sector",
        N8_Q11_MINIMUM_STATES_PER_SECTOR)
    q11_required_manifest_value(manifest, "initial_solver_requested_states",
        N8_Q11_INITIAL_SOLVER_REQUEST)
    q11_required_manifest_value(manifest, "maximum_solver_requested_states",
        N8_Q11_MAXIMUM_SOLVER_REQUEST)
    q11_required_manifest_value(manifest, "minimum_states_per_sector",
        request.minimum_states_per_sector)
    q11_required_manifest_value(manifest, "initial_solver_requested_states",
        request.initial_solver_requested_states)
    q11_required_manifest_value(manifest, "maximum_solver_requested_states",
        request.maximum_solver_requested_states)
    q11_required_manifest_value(manifest, "minimum_guard_states", request.minimum_guard_states)
    q11_required_manifest_value(manifest, "sector_count", request.sector_count)
    request.minimum_states_per_sector == N8_Q11_MINIMUM_STATES_PER_SECTOR ||
        error("q11 payload minimum published-state count changed")
    request.initial_solver_requested_states == N8_Q11_INITIAL_SOLVER_REQUEST ||
        error("q11 payload initial solver request changed")
    request.maximum_solver_requested_states == N8_Q11_MAXIMUM_SOLVER_REQUEST ||
        error("q11 payload maximum solver request changed")
    request.minimum_guard_states == N8_Q11_MINIMUM_GUARDS ||
        error("q11 payload minimum guard count changed")
    request.sector_count == length(N8_Q11_SECTORS) ||
        error("q11 payload sector count changed")

    published_total = 0
    solver_total = 0
    for spec in N8_Q11_SECTORS
        prefix = "sector.$(spec.name)."
        published = tryparse(Int, get(manifest, prefix * "published_states", ""))
        solver_requested = tryparse(Int, get(manifest, prefix * "solver_requested_states", ""))
        published !== nothing && published >= N8_Q11_MINIMUM_STATES_PER_SECTOR ||
            error("q11 manifest has an invalid published count for $(spec.name)")
        solver_requested !== nothing &&
            N8_Q11_INITIAL_SOLVER_REQUEST <= solver_requested <= N8_Q11_MAXIMUM_SOLVER_REQUEST ||
            error("q11 manifest has an invalid solver request for $(spec.name)")
        q11_required_manifest_value(manifest, prefix * "minimum_states",
            N8_Q11_MINIMUM_STATES_PER_SECTOR)
        solver_requested - published >= N8_Q11_MINIMUM_GUARDS ||
            error("q11 manifest has too few guards for $(spec.name)")
        q11_required_manifest_value(manifest, prefix * "states", published)
        q11_required_manifest_value(manifest, prefix * "guard_states", solver_requested - published)
        q11_required_manifest_value(manifest, prefix * "guard_state_count", solver_requested - published)
        published_total += published
        solver_total += solver_requested
    end
    request.total_state_count == published_total ||
        error("q11 payload total state count does not equal the published sector counts")
    request.solver_total_state_count == solver_total ||
        error("q11 payload solver total does not equal the sector solver requests")
    q11_required_manifest_value(manifest, "total_state_count", published_total)
    q11_required_manifest_value(manifest, "solver_total_state_count", solver_total)

    return (; verified=true, exporter_source_sha256=exporter_sha,
        joint_refinement_source_sha256=refinement_sha,
        joint_refinement_version=LegacyQ11JointRefinement.REFINEMENT_VERSION,
        request_verified=true)
end

function q11_parse_export_rows(csv_path::AbstractString, manifest)
    headers, rows = read_csv_table(csv_path)
    required = ("model_id", "N", "u0", "v0", "sector_index", "sector",
        "sector_tag", "P", "X", "Ry", "index",
        "basis_dimension", "energy", "ell", "L2", "C2", "H_residual",
        "L2_residual", "C2_residual", "vector_norm")
    missing = filter(name -> !(name in headers), required)
    isempty(missing) || error("q11 CSV lacks required fields: $(join(missing, ", "))")
    expected_total = sum(parse(Int, manifest["sector.$(spec.name).published_states"])
        for spec in N8_Q11_SECTORS)
    expected_total >= N8_Q11_MINIMUM_REFERENCE_ROWS ||
        error("q11 CSV reference window is below the minimum $N8_Q11_MINIMUM_REFERENCE_ROWS rows")
    length(rows) == expected_total ||
        error("q11 CSV has $(length(rows)) rows; manifest publishes $expected_total")

    by_sector = Dict(spec.name => LegacyN8Q11State[] for spec in N8_Q11_SECTORS)
    sector_indices = Dict(spec.name => Set{Int}() for spec in N8_Q11_SECTORS)
    for (row_index, row) in enumerate(rows)
        row["model_id"] == N8_Q11_EXPECTED_MODEL_ID ||
            error("q11 row $row_index has unexpected model_id $(row["model_id"])")
        required_int(row, "N") == 8 || error("q11 row $row_index is not N=8")
        abs(required_float(row, "u0") - N8_LEGACY_U) <= 1e-12 ||
            error("q11 row $row_index has unexpected u0")
        abs(required_float(row, "v0") - N8_LEGACY_THETA) <= 1e-12 ||
            error("q11 row $row_index has unexpected v0")

        spec = q11_sector_spec(row["sector"])
        required_int(row, "sector_index") == spec.index ||
            error("q11 row $row_index has an unexpected sector index for $(spec.name)")
        row["sector_tag"] == spec.tag ||
            error("q11 row $row_index tag $(row["sector_tag"]) mismatches $(spec.name)=$(spec.tag)")
        required_int(row, "P") == spec.P || error("q11 row $row_index has an unexpected P character")
        required_int(row, "X") == spec.X || error("q11 row $row_index has an unexpected X character")
        required_int(row, "Ry") == spec.Ry || error("q11 row $row_index has an unexpected Ry character")
        index = required_int(row, "index")
        index in sector_indices[spec.name] && error("duplicate q11 reference index $index in $(spec.name)")
        push!(sector_indices[spec.name], index)
        required_int(row, "basis_dimension") == spec.basis_dimension ||
            error("q11 row $row_index has an unexpected legacy basis dimension")

        ell = required_int(row, "ell")
        0 <= ell <= N8_LEGACY_LMAX || error("q11 row $row_index has ell outside 0:32")
        (-1)^ell == spec.Ry || error("q11 row $row_index ell parity disagrees with $(spec.tag)")
        l2 = required_float(row, "L2")
        abs(l2 - ell * (ell + 1)) <= N8_PHYSICS_ACCEPTANCE.l2_match_tol ||
            error("q11 row $row_index has inconsistent L2")
        c2 = required_float(row, "C2")
        c2_label = try
            n8_casimir_label(c2)
        catch err
            error("q11 row $row_index has nonintegral C2=$c2: $(sprint(showerror, err))")
        end
        h_residual = required_float(row, "H_residual")
        l2_residual = required_float(row, "L2_residual")
        c2_residual = required_float(row, "C2_residual")
        vector_norm = required_float(row, "vector_norm")
        isapprox(vector_norm, 1.0; atol=N8_PHYSICS_ACCEPTANCE.source_vector_norm_tol, rtol=0) ||
            error("q11 row $row_index has non-unit vector norm $vector_norm")
        h_residual <= N8_PHYSICS_ACCEPTANCE.source_q11_h_residual_tol ||
            error("q11 row $row_index exceeds the legacy H-residual limit")
        l2_residual <= N8_PHYSICS_ACCEPTANCE.source_l2_residual_tol ||
            error("q11 row $row_index exceeds the legacy L2-residual limit")
        c2_residual <= N8_PHYSICS_ACCEPTANCE.source_c2_residual_tol ||
            error("q11 row $row_index exceeds the legacy C2-residual limit")

        push!(by_sector[spec.name], LegacyN8Q11State(spec.name, spec.tag, index,
            ell, c2_label, c2, l2, required_float(row, "energy"), h_residual,
            l2_residual, c2_residual, vector_norm))
    end

    for spec in N8_Q11_SECTORS
        states = by_sector[spec.name]
        expected = parse(Int, manifest["sector.$(spec.name).published_states"])
        expected >= N8_Q11_MINIMUM_STATES_PER_SECTOR ||
            error("q11 sector $(spec.name) publishes fewer than $(N8_Q11_MINIMUM_STATES_PER_SECTOR) rows")
        q11_required_manifest_value(manifest, "sector.$(spec.name).states", expected)
        length(states) == expected ||
            error("q11 sector $(spec.name) has $(length(states)) rows; manifest publishes $expected")
        sort!(states; by=state -> state.index)
        getfield.(states, :index) == collect(1:expected) ||
            error("q11 sector $(spec.name) indices are not contiguous 1:$expected")
        issorted(getfield.(states, :energy)) ||
            error("q11 sector $(spec.name) reference energies are not sorted")
    end
    by_sector
end

function q11_validate_reference_window(sector, spec, csv_states, main_vectors, manifest)
    prefix = "sector.$(spec.name)."
    requested = parse(Int, manifest[prefix * "solver_requested_states"])
    published = length(csv_states)
    published >= N8_Q11_MINIMUM_STATES_PER_SECTOR || error("q11 reference window is too short")
    N8_Q11_INITIAL_SOLVER_REQUEST <= requested <= N8_Q11_MAXIMUM_SOLVER_REQUEST ||
        error("q11 solver request is outside the v6 range in $(spec.name)")
    requested >= published + N8_Q11_MINIMUM_GUARDS ||
        error("q11 v6 requires at least $(N8_Q11_MINIMUM_GUARDS) guards after the published window")
    q11_required_manifest_value(manifest, prefix * "states", published)
    q11_required_manifest_value(manifest, prefix * "published_states", published)
    q11_required_manifest_value(manifest, prefix * "boundary_verified", true)
    hasproperty(sector, :guard_states) || error("q11 v6 payload lacks reference guards")
    guards = sector.guard_states
    length(guards) == requested - published || error("q11 guard inventory mismatch")
    length(guards) >= N8_Q11_MINIMUM_GUARDS || error("q11 reference needs at least two actual guards")
    q11_required_manifest_value(manifest, prefix * "guard_states", length(guards))
    q11_required_manifest_value(manifest, prefix * "guard_state_count", length(guards))
    tolerance = parse(Float64, manifest[prefix * "boundary_energy_cluster_tol"])
    tolerance == N8_PHYSICS_ACCEPTANCE.energy_cluster_tol || error("q11 boundary tolerance changed")
    guard_vectors = Vector{Vector{Float64}}()
    energies = Float64[state.energy for state in csv_states]
    for (position, guard) in enumerate(guards)
        guard.index == published + position || error("q11 guard indices are not contiguous")
        all(isfinite, (guard.energy, guard.l2, guard.c2, guard.h_residual,
            guard.l2_residual, guard.c2_residual, guard.vector_norm)) || error("nonfinite q11 guard diagnostics")
        guard.ell isa Integer && guard.ell >= 0 && (-1)^guard.ell == spec.Ry || error("invalid q11 guard angular momentum")
        abs(guard.l2 - guard.ell * (guard.ell + 1)) <= N8_PHYSICS_ACCEPTANCE.l2_match_tol || error("q11 guard L2 label mismatch")
        n8_casimir_label(guard.c2)
        0 <= guard.h_residual <= N8_PHYSICS_ACCEPTANCE.source_q11_h_residual_tol || error("q11 guard H residual exceeds limit")
        0 <= guard.l2_residual <= N8_PHYSICS_ACCEPTANCE.source_l2_residual_tol || error("q11 guard L2 residual exceeds limit")
        0 <= guard.c2_residual <= N8_PHYSICS_ACCEPTANCE.source_c2_residual_tol || error("q11 guard C2 residual exceeds limit")
        vector = Float64.(guard.vector)
        length(vector) == spec.basis_dimension && all(isfinite, vector) || error("invalid q11 guard vector")
        isapprox(norm(vector), 1; atol=N8_PHYSICS_ACCEPTANCE.source_vector_norm_tol, rtol=0) || error("q11 guard vector norm")
        isapprox(norm(vector), guard.vector_norm; atol=1e-12, rtol=0) || error("q11 guard recorded norm mismatch")
        push!(guard_vectors, vector)
        push!(energies, Float64(guard.energy))
    end
    issorted(energies) || error("q11 main and guard energies are not sorted")
    boundary_start = cluster_start(energies, N8_Q11_MINIMUM_STATES_PER_SECTOR, tolerance)
    boundary_end = cluster_stop(energies, N8_Q11_MINIMUM_STATES_PER_SECTOR, tolerance)
    boundary_end == published || error("q11 published count does not end the complete cluster at the minimum cutoff")
    boundary_size = boundary_end - boundary_start + 1
    q11_required_manifest_value(manifest, prefix * "boundary_cluster_start", boundary_start)
    q11_required_manifest_value(manifest, prefix * "boundary_cluster_end", boundary_end)
    q11_required_manifest_value(manifest, prefix * "boundary_cluster_size", boundary_size)
    gap = energies[published + 1] - energies[published]
    gap > tolerance || error("q11 reference boundary cluster crosses published cutoff")
    isapprox(gap, parse(Float64, manifest[prefix * "boundary_gap_after_published"]);
        atol=1e-12, rtol=1e-10) || error("q11 boundary gap disagrees with payload")
    guards_after_boundary = requested - boundary_end
    guards_after_boundary >= N8_Q11_MINIMUM_GUARDS ||
        error("q11 has fewer than two guards after the complete boundary cluster")
    q11_required_manifest_value(manifest, prefix * "guards_after_boundary_cluster", guards_after_boundary)
    hasproperty(sector, :target_window) || error("q11 payload lacks target-window evidence")
    target_window = sector.target_window
    window_fields = (
        :minimum_states => N8_Q11_MINIMUM_STATES_PER_SECTOR,
        :published_states => published,
        :solver_requested_states => requested,
        :boundary_cluster_start => boundary_start,
        :boundary_cluster_end => boundary_end,
        :boundary_cluster_size => boundary_size,
        :guards_after_boundary_cluster => guards_after_boundary,
        :boundary_verified => true,
    )
    for (field, expected) in window_fields
        hasproperty(target_window, field) || error("q11 target-window evidence lacks $field")
        getproperty(target_window, field) == expected ||
            error("q11 target-window $field disagrees with manifest and vectors")
    end
    hasproperty(target_window, :boundary_gap_after_published) ||
        error("q11 target-window evidence lacks boundary_gap_after_published")
    isapprox(Float64(target_window.boundary_gap_after_published), gap;
        atol=1e-12, rtol=1e-10) || error("q11 target-window gap disagrees with vectors")
    hasproperty(target_window, :boundary_energy_cluster_tol) ||
        error("q11 target-window evidence lacks boundary tolerance")
    Float64(target_window.boundary_energy_cluster_tol) == tolerance ||
        error("q11 target-window tolerance disagrees with manifest")
    all_vectors = hcat(main_vectors, guard_vectors...)
    full_difference = all_vectors' * all_vectors - I
    norm(full_difference) <= N8_PHYSICS_ACCEPTANCE.gram_tol || error("q11 reference main/guard vectors not orthogonal")
    full_max = maximum(abs, full_difference)
    isapprox(full_max, parse(Float64, manifest[prefix * "post_full_gram_max_abs_deviation"]); atol=1e-14, rtol=1e-8) || error("q11 full Gram differs from refinement record")
    for (suffix, field) in (("h", :h_residual), ("l2", :l2_residual), ("c2", :c2_residual))
        observed = max(maximum(getproperty(state, field) for state in csv_states),
            maximum(getproperty(state, field) for state in guards))
        isapprox(observed, parse(Float64, manifest[prefix * "post_max_$(suffix)_residual"]); atol=1e-14, rtol=1e-10) || error("q11 full residual record mismatch")
    end
    (; verified=true, published, requested, boundary_start, boundary_end,
       boundary_size, gap, full_gram_max=full_max)
end

function q11_validate_vector_payload(payload, by_sector, manifest)
    hasproperty(payload, :schema_version) && payload.schema_version == N8_Q11_EXPORT_SCHEMA_VERSION ||
        error("q11 vector payload schema version mismatch")
    hasproperty(payload, :model) && hasproperty(payload, :request) &&
        hasproperty(payload, :provenance) && hasproperty(payload, :sectors) ||
        error("q11 vector payload is missing required top-level fields")
    export_provenance = q11_validate_export_provenance(payload, manifest)
    payload.model.model_id == N8_Q11_EXPECTED_MODEL_ID || error("q11 vector payload model mismatch")
    payload.model.nm == N8_LEGACY_N || error("q11 vector payload N mismatch")
    abs(payload.model.u0 - N8_LEGACY_U) <= 1e-12 || error("q11 vector payload u0 mismatch")
    abs(payload.model.v0 - N8_LEGACY_THETA) <= 1e-12 || error("q11 vector payload v0 mismatch")
    payload.request.minimum_states_per_sector == N8_Q11_MINIMUM_STATES_PER_SECTOR &&
        payload.request.sector_count == length(N8_Q11_SECTORS) &&
        payload.request.total_state_count >= N8_Q11_MINIMUM_REFERENCE_ROWS ||
        error("q11 vector payload sector/state minimum mismatch")
    payload.provenance.source_commit == N8_Q11_EXPECTED_SOURCE_COMMIT ||
        error("q11 vector payload source commit mismatch")
    payload.provenance.source_sha256 == N8_Q11_EXPECTED_SOURCE_SHA256 ||
        error("q11 vector payload source hash mismatch")
    payload.provenance.sector_contract_sha256 == N8_Q11_EXPECTED_SECTOR_CONTRACT_SHA256 ||
        error("q11 vector payload frozen sector-contract hash mismatch")
    payload.provenance.sector_contract_relative_path ==
        joinpath("dqcp_analysis", "so5_dqcp_ope_block.jl") ||
        error("q11 vector payload frozen sector-contract path mismatch")
    payload.provenance.sector_helper_relative_path ==
        joinpath("dqcp_analysis", "so5_dqcp_ope.jl") ||
        error("q11 vector payload frozen sector-contract include path mismatch")
    payload.provenance.sector_helper_sha256 == N8_Q11_EXPECTED_SECTOR_HELPER_SHA256 ||
        error("q11 vector payload frozen sector-contract include hash mismatch")
    payload.provenance.project_sha256 == N8_Q11_EXPECTED_PROJECT_SHA256 ||
        error("q11 vector payload Project hash mismatch")
    payload.provenance.manifest_sha256 == N8_Q11_EXPECTED_MANIFEST_SHA256 ||
        error("q11 vector payload Manifest hash mismatch")
    payload.provenance.cluster_name == "cluster-example" ||
        error("q11 vector payload was not exported on cluster-example")
    payload.provenance.slurm_cluster_name == manifest["slurm_cluster_name"] ||
        error("q11 vector payload and manifest Slurm cluster names differ")
    payload.provenance.slurm_config_cluster_name == manifest["slurm_config_cluster_name"] ||
        error("q11 vector payload and manifest wrapper-captured Slurm names differ")
    payload.provenance.julia_version == manifest["julia_version"] ||
        error("q11 vector payload and manifest Julia versions differ")
    payload.provenance.slurm_job_id == manifest["slurm_job_id"] ||
        error("q11 vector payload and manifest Slurm job ids differ")
    length(payload.sectors) == length(N8_Q11_SECTORS) || error("q11 payload sector count mismatch")
    payload_names = String[sector.name for sector in payload.sectors]
    length(unique(payload_names)) == length(N8_Q11_SECTORS) ||
        error("q11 payload has duplicate sector names")
    Set(payload_names) == Set(spec.name for spec in N8_Q11_SECTORS) ||
        error("q11 payload sector inventory differs from the frozen eight-sector contract")

    orthogonality = Dict{String,Float64}()
    residual_maxima = Dict{String,Any}()
    reference_windows_verified = Dict{String,Bool}()
    for sector in payload.sectors
        spec = q11_sector_spec(sector.name)
        sector.index == spec.index || error("q11 payload sector index mismatch in $(spec.name)")
        sector.tag == spec.tag || error("q11 payload tag mismatch in $(sector.name)")
        sector.P == spec.P && sector.X == spec.X && sector.Ry == spec.Ry ||
            error("q11 payload physical-character mismatch in $(spec.name)")
        sector.basis_dimension == spec.basis_dimension ||
            error("q11 payload basis dimension mismatch in $(sector.name)")
        published = parse(Int, manifest["sector.$(spec.name).published_states"])
        requested = parse(Int, manifest["sector.$(spec.name).solver_requested_states"])
        published >= N8_Q11_MINIMUM_STATES_PER_SECTOR ||
            error("q11 payload published count is below the minimum in $(spec.name)")
        hasproperty(sector, :minimum_states) &&
            sector.minimum_states == N8_Q11_MINIMUM_STATES_PER_SECTOR ||
            error("q11 payload minimum-state metadata mismatch in $(spec.name)")
        hasproperty(sector, :requested_states) && sector.requested_states == published ||
            error("q11 payload requested-state count mismatch in $(spec.name)")
        hasproperty(sector, :published_states) && sector.published_states == published ||
            error("q11 payload published-state count mismatch in $(spec.name)")
        hasproperty(sector, :solver_requested_states) &&
            sector.solver_requested_states == requested ||
            error("q11 payload solver-request count mismatch in $(spec.name)")
        hasproperty(sector, :guard_state_count) &&
            sector.guard_state_count == requested - published ||
            error("q11 payload guard count mismatch in $(spec.name)")
        expected_ncv = min(max(2 * requested, requested + 12), spec.basis_dimension)
        hasproperty(sector, :effective_ncv) && sector.effective_ncv == expected_ncv ||
            error("q11 payload effective ncv mismatch in $(spec.name)")
        length(sector.states) == published || error("q11 payload state count mismatch in $(spec.name)")
        csv_states = by_sector[spec.name]
        length(csv_states) == published || error("q11 CSV/payload published count mismatch in $(spec.name)")
        parse(Int, manifest["sector.$(spec.name).effective_ncv"]) == expected_ncv ||
            error("q11 export effective ncv mismatch in $(spec.name)")
        legacy_max_h = maximum(state.h_residual for state in csv_states)
        manifest_max_h = parse(Float64, manifest["sector.$(spec.name).max_h_residual"])
        isapprox(legacy_max_h, manifest_max_h; atol=1e-14, rtol=1e-10) ||
            error("q11 export max H-residual diagnostic disagrees with its CSV in $(spec.name)")
        legacy_max_l2 = maximum(state.l2_residual for state in csv_states)
        manifest_max_l2 = parse(Float64, manifest["sector.$(spec.name).max_l2_residual"])
        isapprox(legacy_max_l2, manifest_max_l2; atol=1e-14, rtol=1e-10) ||
            error("q11 export max L2-residual diagnostic disagrees with its CSV in $(spec.name)")
        legacy_max_c2 = maximum(state.c2_residual for state in csv_states)
        manifest_max_c2 = parse(Float64, manifest["sector.$(spec.name).max_c2_residual"])
        isapprox(legacy_max_c2, manifest_max_c2; atol=1e-14, rtol=1e-10) ||
            error("q11 export max C2-residual diagnostic disagrees with its CSV in $(spec.name)")
        residual_maxima[spec.name] = Dict("H" => legacy_max_h,
            "L2" => legacy_max_l2, "C2" => legacy_max_c2)
        legacy_norm_deviation = maximum(abs(state.vector_norm - 1.0) for state in csv_states)
        manifest_norm_deviation = parse(Float64,
            manifest["sector.$(spec.name).norm_max_abs_deviation"])
        isapprox(legacy_norm_deviation, manifest_norm_deviation; atol=1e-14, rtol=1e-10) ||
            error("q11 export norm diagnostic disagrees with its CSV in $(spec.name)")
        payload_vectors = Vector{Vector{Float64}}(undef, length(sector.states))
        for (i, state) in enumerate(sector.states)
            state.index == i || error("q11 payload state order is not contiguous in $(spec.name)")
            abs(state.energy - csv_states[i].energy) <= 1e-12 ||
                error("q11 payload energy disagrees with the CSV in $(spec.name), index=$i")
            vector = Float64.(state.vector)
            length(vector) == spec.basis_dimension ||
                error("q11 payload vector dimension mismatch in $(spec.name), index=$i")
            all(isfinite, vector) || error("q11 payload contains non-finite vector entries")
            isapprox(norm(vector), 1.0;
                atol=N8_PHYSICS_ACCEPTANCE.source_vector_norm_tol, rtol=0) ||
                error("q11 payload vector is not normalized in $(spec.name), index=$i")
            payload_vectors[i] = vector
        end
        V = hcat(payload_vectors...)
        gram_difference = V' * V - I
        gram_max_abs_deviation = maximum(abs, gram_difference)
        manifest_gram_defect = parse(Float64,
            manifest["sector.$(spec.name).gram_max_abs_deviation"])
        isapprox(gram_max_abs_deviation, manifest_gram_defect; atol=1e-14, rtol=1e-8) ||
            error("q11 export Gram diagnostic disagrees with the vector payload in $(spec.name)")
        defect = norm(gram_difference)
        isfinite(defect) && defect <= N8_PHYSICS_ACCEPTANCE.gram_tol ||
            error("q11 legacy vectors are not mutually orthonormal in $(spec.name): defect=$defect")
        orthogonality[spec.name] = defect
        reference_window = q11_validate_reference_window(sector, spec, csv_states, V, manifest)
        reference_windows_verified[spec.name] = reference_window.verified
    end
    (; sector_count=length(payload.sectors),
       vector_count=sum(length(sector.states) for sector in payload.sectors),
       max_orthogonality_defect=maximum(values(orthogonality); init=0.0),
       orthogonality_by_sector=orthogonality,
       legacy_residual_maxima_by_sector=residual_maxima,
       reference_windows_verified,
       export_provenance_verified=export_provenance.verified,
       cross_code_basis_map_status="unavailable_in_legacy_export_contract")
end

function q11_read_and_verify_export(export_directory::AbstractString)
    isdir(export_directory) || error("legacy q11 export directory does not exist: $export_directory")
    manifest_path = joinpath(export_directory, "manifest.tsv")
    manifest_hash_path = joinpath(export_directory, "manifest.tsv.sha256")
    manifest = q11_read_manifest(manifest_path)
    hash_lines = split(strip(read(manifest_hash_path, String)))
    !isempty(hash_lines) || error("q11 manifest checksum file is empty")
    actual_manifest_sha = q11_sha256_file(manifest_path)
    lowercase(first(hash_lines)) == actual_manifest_sha || error("q11 manifest SHA256 verification failed")

    q11_required_manifest_value(manifest, "schema_version", N8_Q11_EXPORT_SCHEMA_VERSION)
    q11_required_manifest_value(manifest, "export_status", "complete")
    q11_required_manifest_value(manifest, "model_id", N8_Q11_EXPECTED_MODEL_ID)
    q11_required_manifest_value(manifest, "N", N8_LEGACY_N)
    q11_required_manifest_value(manifest, "u0", repr(N8_LEGACY_U))
    q11_required_manifest_value(manifest, "v0", repr(N8_LEGACY_THETA))
    q11_required_manifest_value(manifest, "source_commit", N8_Q11_EXPECTED_SOURCE_COMMIT)
    q11_required_manifest_value(manifest, "source_path", joinpath("dqcp_k_projection", "dqcp_k_projection.jl"))
    q11_required_manifest_value(manifest, "source_sha256", N8_Q11_EXPECTED_SOURCE_SHA256)
    q11_required_manifest_value(manifest, "sector_contract_path",
        joinpath("dqcp_analysis", "so5_dqcp_ope_block.jl"))
    q11_required_manifest_value(manifest, "sector_contract_sha256",
        N8_Q11_EXPECTED_SECTOR_CONTRACT_SHA256)
    q11_required_manifest_value(manifest, "sector_helper_relative_path",
        joinpath("dqcp_analysis", "so5_dqcp_ope.jl"))
    q11_required_manifest_value(manifest, "sector_helper_sha256",
        N8_Q11_EXPECTED_SECTOR_HELPER_SHA256)
    q11_required_manifest_value(manifest, "reference_spectrum_origin",
        "recomputed_from_frozen_pre_kimi_projection_source")
    q11_required_manifest_value(manifest, "sector_builder_method",
        "sidecar_Basis(cfs11,[PH,X,Ry],qnf11)_using_hashed_WEIGHT11_SECTORS")
    q11_required_manifest_value(manifest, "legacy_cache_policy", "no_archived_sector_cache_loaded")
    q11_required_manifest_value(manifest, "project_sha256", N8_Q11_EXPECTED_PROJECT_SHA256)
    q11_required_manifest_value(manifest, "manifest_sha256", N8_Q11_EXPECTED_MANIFEST_SHA256)
    q11_required_manifest_value(manifest, "FuzzifiED_version", "1.3.0")
    q11_required_manifest_value(manifest, "cluster_name", "cluster-example")
    N8ClusterIdentity.validate_slurm_cluster_names(
        get(manifest, "slurm_cluster_name", ""),
        get(manifest, "slurm_config_cluster_name", ""),
    )
    q11_required_manifest_value(manifest, "blas_threads", 1)
    q11_required_manifest_value(manifest, "num_th", manifest["julia_threads"])
    q11_required_manifest_value(manifest, "sector_count", length(N8_Q11_SECTORS))
    q11_required_manifest_value(manifest, "minimum_states_per_sector",
        N8_Q11_MINIMUM_STATES_PER_SECTOR)
    q11_required_manifest_value(manifest, "initial_solver_requested_states",
        N8_Q11_INITIAL_SOLVER_REQUEST)
    q11_required_manifest_value(manifest, "maximum_solver_requested_states",
        N8_Q11_MAXIMUM_SOLVER_REQUEST)
    q11_required_manifest_value(manifest, "minimum_guard_states", N8_Q11_MINIMUM_GUARDS)
    evidence_path = joinpath(export_directory, q11_safe_basename(manifest, "joint_refinement_evidence_file"))
    q11_sha256_file(evidence_path) == lowercase(manifest["joint_refinement_evidence_sha256"]) ||
        error("q11 refinement evidence checksum mismatch")
    parse(Int, manifest["num_th"]) >= 1 || error("legacy q11 export recorded invalid thread count")

    csv_path = joinpath(export_directory, q11_safe_basename(manifest, "csv_file"))
    payload_path = joinpath(export_directory, q11_safe_basename(manifest, "vector_payload_file"))
    q11_sha256_file(csv_path) == lowercase(manifest["csv_sha256"]) ||
        error("q11 CSV checksum does not match export manifest")
    q11_sha256_file(payload_path) == lowercase(manifest["vector_payload_sha256"]) ||
        error("q11 vector payload checksum does not match export manifest")

    by_sector = q11_parse_export_rows(csv_path, manifest)
    for spec in N8_Q11_SECTORS
        prefix = "sector.$(spec.name)."
        q11_required_manifest_value(manifest, prefix * "index", spec.index)
        q11_required_manifest_value(manifest, prefix * "tag", spec.tag)
        q11_required_manifest_value(manifest, prefix * "P", spec.P)
        q11_required_manifest_value(manifest, prefix * "X", spec.X)
        q11_required_manifest_value(manifest, prefix * "Ry", spec.Ry)
        q11_required_manifest_value(manifest, prefix * "basis_dimension", spec.basis_dimension)
        published = parse(Int, manifest[prefix * "published_states"])
        q11_required_manifest_value(manifest, prefix * "minimum_states",
            N8_Q11_MINIMUM_STATES_PER_SECTOR)
        q11_required_manifest_value(manifest, prefix * "states", published)
        q11_required_manifest_value(manifest, prefix * "published_states", published)
    end
    payload = open(deserialize, payload_path)
    payload_audit = q11_validate_vector_payload(payload, by_sector, manifest)
    (; manifest, by_sector, payload_audit,
       legacy_slurm_cluster_name=manifest["slurm_cluster_name"],
       legacy_slurm_config_cluster_name=manifest["slurm_config_cluster_name"],
       csv_sha256=lowercase(manifest["csv_sha256"]),
       vector_payload_sha256=lowercase(manifest["vector_payload_sha256"]),
       manifest_sha256=actual_manifest_sha)
end

function q11_state_signature(state)
    (Int(state.ell), Int(state.c2_label))
end

q11_state_energy(state) = Float64(state.energy)

function q11_compare_global_sector(spec, legacy_states, computed_states,
                                   branch_ready::Bool, global_guard_count::Int,
                                   boundary_cluster_size::Int,
                                   all_exact_l_bases_complete::Bool;
                                   reference_window_verified::Bool=false)
    old_ordered = sort(collect(legacy_states); by=state -> (state.energy, state.ell, state.c2_label))
    new_ordered = sort(collect(computed_states); by=state -> (state.energy, state.ell, state.c2_label))
    old_clusters = energy_clusters(old_ordered, q11_state_energy)
    new_clusters = energy_clusters(new_ordered, q11_state_energy)
    cluster_records = Dict{String,Any}[]
    cluster_ok = length(old_clusters) == length(new_clusters)
    max_cluster_energy_difference = 0.0
    for cluster_index in 1:max(length(old_clusters), length(new_clusters))
        old_cluster = cluster_index <= length(old_clusters) ? old_clusters[cluster_index] : LegacyN8Q11State[]
        new_cluster = cluster_index <= length(new_clusters) ? new_clusters[cluster_index] : eltype(new_ordered)[]
        old_mean = isempty(old_cluster) ? NaN : sum(q11_state_energy.(old_cluster)) / length(old_cluster)
        new_mean = isempty(new_cluster) ? NaN : sum(q11_state_energy.(new_cluster)) / length(new_cluster)
        mean_error = isempty(old_cluster) || isempty(new_cluster) ? Inf : abs(old_mean - new_mean)
        max_cluster_energy_difference = max(max_cluster_energy_difference,
            isfinite(mean_error) ? mean_error : Inf)
        old_labels = sort!(q11_state_signature.(old_cluster); by=string)
        new_labels = sort!(q11_state_signature.(new_cluster); by=string)
        labels_match = old_labels == new_labels
        multiplicity_match = length(old_cluster) == length(new_cluster)
        cluster_match = !isempty(old_cluster) && !isempty(new_cluster) &&
            multiplicity_match && labels_match && isfinite(mean_error) &&
            mean_error <= N8_PHYSICS_ACCEPTANCE.energy_match_tol
        cluster_ok &= cluster_match
        push!(cluster_records, Dict{String,Any}(
            "cluster_index" => cluster_index,
            "legacy_count" => length(old_cluster), "computed_count" => length(new_cluster),
            "legacy_mean_energy" => old_mean, "computed_mean_energy" => new_mean,
            "mean_energy_difference" => mean_error,
            "ell_c2_labels_match" => labels_match,
            "multiplicity_match" => multiplicity_match,
            "cluster_match" => cluster_match))
    end

    matching = n8_maximum_bipartite_match(old_ordered, new_ordered;
        old_signature=q11_state_signature, new_signature=q11_state_signature,
        old_energy=q11_state_energy, new_energy=q11_state_energy,
        old_l2=state -> state.l2_raw, new_l2=state -> state.l2,
        old_c2=state -> state.c2_raw, new_c2=state -> state.c2_label,
        old_cluster=n8_cluster_index_labels(old_clusters),
        new_cluster=n8_cluster_index_labels(new_clusters),
        old_id=(index, state) -> state.index,
        new_id=(index, state) -> string(state.branch_id, ":", state.local_index))
    pair_by_old = Dict(old_index => new_index for (old_index, new_index) in matching.matches)
    failure_by_old = Dict(Int(failure["state_position"]) => failure["failure_reason"]
        for failure in matching.failures if failure["failure_side"] == "legacy")
    row_records = Dict{String,Any}[]
    max_row_energy_difference = 0.0
    max_row_l2_difference = 0.0
    max_row_c2_difference = 0.0
    for (old_index, new_index) in matching.matches
        old_state = old_ordered[old_index]
        new_state = new_ordered[new_index]
        max_row_energy_difference = max(max_row_energy_difference,
            abs(new_state.energy - old_state.energy))
        max_row_l2_difference = max(max_row_l2_difference,
            abs(new_state.l2 - old_state.l2_raw))
        max_row_c2_difference = max(max_row_c2_difference,
            abs(new_state.c2_label - old_state.c2_raw))
    end
    for (old_index, old_state) in enumerate(old_ordered)
        if !haskey(pair_by_old, old_index)
            push!(row_records, Dict{String,Any}(
                "physical_sector" => spec.request, "legacy_sector" => spec.name,
                "legacy_index" => old_state.index, "ell" => old_state.ell,
                "legacy_C2" => old_state.c2_raw, "legacy_energy" => old_state.energy,
                "legacy_H_residual" => old_state.h_residual,
                "legacy_L2_residual" => old_state.l2_residual,
                "legacy_C2_residual" => old_state.c2_residual,
                "computed_energy" => "not_matched", "energy_difference" => "not_matched",
                "status" => "unmatched_legacy:" * get(failure_by_old, old_index,
                    "no_eligible_candidate_edge")))
            continue
        end
        new_state = new_ordered[pair_by_old[old_index]]
        energy_error = abs(new_state.energy - old_state.energy)
        l2_error = abs(new_state.l2 - old_state.l2_raw)
        c2_error = abs(new_state.c2_label - old_state.c2_raw)
        push!(row_records, Dict{String,Any}(
            "physical_sector" => spec.request, "legacy_sector" => spec.name,
            "legacy_index" => old_state.index, "computed_branch_id" => new_state.branch_id,
            "computed_local_index" => new_state.local_index,
            "P" => spec.P, "X" => spec.X, "Ry" => spec.Ry,
            "ell" => old_state.ell, "legacy_C2" => old_state.c2_raw,
            "legacy_H_residual" => old_state.h_residual,
            "legacy_L2_residual" => old_state.l2_residual,
            "legacy_C2_residual" => old_state.c2_residual,
            "legacy_vector_norm" => old_state.vector_norm,
            "computed_C2" => new_state.c2_label, "legacy_energy" => old_state.energy,
            "computed_energy" => new_state.energy, "energy_difference" => energy_error,
            "legacy_L2" => old_state.l2_raw, "computed_L2" => new_state.l2,
            "L2_difference" => l2_error,
            "computed_H_full_action_residual" => new_state.h_residual,
            "computed_C2_full_action_residual" => new_state.c2_residual,
            "status" => "matched_by_maximum_bipartite_physical_signature_E_L2_C2"))
    end
    extra_indices = copy(matching.unmatched_new_indices)
    for index in extra_indices
        state = new_ordered[index]
        failure = only(filter(item -> item["failure_side"] == "computed" &&
            Int(item["state_position"]) == index, matching.failures))
        push!(row_records, Dict{String,Any}(
            "physical_sector" => spec.request, "legacy_sector" => spec.name,
            "legacy_index" => "no_legacy_row", "computed_branch_id" => state.branch_id,
            "computed_local_index" => state.local_index,
            "P" => spec.P, "X" => spec.X, "Ry" => spec.Ry,
            "ell" => state.ell, "legacy_C2" => "not_available",
            "computed_C2" => state.c2_label, "legacy_energy" => "not_available",
            "computed_energy" => state.energy, "energy_difference" => "not_matched",
            "status" => "extra_computed:" * string(failure["failure_reason"])))
    end

    counts_match = length(old_ordered) == spec.target && length(new_ordered) == spec.target
    # The v6 reference must carry independently checked old-side guards.
    # Counts must still equal the requested target after extending the computed
    # boundary cluster; a cluster crossing the target is never truncated here.
    matched_count = matching.matched_count
    pass = branch_ready && counts_match && cluster_ok && matching.perfect_match &&
        matched_count == spec.target &&
        isempty(extra_indices) && (global_guard_count >= 2 || all_exact_l_bases_complete) &&
        reference_window_verified && boundary_cluster_size >= 1 &&
        max_cluster_energy_difference <= N8_PHYSICS_ACCEPTANCE.energy_match_tol &&
        max_row_energy_difference <= N8_PHYSICS_ACCEPTANCE.energy_match_tol &&
        max_row_l2_difference <= N8_PHYSICS_ACCEPTANCE.l2_match_tol &&
        max_row_c2_difference <= N8_PHYSICS_ACCEPTANCE.c2_match_tol
    (; pass, spec.name, physical_sector=spec.request,
       legacy_row_count=length(old_ordered), computed_state_count=length(new_ordered),
       matched_count, extra_count=length(extra_indices),
       branch_windows_passed=branch_ready, global_guard_count,
       all_exact_l_bases_complete, reference_window_verified,
       boundary_cluster_size, energy_cluster_count_legacy=length(old_clusters),
       energy_cluster_count_computed=length(new_clusters),
       max_cluster_energy_difference, max_row_energy_difference,
       max_row_l2_difference, max_row_c2_difference,
       candidate_edges=matching.candidate_edges, failures=matching.failures,
       candidate_edge_count=matching.candidate_edge_count,
       eligible_edge_count=matching.eligible_edge_count,
       unmatched_legacy_indices=matching.unmatched_old_indices,
       unmatched_computed_indices=matching.unmatched_new_indices,
       cluster_records, row_records)
end

function q11_failure_branch(spec, ell, reason; full_dimension=0)
    synthetic_tuple = (spec.P, 1, 1, spec.X, spec.Ry)
    physical_record = q11_physical_record(spec)
    sector_id = "dqcp_N8_2L$(2ell)_q1_1_$(spec.tag)"
    chars = (; C=spec.P * (-1)^ell, X1=nothing, X2=nothing, X=spec.X)
    record = Dict{String,Any}(
        "schema_version" => N8_Q11_SCHEMA_VERSION,
        "record_type" => "n8-q11-global-exact-L-branch",
        "model" => "dqcp", "N" => 8, "u" => N8_LEGACY_U,
        "theta" => N8_LEGACY_THETA, "q" => [1, 1], "L" => ell,
        "two_L" => 2ell, "sector_id" => sector_id,
        "physical_sector" => spec.request, "physical_tuple" => physical_record,
        "compact_characters" => Dict("C" => chars.C, "X1" => "not_requested",
            "X2" => "not_requested", "X" => spec.X),
        "full_dimension" => full_dimension, "basis_dimension" => 0,
        "branch_status" => "failed", "failure" => reason,
        "window_status" => "not_available", "window_evidence_grade" => "none",
        "published_state_count" => 0, "solved_state_count" => 0,
        "guard_state_count" => 0, "states" => Any[])
    (; record, published=NamedTuple[], pass=false)
end

function run_n8_q11_global_regression(export_directory::AbstractString,
                                      output_root::AbstractString)
    job = require_clusterseu_job()
    cpus_per_task = tryparse(Int, job.cpus_per_task)
    cpus_per_task !== nothing && cpus_per_task == Threads.nthreads() ||
        error("Julia thread count ($(Threads.nthreads())) must equal SLURM_CPUS_PER_TASK=$(job.cpus_per_task)")
    config = parse_run_config()
    config.maxstates >= N8_Q11_INITIAL_SOLVER_REQUEST ||
        error("N8_MAX_STATES must be at least $N8_Q11_INITIAL_SOLVER_REQUEST")
    config.maxstates <= N8_Q11_MAXIMUM_SOLVER_REQUEST ||
        error("N8_MAX_STATES exceeds the v6 maximum of $N8_Q11_MAXIMUM_SOLVER_REQUEST")

    verified = q11_read_and_verify_export(export_directory)
    maximum_reference_window = maximum(length(states) for states in values(verified.by_sector))
    config.maxstates >= maximum_reference_window + N8_Q11_MINIMUM_GUARDS ||
        error("N8_MAX_STATES must be at least $(maximum_reference_window + N8_Q11_MINIMUM_GUARDS) " *
              "to solve every published reference window with two guards")
    run_id = "clusterseu_$(job.job_id)_r$(get(ENV, "SLURM_RESTART_COUNT", "0"))_" *
        Dates.format(now(), dateformat"yyyymmdd_HHMMSS")
    mkpath(output_root)
    run_directory = joinpath(output_root, run_id)
    mkdir(run_directory)
    branch_directory = joinpath(run_directory, "exact_L_branches")
    mkpath(branch_directory)
    BLAS.set_num_threads(1)
    BLAS.get_num_threads() == 1 || error("failed to set BLAS thread count to one")

    expected_by_ell = Dict(ell => filter(spec -> (-1)^ell == spec.Ry, N8_Q11_SECTORS)
        for ell in 0:N8_LEGACY_LMAX)
    length(N8_Q11_SECTORS) == 8 || error("internal q11 sector contract must contain all eight characters")
    expected_branch_count = sum(length, values(expected_by_ell))
    expected_branch_count == N8_Q11_REQUIRED_BRANCHES ||
        error("internal q11 branch inventory is $expected_branch_count; expected $N8_Q11_REQUIRED_BRANCHES")

    metadata = Dict{String,Any}(
        "schema_version" => N8_Q11_SCHEMA_VERSION,
        "record_type" => "n8-q11-global-regression-run",
        "run_id" => run_id, "run_status" => "running", "execution_status" => "running",
        "cluster" => job.cluster,
        "slurm_cluster_name" => job.slurm_cluster_name,
        "slurm_config_cluster_name" => job.slurm_config_cluster_name,
        "slurm_job_id" => job.job_id,
        "deployment_id" => job.deployment_id,
        "source_manifest_sha256" => job.source_manifest_sha256,
        "base_commit" => job.base_commit,
        "q11_calculation_status" => "running",
        "q11_window_residual_validation_status" => "not_passed",
        "q11_energy_label_cluster_multiplicity_status" => "not_run",
        "model" => "dqcp", "N" => 8, "u" => N8_LEGACY_U,
        "theta" => N8_LEGACY_THETA, "q" => [1, 1],
        "legacy_export_directory" => abspath(export_directory),
        "legacy_source_commit" => verified.manifest["source_commit"],
        "legacy_source_sha256" => verified.manifest["source_sha256"],
        "legacy_sector_contract_sha256" => verified.manifest["sector_contract_sha256"],
        "legacy_sector_helper_relative_path" => verified.manifest["sector_helper_relative_path"],
        "legacy_sector_helper_sha256" => verified.manifest["sector_helper_sha256"],
        "legacy_reference_spectrum_origin" => verified.manifest["reference_spectrum_origin"],
        "legacy_sector_builder_method" => verified.manifest["sector_builder_method"],
        "legacy_cache_policy" => verified.manifest["legacy_cache_policy"],
        "legacy_reference_spectrum_recomputed" => true,
        "legacy_slurm_cluster_name" => verified.legacy_slurm_cluster_name,
        "legacy_slurm_config_cluster_name" => verified.legacy_slurm_config_cluster_name,
        "legacy_project_sha256" => verified.manifest["project_sha256"],
        "legacy_manifest_sha256" => verified.manifest["manifest_sha256"],
        "legacy_csv_sha256" => verified.csv_sha256,
        "legacy_vector_payload_sha256" => verified.vector_payload_sha256,
        "legacy_export_inventory" => verified.payload_audit,
        "cluster" => job.cluster, "slurm_job_id" => job.job_id,
        "host" => job.host, "julia_version" => string(VERSION),
        "julia_threads" => Threads.nthreads(), "cpus_per_task" => cpus_per_task,
        "slurm_partition" => job.slurm_partition,
        "slurm_memory_per_node" => job.slurm_memory_per_node,
        "blas_threads" => BLAS.get_num_threads(),
        "q11_global_sector_count_required" => 8,
        "q11_global_exact_L_branch_count_required" => expected_branch_count,
        "q11_global_reference_state_count_minimum" => N8_Q11_MINIMUM_REFERENCE_ROWS,
        "q11_global_reference_state_count_actual" => verified.payload_audit.vector_count,
        "q11_sector_contract" => [Dict("sector" => spec.request,
            "legacy_export_sector" => spec.name, "sector_tag" => spec.tag,
            "sector_index" => spec.index, "P" => spec.P, "X" => spec.X, "Ry" => spec.Ry,
            "basis_dimension" => spec.basis_dimension,
            "allowed_ell" => [ell for ell in 0:N8_LEGACY_LMAX if (-1)^ell == spec.Ry],
            "branch_count" => spec.Ry == 1 ? 17 : 16,
            "minimum_states_per_sector" => spec.target) for spec in N8_Q11_SECTORS],
        "q11_exact_L_k_ope_requests_status" => "not_run_separate_gate",
        "q11_legacy_diagnostic_comparison_status" => "not_run_separate_gate",
        "q11_k2_ope_derived_comparison_status" => "not_run_separate_gate",
        "atlas_comparison_status" => "not_run_separate_gate",
        "current_residual_validation_scope" => "full-H and full-C2 action residuals, norm, and orthogonality are checked for every solved exact-L state; L2 is compared using the exact-L label ell*(ell+1)",
        "vector_subspace_comparison_status" => "not_comparable_missing_cross_basis_isometry",
        "vector_subspace_limitation" => "Legacy payload vectors use the old global M=0 FuzzifiED basis; new vectors use per-ell native coupled multiplicity coordinates. The frozen exporter records no verified isometry between these bases.",
        "cli_exit_semantics" => "zero means all 132 exact-L windows/full-action checks and q11 energy-label-cluster-multiplicity matches passed; it does not mean vector projector overlap, q11 derived gates, or overall N8 physical acceptance passed.",
        "solver_configuration" => Dict("api" => "FuzzySphereCore.cached_lowest! via solve_legacy_branch",
            "method_requested" => "auto",
            "initial_nev_per_exact_L" => max(14, config.initial_nev),
            "maxstates_per_exact_L" => config.maxstates,
            "tol" => config.tol, "atol" => config.atol, "maxiter" => config.maxiter,
            "local_target" => "at least the published reference count for each of the eight PH/X/Ry global sectors, plus complete boundary clusters and at least two guards"),
        "resource_policy" => "cluster-example Slurm only; one task; process the four q11 character branches at each ell serially; Julia threads equal allocated CPUs; BLAS one thread.")
    merge!(metadata, q11_external_gate_contract(), n8_acceptance_record())
    write_toml_atomic(joinpath(run_directory, "run_manifest.toml"), metadata)

    branch_summaries = Dict{String,Any}[]
    states_by_sector = Dict(spec.name => NamedTuple[] for spec in N8_Q11_SECTORS)
    branch_ready_by_sector = Dict(spec.name => true for spec in N8_Q11_SECTORS)
    completed_branch_count = 0
    references = verified.by_sector
    representation_aliases = Dict{Int,String}()
    for states in values(references), state in states
        representation_aliases[state.c2_label] = "C2_$(state.c2_label)"
    end
    parallel = Threads.nthreads() > 1

    q11_write_summary(joinpath(run_directory, "summary.toml"), Dict{String,Any}(
        "schema_version" => N8_Q11_SCHEMA_VERSION,
        "record_type" => "n8-q11-global-regression-summary",
        "run_id" => run_id, "run_status" => "running", "execution_status" => "running",
        "cluster" => job.cluster,
        "slurm_cluster_name" => job.slurm_cluster_name,
        "slurm_config_cluster_name" => job.slurm_config_cluster_name,
        "slurm_job_id" => job.job_id,
        "q11_calculation_status" => "running",
        "q11_window_residual_validation_status" => "not_passed",
        "q11_energy_label_cluster_multiplicity_status" => "not_run",
        "q11_global_spectrum_status" => "not_passed",
        "q11_energy_label_gate_status" => "not_passed",
        "q11_vector_subspace_status" => "not_comparable_missing_cross_basis_isometry",
        "q11_global_sectors_required" => 8, "q11_global_sectors_computed" => 0,
        "l2_action_witness_status" => "not_measured",
        "full_physical_acceptance_status" => "blocked_missing_independent_L2_action_witness",
        "q11_global_exact_L_branch_count_required" => expected_branch_count,
        "q11_global_exact_L_branch_count_computed" => 0,
        "q11_global_reference_state_count_minimum" => N8_Q11_MINIMUM_REFERENCE_ROWS,
        "q11_global_reference_state_count_actual" => verified.payload_audit.vector_count,
        "q11_global_reference_state_count_matched" => 0,
        "q11_additional_gate_status" => "supplemental_incomplete",
        "q11_exact_L_k_ope_requests_status" => "not_run_separate_gate",
        "q11_k2_ope_derived_comparison_status" => "not_run_separate_gate",
        "overall_n8_physical_comparison_status" => "not_passed",
        "physical_comparison_blockers" => [
            "This runner covers the eight q11 global all-ell spectra, energy labels, and cluster multiplicities only.",
            "The independent raw-basis L2 action witness is not measured; complete N8 physical acceptance and N10 readiness remain blocked.",
            "Legacy and current degenerate-state vectors lack a shared-basis isometry for cross-source projector comparison.",
            "The four L=0/1 q11 K/OPE requests and archived K2/OPE derived observables are separate gates not executed here."] ))

    for ell in 0:N8_LEGACY_LMAX
        eligible_specs = expected_by_ell[ell]
        context_result = try
            (; context=prepare_exact_l_context(ell; parallel, q1=1, q2=1), failure=nothing)
        catch err
            (; context=nothing, failure=sprint(showerror, err, catch_backtrace()))
        end
        for spec in eligible_specs
            synthetic_tuple = (spec.P, 1, 1, spec.X, spec.Ry)
            physical_record = q11_physical_record(spec)
            branch_id = "$(spec.request)_L$(lpad(string(ell), 2, '0'))"
            sector_id = "dqcp_N8_2L$(2ell)_q1_1_$(spec.tag)"
            characters = (; C=spec.P * (-1)^ell, X1=nothing, X2=nothing, X=spec.X)
            branch = if !isnothing(context_result.failure)
                q11_failure_branch(spec, ell, context_result.failure)
            elseif isnothing(context_result.context)
                empty_branch_result(synthetic_tuple, ell, "empty_exact_L_sector";
                    q=(1, 1), physical_record, sector_id, characters)
            else
                try
                    solve_legacy_branch(synthetic_tuple, ell, representation_aliases,
                        config; context=context_result.context, parallel,
                        q=(1, 1), characters,
                        target_states=length(references[spec.name]), physical_record, sector_id)
                catch err
                    q11_failure_branch(spec, ell, sprint(showerror, err, catch_backtrace());
                        full_dimension=length(context_result.context.sector))
                end
            end
            branch.record["schema_version"] = N8_Q11_SCHEMA_VERSION
            branch.record["record_type"] = "n8-q11-global-exact-L-branch"
            branch.record["physical_sector"] = spec.request
            branch.record["legacy_export_sector"] = spec.name
            branch.record["branch_id"] = branch_id
            branch.record["sector_id"] = sector_id
            branch.record["window_action_gate_status"] = branch.pass ? "passed" : "not_passed"
            filename = "branch_$(spec.name)_L$(lpad(string(ell), 2, '0')).toml"
            write_toml_atomic(joinpath(branch_directory, filename), branch.record)
            push!(branch_summaries, Dict{String,Any}(
                "branch_id" => branch_id, "physical_sector" => spec.request,
                "legacy_export_sector" => spec.name, "sector_tag" => spec.tag,
                "P" => spec.P, "X" => spec.X, "Ry" => spec.Ry,
                "L" => ell, "two_L" => 2ell,
                "branch_status" => get(branch.record, "branch_status", "unknown"),
                "window_action_gate_status" => branch.pass ? "passed" : "not_passed",
                "full_dimension" => get(branch.record, "full_dimension", 0),
                "basis_dimension" => get(branch.record, "basis_dimension", 0),
                "window_status" => get(branch.record, "window_status", "unknown"),
                "window_evidence_grade" => get(branch.record, "window_evidence_grade", "unknown"),
                "published_state_count" => get(branch.record, "published_state_count", 0),
                "solved_state_count" => get(branch.record, "solved_state_count", 0),
                "guard_state_count" => get(branch.record, "guard_state_count", 0),
                "boundary_gap" => get(branch.record, "boundary_gap", "not_available"),
                "solver_actual_method" => get(branch.record, "solver_actual_method", "unknown")))
            branch_ready_by_sector[spec.name] &= branch.pass
            for state in get(branch.record, "states", Any[])
                push!(states_by_sector[spec.name], (
                    energy=Float64(state["energy"]), ell=Int(state["ell"]),
                    c2_label=Int(state["c2"]), l2=Float64(state["l2"]),
                    h_residual=Float64(state["H_absolute_residual"]),
                    c2_residual=Float64(state["C2_full_action_residual"]),
                    branch_id=branch_id, local_index=Int(state["index"]),
                    published=Bool(get(state, "published_for_global_target", false))))
            end
            completed_branch_count += 1
        end
        println((stage="q11_exact_L_batch_complete", ell,
            completed_branch_count, expected_branch_count=N8_Q11_REQUIRED_BRANCHES,
            branches_in_L=length(eligible_specs)))
        flush(stdout)
        q11_write_summary(joinpath(run_directory, "summary.toml"), Dict{String,Any}(
            "schema_version" => N8_Q11_SCHEMA_VERSION,
            "record_type" => "n8-q11-global-regression-summary",
            "run_id" => run_id, "run_status" => "running", "execution_status" => "running",
            "cluster" => job.cluster,
            "slurm_cluster_name" => job.slurm_cluster_name,
            "slurm_config_cluster_name" => job.slurm_config_cluster_name,
            "slurm_job_id" => job.job_id,
            "q11_calculation_status" => "running",
            "q11_window_residual_validation_status" => "not_passed",
            "q11_energy_label_cluster_multiplicity_status" => "not_run",
            "q11_global_spectrum_status" => "not_passed",
            "q11_energy_label_gate_status" => "not_passed",
            "q11_vector_subspace_status" => "not_comparable_missing_cross_basis_isometry",
            "q11_global_sectors_required" => 8, "q11_global_sectors_computed" => 0,
            "q11_global_exact_L_branch_count_required" => expected_branch_count,
            "q11_global_exact_L_branch_count_computed" => completed_branch_count,
            "q11_global_reference_state_count_minimum" => N8_Q11_MINIMUM_REFERENCE_ROWS,
            "q11_global_reference_state_count_actual" => verified.payload_audit.vector_count,
            "q11_global_reference_state_count_matched" => 0,
            "exact_L_batches_completed" => ell + 1,
            "branch_count_passed" => count(branch -> get(branch, "window_action_gate_status", "") == "passed", branch_summaries),
            "q11_additional_gate_status" => "supplemental_incomplete",
            "q11_exact_L_k_ope_requests_status" => "not_run_separate_gate",
            "q11_k2_ope_derived_comparison_status" => "not_run_separate_gate",
            "overall_n8_physical_comparison_status" => "not_passed",
            "branch_summaries" => branch_summaries))
        context_result = nothing
        FuzzySphereCore.MemoryGovernance.clear_workspace_caches!()
        SO5DQCP.clear_atomic_caches!()
        GC.gc()
    end

    sector_comparisons = Dict{String,Any}[]
    all_sector_spectral_labels_pass = completed_branch_count == expected_branch_count &&
        length(branch_summaries) == expected_branch_count
    total_reference_rows_matched = 0
    row_match_records = Dict{String,Any}[]
    cluster_records = Dict{String,Any}[]
    match_candidate_records = Dict{String,Any}[]
    match_failure_records = Dict{String,Any}[]
    for spec in N8_Q11_SECTORS
        all_states = sort(states_by_sector[spec.name]; by=state -> (state.energy, state.ell, state.c2_label))
        available = length(all_states)
        energies = getfield.(all_states, :energy)
        reference_count = length(references[spec.name])
        cutoff = available >= reference_count ?
            cluster_stop(energies, reference_count, N8_PHYSICS_ACCEPTANCE.energy_cluster_tol) : available
        selected = all_states[1:cutoff]
        boundary_start = available >= reference_count ?
            cluster_start(energies, reference_count, N8_PHYSICS_ACCEPTANCE.energy_cluster_tol) : 0
        boundary_cluster_size = available >= reference_count ? cutoff - boundary_start + 1 : 0
        # The global computed window extends through the complete cluster containing
        # the actual published reference count, which may exceed the minimum 40.
        global_guard_count = max(0, available - cutoff)
        spec_branches = filter(branch -> branch["legacy_export_sector"] == spec.name, branch_summaries)
        # The no-global-guard exception is valid only if every required ell
        # basis for this physical P/X/Ry sector was solved to completeness.
        all_exact_l_bases_complete = !isempty(spec_branches) && all(branch ->
            branch["window_status"] == "sector_basis_complete" ||
            branch["window_status"] in ("empty_exact_L_sector", "no_states_in_compact_character"),
            spec_branches)
        comparison_spec = merge(spec, (target=reference_count,))
        comparison = q11_compare_global_sector(comparison_spec, references[spec.name], selected,
            branch_ready_by_sector[spec.name], global_guard_count,
            boundary_cluster_size, all_exact_l_bases_complete;
            reference_window_verified=verified.payload_audit.reference_windows_verified[spec.name])
        comparison_record = Dict{String,Any}(
            "physical_sector" => spec.request, "legacy_export_sector" => spec.name,
            "legacy_sector_tag" => spec.tag, "P" => spec.P, "X" => spec.X,
            "Ry" => spec.Ry, "allowed_ell" => [ell for ell in 0:N8_LEGACY_LMAX if (-1)^ell == spec.Ry],
            "exact_L_branch_count_required" => spec.Ry == 1 ? 17 : 16,
            "exact_L_branch_count_completed" => count(branch -> branch["legacy_export_sector"] == spec.name, branch_summaries),
            "all_exact_L_windows_and_actions_passed" => branch_ready_by_sector[spec.name],
            "legacy_reference_state_count" => comparison.legacy_row_count,
            "computed_global_state_count_at_cutoff" => comparison.computed_state_count,
            "global_guard_state_count" => global_guard_count,
            "global_guard_gate_status" => global_guard_count >= 2 ? "passed" :
                all_exact_l_bases_complete ? "passed_all_exact_L_bases_complete" : "not_passed",
            "all_exact_L_compact_bases_complete" => all_exact_l_bases_complete,
            "boundary_cluster_size" => boundary_cluster_size,
            "target_boundary_cluster_gate_status" =>
                comparison.reference_window_verified && cutoff == reference_count && boundary_cluster_size >= 1 ?
                "passed_with_reference_guards" : "not_passed_fail_closed",
            "energy_label_multiplicity_comparison_status" => comparison.pass ? "passed" : "not_passed",
            "max_cluster_mean_energy_difference" => comparison.max_cluster_energy_difference,
            "max_matched_row_energy_difference" => comparison.max_row_energy_difference,
            "max_matched_row_L2_difference" => comparison.max_row_l2_difference,
            "max_matched_row_C2_difference" => comparison.max_row_c2_difference,
            "candidate_edge_count" => comparison.candidate_edge_count,
            "eligible_edge_count" => comparison.eligible_edge_count,
            "unmatched_legacy_count" => length(comparison.unmatched_legacy_indices),
            "unmatched_computed_count" => length(comparison.unmatched_computed_indices),
            "match_failure_count" => length(comparison.failures),
            "energy_clusters" => comparison.cluster_records)
        push!(sector_comparisons, comparison_record)
        append!(row_match_records, comparison.row_records)
        append!(match_candidate_records, [merge(Dict{String,Any}(
            "physical_sector" => spec.request, "legacy_sector" => spec.name), row)
            for row in comparison.candidate_edges])
        append!(match_failure_records, [merge(Dict{String,Any}(
            "physical_sector" => spec.request, "legacy_sector" => spec.name), row)
            for row in comparison.failures])
        append!(cluster_records, [merge(Dict{String,Any}(
            "physical_sector" => spec.request, "legacy_export_sector" => spec.name), record)
            for record in comparison.cluster_records])
        total_reference_rows_matched += comparison.matched_count
        all_sector_spectral_labels_pass &= comparison.pass
    end

    energy_label_status = all_sector_spectral_labels_pass ? "passed" : "not_passed"
    window_residual_status = completed_branch_count == expected_branch_count &&
        all(branch -> get(branch, "window_action_gate_status", "") == "passed", branch_summaries) ?
        "passed" : "not_passed"
    vector_subspace_status = "not_comparable_missing_cross_basis_isometry"
    q11_global_status = all_sector_spectral_labels_pass ?
        "energy_labels_multiplicity_passed_vector_subspace_unverified" : "not_passed"
    write_csv_atomic(joinpath(run_directory, "q11_global_state_match.csv"),
        ["physical_sector", "legacy_sector", "legacy_index", "computed_branch_id",
         "computed_local_index", "P", "X", "Ry", "ell", "legacy_C2",
         "legacy_H_residual", "legacy_L2_residual", "legacy_C2_residual", "legacy_vector_norm",
         "computed_C2", "legacy_energy", "computed_energy", "energy_difference",
         "legacy_L2", "computed_L2", "L2_difference",
         "computed_H_full_action_residual", "computed_C2_full_action_residual", "status"],
        row_match_records)
    write_csv_atomic(joinpath(run_directory, "q11_global_match_candidates.csv"),
        ["physical_sector", "legacy_sector", "legacy_position", "legacy_state_id",
         "computed_position", "computed_state_id", "legacy_cluster_index",
         "computed_cluster_index", "legacy_energy", "computed_energy", "energy_difference",
         "legacy_L2", "computed_L2", "L2_difference", "legacy_C2", "computed_C2",
         "C2_difference", "candidate_status", "failure_reason"], match_candidate_records)
    write_csv_atomic(joinpath(run_directory, "q11_global_match_failures.csv"),
        ["physical_sector", "legacy_sector", "failure_side", "state_position", "state_id",
         "strict_signature_candidate_count", "eligible_edge_count", "failure_reason"],
        match_failure_records)
    write_csv_atomic(joinpath(run_directory, "q11_global_energy_clusters.csv"),
        ["physical_sector", "legacy_export_sector", "cluster_index", "legacy_count",
         "computed_count", "legacy_mean_energy", "computed_mean_energy",
         "mean_energy_difference", "ell_c2_labels_match", "multiplicity_match", "cluster_match"],
        cluster_records)
    write_csv_atomic(joinpath(run_directory, "exact_L_branch_manifest.csv"),
        ["branch_id", "physical_sector", "legacy_export_sector", "sector_tag", "P", "X", "Ry",
         "L", "two_L", "branch_status", "full_dimension", "basis_dimension",
         "window_status", "window_evidence_grade", "published_state_count",
         "solved_state_count", "guard_state_count", "boundary_gap", "solver_actual_method"],
        branch_summaries)

    final_summary = Dict{String,Any}(
        "schema_version" => N8_Q11_SCHEMA_VERSION,
        "record_type" => "n8-q11-global-regression-summary",
        "run_id" => run_id, "run_status" => "completed", "execution_status" => "completed",
        "cluster" => job.cluster,
        "slurm_cluster_name" => job.slurm_cluster_name,
        "slurm_config_cluster_name" => job.slurm_config_cluster_name,
        "slurm_job_id" => job.job_id,
        "q11_calculation_status" => completed_branch_count == expected_branch_count ? "completed" : "incomplete",
        "q11_window_residual_validation_status" => window_residual_status,
        "q11_energy_label_cluster_multiplicity_status" => energy_label_status,
        "run_status_semantics" => "execution completion; q11_energy_label_gate_status records the spectral comparison result",
        "model" => "dqcp", "N" => 8, "u" => N8_LEGACY_U,
        "theta" => N8_LEGACY_THETA, "q" => [1, 1],
        "legacy_source_directory" => abspath(export_directory),
        "legacy_source_commit" => verified.manifest["source_commit"],
        "legacy_source_sha256" => verified.manifest["source_sha256"],
        "legacy_sector_contract_sha256" => verified.manifest["sector_contract_sha256"],
        "legacy_sector_helper_relative_path" => verified.manifest["sector_helper_relative_path"],
        "legacy_sector_helper_sha256" => verified.manifest["sector_helper_sha256"],
        "legacy_reference_spectrum_origin" => verified.manifest["reference_spectrum_origin"],
        "legacy_sector_builder_method" => verified.manifest["sector_builder_method"],
        "legacy_cache_policy" => verified.manifest["legacy_cache_policy"],
        "legacy_reference_spectrum_recomputed" => true,
        "legacy_project_sha256" => verified.manifest["project_sha256"],
        "legacy_manifest_sha256" => verified.manifest["manifest_sha256"],
        "legacy_csv_sha256" => verified.csv_sha256,
        "legacy_vector_payload_sha256" => verified.vector_payload_sha256,
        "legacy_vector_payload_audit" => verified.payload_audit,
        "legacy_physical_sector_mapping" => [Dict("legacy_export_sector" => spec.name,
            "sector_tag" => spec.tag, "physical_sector" => spec.request,
            "P" => spec.P, "X" => spec.X, "Ry" => spec.Ry) for spec in N8_Q11_SECTORS],
        "q11_global_sectors_required" => 8,
        "q11_global_sectors_computed" => length(sector_comparisons),
        "q11_global_exact_L_branch_count_required" => expected_branch_count,
        "q11_global_exact_L_branch_count_computed" => completed_branch_count,
        "q11_global_exact_L_branch_count_passed" => count(branch -> get(branch, "window_action_gate_status", "") == "passed", branch_summaries),
        "q11_global_reference_state_count_minimum" => N8_Q11_MINIMUM_REFERENCE_ROWS,
        "q11_global_reference_state_count_actual" => verified.payload_audit.vector_count,
        "q11_global_reference_state_count_matched" => total_reference_rows_matched,
        "match_candidate_edge_count" => length(match_candidate_records),
        "match_eligible_edge_count" => count(row -> row["candidate_status"] == "eligible", match_candidate_records),
        "match_failure_count" => length(match_failure_records),
        "match_candidates_path" => "q11_global_match_candidates.csv",
        "match_failures_path" => "q11_global_match_failures.csv",
        "q11_global_spectrum_status" => q11_global_status,
        "q11_energy_label_gate_status" => energy_label_status,
        "q11_vector_subspace_status" => vector_subspace_status,
        "q11_vector_subspace_passed" => false,
        "q11_named_SO5_representation_comparison_status" => "not_available_in_legacy_q11_export_C2_only",
        "q11_vector_subspace_limitation" => "Legacy q11 vectors are in the frozen FuzzifiED global M=0 sector bases (dimensions 258638 or 261498), while current exact-L states are in native coupled multiplicity bases. No checked cross-basis isometry is present in the legacy exporter contract, so comparing raw vector entries/projectors would be invalid.",
        "q11_spectral_cluster_policy" => "Match by energy clusters and multiset (ell,C2) labels per validated physical P/X/Ry sector; compare row energies within clusters; legacy index is retained only for provenance and never used as the physical matching key.",
        "q11_sector_comparisons" => sector_comparisons,
        "q11_additional_gate_status" => "supplemental_incomplete",
        "q11_exact_L_k_ope_requests_required" => 4,
        "q11_exact_L_k_ope_requests_computed" => 0,
        "q11_exact_L_k_ope_requests_status" => "not_run_separate_gate",
        "q11_legacy_diagnostic_comparison_status" => "not_run_separate_gate",
        "q11_k2_ope_derived_comparison_status" => "not_run_separate_gate",
        "atlas_comparison_status" => "not_run_separate_gate",
        "current_residual_validation_scope" => "full-H and full-C2 action residuals, norm, and orthogonality are checked for every solved exact-L state; L2 raw-basis action is not measured, and only the exact-L label ell*(ell+1) is compared",
        "independent_J_and_stress_comparison_status" => "not_run_separate_gate",
        "overall_n8_physical_comparison_status" => "not_passed",
        "physical_comparison_blockers" => [
            "This runner does not calculate the four separate q11 L=0/1 K/OPE channel targets.",
            "Archived sector diagnostics, K2/OPE derived values, Atlas, independent J, and stress holdout are separate gates not evaluated here.",
            "The independent raw-basis L2 action witness is not measured; complete N8 physical acceptance and N10 readiness remain blocked.",
            "Cross-source degenerate eigenvector projector comparison is not available without an audited legacy-to-native basis isometry."],
        "exact_L_upper_bound" => N8_LEGACY_LMAX,
        "exact_L_upper_bound_derivation" => "N=8; allowed q11 branches follow the contract ell=0:32 with (-1)^ell=Ry.",
        "window_evidence_policy" => "For each exact-L branch compute at least the global sector target states, extend any boundary energy cluster, and retain at least two guards unless the compact basis is complete. Every returned vector is checked against full H and C2 actions.",
        "full_Hilbert_spectrum_certified" => false,
        "solver_configuration" => Dict("method_requested" => "auto",
            "initial_nev_per_exact_L" => max(14, config.initial_nev),
            "maxstates_per_exact_L" => config.maxstates,
            "tol" => config.tol, "atol" => config.atol, "maxiter" => config.maxiter),
        "solver_tolerances" => Dict("tol" => config.tol, "atol" => config.atol,
            "H_full_action" => N8_PHYSICS_ACCEPTANCE.h_residual_tol,
            "L2_full_action" => "not_measured_independent_raw_basis_action_witness_absent",
            "C2_full_action" => N8_PHYSICS_ACCEPTANCE.c2_residual_tol,
            "Gram_defect" => N8_PHYSICS_ACCEPTANCE.gram_tol,
            "legacy_q11_H_residual" => N8_PHYSICS_ACCEPTANCE.source_q11_h_residual_tol,
            "legacy_L2_residual" => N8_PHYSICS_ACCEPTANCE.source_l2_residual_tol,
            "legacy_C2_residual" => N8_PHYSICS_ACCEPTANCE.source_c2_residual_tol,
            "energy_match" => N8_PHYSICS_ACCEPTANCE.energy_match_tol,
            "L2_match" => N8_PHYSICS_ACCEPTANCE.l2_match_tol,
            "C2_match" => N8_PHYSICS_ACCEPTANCE.c2_match_tol,
            "Casimir_label" => N8_PHYSICS_ACCEPTANCE.casimir_label_tol,
            "energy_cluster" => N8_PHYSICS_ACCEPTANCE.energy_cluster_tol),
        "job" => Dict("cluster" => job.cluster,
            "slurm_cluster_name" => job.slurm_cluster_name,
            "slurm_config_cluster_name" => job.slurm_config_cluster_name,
            "slurm_job_id" => job.job_id,
            "host" => job.host, "julia_threads" => job.julia_threads,
            "cpus_per_task" => job.cpus_per_task,
            "slurm_partition" => job.slurm_partition,
            "slurm_memory_per_node" => job.slurm_memory_per_node),
        "output_directory" => abspath(run_directory))
    merge!(final_summary, n8_acceptance_record())
    q11_write_summary(joinpath(run_directory, "summary.toml"), final_summary)
    write_toml_atomic(joinpath(run_directory, "run_manifest.toml"), merge(metadata,
        Dict("run_status" => "completed", "execution_status" => "completed",
             "q11_global_spectrum_status" => q11_global_status,
             "q11_calculation_status" => completed_branch_count == expected_branch_count ? "completed" : "incomplete",
             "q11_window_residual_validation_status" => window_residual_status,
             "q11_energy_label_cluster_multiplicity_status" => energy_label_status,
             "q11_energy_label_gate_status" => energy_label_status,
             "q11_vector_subspace_status" => vector_subspace_status,
             "q11_global_sectors_computed" => length(sector_comparisons),
             "q11_global_exact_L_branch_count_computed" => completed_branch_count,
             "q11_global_reference_state_count_matched" => total_reference_rows_matched,
             "summary_path" => joinpath(run_directory, "summary.toml"))))
    println((stage="n8_q11_global_regression_completed", run_id,
        energy_label_gate_status=energy_label_status,
        global_sectors=length(sector_comparisons),
        exact_L_branches=completed_branch_count,
        legacy_rows_matched=total_reference_rows_matched,
        vector_subspace_status,
        output=abspath(run_directory)))
    final_summary
end

function q11_main(args=ARGS)
    if length(args) == 1 && args[1] in ("-h", "--help")
        println("Usage: julia --project=. --threads=\$SLURM_CPUS_PER_TASK experiments/n8_q11_global_regression.jl LEGACY_Q11_EXPORT_DIR OUTPUT_ROOT")
        println("Requires SLURM_JOB_ID, N8_CLUSTER_NAME=cluster-example, and matching SLURM_CLUSTER_NAME/N8_SLURM_CONFIG_CLUSTER=bootstrapcluster.")
        println("Exit 0 certifies only q11 exact-L windows/full actions and energy-label-cluster-multiplicity comparison; it does not certify vector subspaces or overall N=8 physics.")
        println("The q00 raw240 20x12 gate is separate from Atlas 20x72=1440; this runner compares neither q00 gate. q11 K/OPE requests are also separate.")
        println("Optional environment: N8_INITIAL_NEV, N8_MAX_STATES (minimum 42), N8_SOLVER_TOL, N8_SOLVER_ATOL, N8_SOLVER_MAXITER.")
        return nothing
    end
    length(args) == 2 || error("expected LEGACY_Q11_EXPORT_DIR and OUTPUT_ROOT; run with --help")
    summary = run_n8_q11_global_regression(args[1], args[2])
    summary["q11_energy_label_gate_status"] == "passed" ? 0 : 1
end

if abspath(PROGRAM_FILE) == @__FILE__
    exit_code = q11_main()
    isnothing(exit_code) || exit(exit_code)
end
