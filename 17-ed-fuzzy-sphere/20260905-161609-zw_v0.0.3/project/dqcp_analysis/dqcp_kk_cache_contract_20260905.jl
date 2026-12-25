#!/usr/bin/env julia

# Dependency-light contracts shared by the 2026-09-05 DQCP K-dagger-K batch.
# This file deliberately does not import FuzzifiED so its cache, algebra and
# publication invariants can be tested with tiny synthetic fixtures.

using LinearAlgebra
using SHA

const DQCP_KK_SCHEMA_VERSION_20260905 = 1
const DQCP_KK_MODEL_ID_20260905 = "so5_dqcp_sp4_half_filled"
const DQCP_KK_NF_20260905 = 4

const DQCP_ZERO_SECTORS_20260905 = let rows = NamedTuple[]
    discrete = (
        (cartan_x1=1, cartan_x2=1, exchange_x=1),
        (cartan_x1=1, cartan_x2=1, exchange_x=-1),
        (cartan_x1=1, cartan_x2=-1, exchange_x=0),
        (cartan_x1=-1, cartan_x2=-1, exchange_x=1),
        (cartan_x1=-1, cartan_x2=-1, exchange_x=-1),
    )
    for particle_hole in (1, -1), middle in discrete, rotation_y in (1, -1)
        push!(rows, merge((particle_hole=particle_hole,), middle, (rotation_y=rotation_y,)))
    end
    Tuple(rows)
end

const DQCP_WEIGHT11_SECTORS_20260905 = (
    (particle_hole=1, exchange_x=1, rotation_y=1),
    (particle_hole=1, exchange_x=1, rotation_y=-1),
    (particle_hole=1, exchange_x=-1, rotation_y=1),
    (particle_hole=1, exchange_x=-1, rotation_y=-1),
    (particle_hole=-1, exchange_x=1, rotation_y=1),
    (particle_hole=-1, exchange_x=1, rotation_y=-1),
    (particle_hole=-1, exchange_x=-1, rotation_y=1),
    (particle_hole=-1, exchange_x=-1, rotation_y=-1),
)

const DQCP_CACHE_INDEX_COLUMNS_20260905 = (
    "schema_version", "model_id", "nm", "cache_kind", "sector_index",
    "role", "root", "state_file", "state_sha256", "metadata_file",
    "metadata_sha256",
)

zero_sector_labels_20260905(index::Integer) = begin
    1 <= index <= length(DQCP_ZERO_SECTORS_20260905) ||
        error("zero-weight sector index must be in 1:20; got $index")
    DQCP_ZERO_SECTORS_20260905[index]
end

weight11_sector_labels_20260905(index::Integer) = begin
    1 <= index <= length(DQCP_WEIGHT11_SECTORS_20260905) ||
        error("weight-(1,1) sector index must be in 1:8; got $index")
    DQCP_WEIGHT11_SECTORS_20260905[index]
end

function zero_basis_labels_20260905(index::Integer)
    row = zero_sector_labels_20260905(index)
    return [
        row.particle_hole, row.cartan_x1, row.cartan_x2,
        row.exchange_x, row.rotation_y,
    ]
end

function weight11_basis_labels_20260905(index::Integer)
    row = weight11_sector_labels_20260905(index)
    return [row.particle_hole, row.exchange_x, row.rotation_y]
end

function sha256_file_20260905(path::AbstractString)
    isfile(path) || error("missing cache file: $path")
    islink(path) && error("cache file may not be a symlink: $path")
    return open(path, "r") do io
        bytes2hex(sha256(io))
    end
end

is_sha256_20260905(value::AbstractString) =
    occursin(r"^[0-9a-f]{64}$", value)

function split_tsv_line_20260905(line::AbstractString)
    fields = split(line, '\t'; keepempty=true)
    any(field -> occursin('\n', field) || occursin('\r', field), fields) &&
        error("embedded newline in cache index")
    return fields
end

function read_cache_index_20260905(path::AbstractString; verify_hashes=true)
    isfile(path) || error("missing cache index: $path")
    islink(path) && error("cache index may not be a symlink: $path")
    lines = readlines(path)
    length(lines) >= 2 || error("cache index is empty: $path")
    header = Tuple(split_tsv_line_20260905(lines[1]))
    header == DQCP_CACHE_INDEX_COLUMNS_20260905 || error(
        "cache index header mismatch: got $(join(header, ','))",
    )
    rows = NamedTuple[]
    seen = Set{Tuple{String, Int}}()
    for (offset, line) in enumerate(lines[2:end])
        line_number = offset + 1
        isempty(line) && error("blank cache index row at line $line_number")
        values = split_tsv_line_20260905(line)
        length(values) == length(header) || error(
            "cache index line $line_number has $(length(values)) fields",
        )
        dict = Dict(Symbol(name) => value for (name, value) in zip(header, values))
        schema_version = parse(Int, dict[:schema_version])
        schema_version == DQCP_KK_SCHEMA_VERSION_20260905 ||
            error("unsupported cache schema $schema_version")
        dict[:model_id] == DQCP_KK_MODEL_ID_20260905 ||
            error("wrong cache model_id at line $line_number")
        nm = parse(Int, dict[:nm])
        nm == 10 || error("production cache index must have nm=10")
        cache_kind = dict[:cache_kind]
        cache_kind in ("zero", "weight11") ||
            error("invalid cache_kind=$cache_kind")
        sector_index = parse(Int, dict[:sector_index])
        cache_kind == "zero" ? zero_sector_labels_20260905(sector_index) :
            weight11_sector_labels_20260905(sector_index)
        key = (cache_kind, sector_index)
        key in seen && error("duplicate cache record $key")
        push!(seen, key)
        root = normpath(dict[:root])
        isabspath(root) || error("cache root must be absolute: $root")
        isdir(root) || error("missing cache root: $root")
        islink(root) && error("cache root may not be a symlink: $root")
        state_path = normpath(joinpath(root, dict[:state_file]))
        metadata_path = normpath(joinpath(root, dict[:metadata_file]))
        dirname(state_path) == root || error("state file must be a direct child of cache root")
        dirname(metadata_path) == root || error("metadata file must be a direct child of cache root")
        is_sha256_20260905(dict[:state_sha256]) || error("invalid state SHA-256")
        is_sha256_20260905(dict[:metadata_sha256]) || error("invalid metadata SHA-256")
        if verify_hashes
            sha256_file_20260905(state_path) == dict[:state_sha256] ||
                error("state hash mismatch: $state_path")
            sha256_file_20260905(metadata_path) == dict[:metadata_sha256] ||
                error("metadata hash mismatch: $metadata_path")
        end
        push!(rows, (
            schema_version=schema_version,
            model_id=dict[:model_id],
            nm=nm,
            cache_kind=cache_kind,
            sector_index=sector_index,
            role=dict[:role],
            root=root,
            state_file=dict[:state_file],
            state_path=state_path,
            state_sha256=dict[:state_sha256],
            metadata_file=dict[:metadata_file],
            metadata_path=metadata_path,
            metadata_sha256=dict[:metadata_sha256],
        ))
    end
    required_zero = Set(("zero", index) for index in (1, 2, 13))
    required_weight11 = Set(("weight11", index) for index in 1:8)
    required_zero <= seen || error("cache index lacks zero sectors $(setdiff(required_zero, seen))")
    required_weight11 <= seen || error(
        "cache index lacks weight11 sectors $(setdiff(required_weight11, seen))",
    )
    length(rows) == 11 || error("cache index must contain exactly 11 rows")
    return rows
end

function cache_record_20260905(rows, kind::AbstractString, sector_index::Integer)
    found = filter(row -> row.cache_kind == kind && row.sector_index == sector_index, rows)
    length(found) == 1 || error("expected one $kind sector $sector_index cache record")
    return only(found)
end

# The scalar K^dagger K convention audited for this workstream is
# K^dagger K = 3 Lambda^dagger Lambda.  Non-scalar generalization requires
# separately audited Wigner--Eckart weights and is intentionally unavailable.
function scalar_kk_matrix_20260905(lambda::AbstractMatrix)
    raw = 3 .* (lambda' * lambda)
    scale = max(norm(raw), 1.0)
    hermiticity_error = norm(raw - raw') / scale
    hermiticity_error <= 1e-12 || error(
        "K-dagger-K Hermiticity failure: $hermiticity_error",
    )
    values = eigvals(Hermitian((raw + raw') / 2))
    minimum(real.(values); init=0.0) >= -1e-12 * scale || error(
        "K-dagger-K positivity failure: minimum eigenvalue=$(minimum(real.(values)))",
    )
    return (
        matrix=Matrix(Hermitian((raw + raw') / 2)),
        wigner_eckart_factor=3.0,
        hermiticity_error=hermiticity_error,
        minimum_eigenvalue=minimum(real.(values); init=0.0),
    )
end

function kk_wigner_eckart_factor_20260905(ell::Integer)
    ell == 0 || error(
        "Only scalar ell=0 has an audited K-dagger-K Wigner--Eckart factor",
    )
    return 3.0
end

function signed_linear_combination_20260905(states, coefficients)
    length(states) == length(coefficients) || error("state/coefficient length mismatch")
    isempty(states) && error("cannot combine an empty state list")
    output = zeros(promote_type(eltype(first(states)), eltype(coefficients)), length(first(states)))
    for (state, coefficient) in zip(states, coefficients)
        length(state) == length(output) || error("inconsistent state dimensions")
        output .+= coefficient .* state
    end
    return output
end

function transformed_bilinear_20260905(left_coefficients, raw_matrix, right_coefficients)
    size(raw_matrix) == (length(left_coefficients), length(right_coefficients)) ||
        error("bilinear transform dimension mismatch")
    return left_coefficients' * raw_matrix * right_coefficients
end

function direct_child_root_20260905(parent::AbstractString, root::AbstractString)
    parent_norm = normpath(abspath(parent))
    root_norm = normpath(abspath(root))
    dirname(root_norm) == parent_norm || error("run root is not a direct child of $parent_norm")
    basename(root_norm) == basename(root) || error("run root is not normalized")
    occursin(r"^clusterseu_prod_[A-Za-z0-9._-]+$", basename(root_norm)) ||
        error("untrusted run-root name: $(basename(root_norm))")
    ispath(root_norm) && error("run root already exists: $root_norm")
    return root_norm
end

function relative_agreement_20260905(a, b)
    return abs(a - b) / max(abs(a), abs(b), 1.0)
end
