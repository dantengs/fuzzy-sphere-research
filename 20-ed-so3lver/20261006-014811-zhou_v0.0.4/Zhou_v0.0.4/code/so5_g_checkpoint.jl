module SO5GCheckpoint

using SHA
using TOML
using FuzzifiED

export CheckpointStore, open_store, load_point, save_point!, write_toml_atomic,
       read_previous_output, point_path

const FORMAT_VERSION = 3
const PHYSICS_OPTIONS = ("N", "mode", "fit_targets", "nev", "max_nev",
    "eig_tol", "c2_tol", "residual_tol", "overlap_warn",
    "cluster_abs_tol", "cluster_rel_tol")
const PLAN_OPTIONS = ("g_values", "g_bracket", "max_evals", "g_tolerance")
const IMPLEMENTATION_OPTIONS = ("segment_cache_mib", "point_cache_root")

struct CheckpointStore
    output::String
    directory::String
    physics_fingerprint::String
    plan_fingerprint::String
    physical_sha256::String
    plan_sha256::String
    source_sha256::String
    input_config_sha256::String
    mode::String
end

function write_toml_atomic(path::AbstractString, value)
    mkpath(dirname(path))
    temporary = path * ".tmp.$(getpid()).$(time_ns())"
    try
        open(temporary, "w") do io
            TOML.print(io, value)
            flush(io)
        end
        mv(temporary, path; force=true)
    finally
        isfile(temporary) && rm(temporary)
    end
end

hash_lines(lines) = bytes2hex(sha256(collect(codeunits(join(lines, "\n")))))

function source_sha256()
    package_root = dirname(dirname(pathof(FuzzifiED)))
    package_src = joinpath(package_root, "src")
    isdir(package_src) || error("Cannot fingerprint FuzzifiED source tree")
    files = Pair{String,String}[
        "scan/so5_g_scan.jl" => joinpath(@__DIR__, "so5_g_scan.jl"),
        "scan/so5_g_checkpoint.jl" => @__FILE__,
        "scan/so5_c2_density_phase.jl" => joinpath(@__DIR__, "so5_c2_density_phase.jl"),
        "scan/segment_operator_row_cache.jl" => joinpath(@__DIR__, "segment_operator_row_cache.jl"),
    ]
    project = joinpath(package_root, "Project.toml")
    isfile(project) && push!(files, "fuzzified/Project.toml" => project)
    manifest = joinpath(package_root, "Manifest.toml")
    isfile(manifest) && push!(files, "fuzzified/Manifest.toml" => manifest)
    for (directory, _, names) in walkdir(package_src)
        for name in names
            endswith(name, ".jl") || continue
            path = joinpath(directory, name)
            label = "fuzzified/" * replace(relpath(path, package_root), '\\' => '/')
            push!(files, label => path)
        end
    end
    sort!(files; by=first)
    io = IOBuffer()
    write(io, "julia-version", '\0', string(VERSION), '\0')
    for (label, path) in files
        write(io, label, '\0')
        write(io, read(path))
        write(io, '\0')
    end
    return bytes2hex(sha256(take!(io)))
end

function normalized_physics_lines(cfg::AbstractDict)
    mode = String(get(cfg, "mode", "paper_stress"))
    mode in ("paper_stress", "weighted_spectrum") || error("Unknown scan mode $mode")
    lines = String["SO5-fixed-physics-v3", "N=$(Int(cfg["N"]))", "mode=$mode",
        "ground=(0,0,0,0,1)", "current=(1,0,1,3,1)"]
    if mode == "paper_stress"
        push!(lines, "stress=(2,0,0,0,1,3)")
        haskey(cfg, "fit_targets") && error("fit_targets are not used in paper_stress mode")
    else
        targets = get(cfg, "fit_targets", Any[])
        isempty(targets) && error("weighted_spectrum requires fit_targets")
        normalized = String[]
        for d in targets
            allowed_target_keys = Set(("name", "l", "sa", "sb", "c2",
                                       "rank", "delta", "weight"))
            unknown_target_keys = setdiff(Set(keys(d)), allowed_target_keys)
            isempty(unknown_target_keys) ||
                error("Unknown fit target options: $(collect(unknown_target_keys))")
            fields = (String(d["name"]), Int(d["l"]), Int(d["sa"]),
                Int(d["sb"]), repr(Float64(d["c2"])),
                Int(get(d, "rank", 1)), repr(Float64(d["delta"])),
                repr(Float64(get(d, "weight", 1.0))))
            push!(normalized, join(string.(fields), "|"))
        end
        append!(lines, "fit_target=" .* sort(normalized))
    end
    for (name, default) in (("nev", 10), ("max_nev", 64),
        ("eig_tol", 1e-9), ("c2_tol", 1e-5), ("residual_tol", 1e-5),
        ("overlap_warn", 0.7), ("cluster_abs_tol", 1e-7),
        ("cluster_rel_tol", 1e-8))
        value = default isa Integer ? Int(get(cfg, name, default)) :
                Float64(get(cfg, name, default))
        push!(lines, "$name=$(repr(value))")
    end
    return lines
end

function normalized_plan_lines(cfg::AbstractDict)
    has_values = haskey(cfg, "g_values")
    has_bracket = haskey(cfg, "g_bracket")
    has_values != has_bracket || error("Specify exactly one of g_values or g_bracket")
    if has_values
        values = Float64.(cfg["g_values"])
        isempty(values) && error("g_values must not be empty")
        all(isfinite, values) || error("All g_values must be finite")
        return ["SO5-scan-plan-v3", "kind=grid",
                "g_bits=" * join(bitstring.(values), ",")]
    end
    bracket = Float64.(cfg["g_bracket"])
    length(bracket) == 2 || error("g_bracket needs two endpoints")
    all(isfinite, bracket) && bracket[1] < bracket[2] ||
        error("g_bracket must contain two increasing finite endpoints")
    return ["SO5-scan-plan-v3", "kind=bracket",
            "left=$(bitstring(bracket[1]))", "right=$(bitstring(bracket[2]))",
            "max_evals=$(Int(get(cfg, "max_evals", 16)))",
            "g_tolerance=$(repr(Float64(get(cfg, "g_tolerance", 1e-4))))"]
end

function check_physics_identity(record, store::CheckpointStore, what::AbstractString)
    get(record, "format_version", nothing) == FORMAT_VERSION ||
        error("$what has an incompatible checkpoint format")
    get(record, "physics_fingerprint", nothing) == store.physics_fingerprint ||
        error("$what belongs to a different physics, solver, objective, or source definition")
    get(record, "physical_sha256", nothing) == store.physical_sha256 ||
        error("$what physical definition SHA-256 mismatch")
    get(record, "source_sha256", nothing) == store.source_sha256 ||
        error("$what source SHA-256 mismatch")
end

function check_plan_identity(record, store::CheckpointStore, what::AbstractString)
    check_physics_identity(record, store, what)
    get(record, "plan_fingerprint", nothing) == store.plan_fingerprint ||
        error("$what is from a different g scan plan; use a new output path to preserve it")
    get(record, "plan_sha256", nothing) == store.plan_sha256 ||
        error("$what plan SHA-256 mismatch")
end

"""Share a per-g cache across scan plans only when physics and source agree."""
function open_store(config_path::AbstractString, output_path::AbstractString)
    cfg = TOML.parsefile(config_path)
    known = Set((PHYSICS_OPTIONS..., PLAN_OPTIONS..., IMPLEMENTATION_OPTIONS...))
    unknown = setdiff(Set(keys(cfg)), known)
    isempty(unknown) || error("Unknown scan config options: $(collect(unknown))")
    source_hash = source_sha256()
    physical_hash = hash_lines(normalized_physics_lines(cfg))
    plan_hash = hash_lines(normalized_plan_lines(cfg))
    physics_fp = hash_lines(("SO5-physics-v3", source_hash, physical_hash))
    plan_fp = hash_lines(("SO5-plan-v3", physics_fp, plan_hash))
    config_hash = bytes2hex(sha256(read(config_path)))
    root = if haskey(cfg, "point_cache_root")
        chosen = String(cfg["point_cache_root"])
        isabspath(chosen) ? chosen : joinpath(dirname(abspath(config_path)), chosen)
    else
        joinpath(dirname(abspath(output_path)), "so5_g_point_cache")
    end
    store = CheckpointStore(String(output_path), joinpath(root, physics_fp),
                            physics_fp, plan_fp, physical_hash, plan_hash,
                            source_hash, config_hash,
                            String(get(cfg, "mode", "paper_stress")))
    if isfile(store.output)
        check_plan_identity(TOML.parsefile(store.output), store, "Output")
    end
    manifest_path = joinpath(store.directory, "manifest.toml")
    if isfile(manifest_path)
        check_physics_identity(TOML.parsefile(manifest_path), store,
                               "Physics cache manifest")
    else
        if isdir(store.directory)
            non_temporary = filter(name -> !occursin(".tmp.", name),
                                   readdir(store.directory))
            isempty(non_temporary) ||
                error("Point cache has data but no manifest: $(store.directory)")
        end
        mkpath(store.directory)
        write_toml_atomic(manifest_path, Dict(
            "format_version" => FORMAT_VERSION,
            "physics_fingerprint" => store.physics_fingerprint,
            "physical_sha256" => store.physical_sha256,
            "source_sha256" => store.source_sha256))
    end
    return store
end

point_path(store::CheckpointStore, g::Float64) =
    joinpath(store.directory, "g_$(bitstring(g)).toml")

function validate_point(record, store::CheckpointStore, g::Float64)
    check_physics_identity(record, store, "Point g=$g")
    get(record, "status", nothing) == "complete" || error("Incomplete checkpoint for g=$g")
    get(record, "g_bits", nothing) == bitstring(g) || error("Checkpoint g bits mismatch")
    point = record["point"]
    point["g"] == g || error("Checkpoint numeric g mismatch")
    point["mode"] == store.mode || error("Checkpoint objective mode mismatch")
    isfinite(point["objective"]) || error("Checkpoint objective is non-finite")
    all(w -> get(w, "boundary_cluster_closed", false) &&
             w["returned_nev"] >= w["requested_nev"] &&
             w["returned_nev"] <= w["dim"] &&
             isfinite(w["boundary_h_residual"]) &&
             w["boundary_h_residual"] <= w["boundary_h_residual_tolerance"] &&
             (w["returned_nev"] == w["dim"] ||
              w["boundary_gap"] > w["boundary_gap_tolerance"]),
        point["windows"]) ||
        error("Checkpoint has an unresolved eigenvalue boundary cluster")
    for row in values(point["states"])
        isfinite(row["energy"]) && isfinite(row["c2"]) &&
            isfinite(row["h_residual"]) && isfinite(row["c2_residual"]) ||
            error("Checkpoint has non-finite state diagnostics")
    end
    return point
end

function plan_neutral_point(point)
    clean = deepcopy(point)
    for row in values(clean["states"])
        row["overlap_previous_evaluation"] = NaN
        row["previous_evaluated_g"] = NaN
    end
    clean["warnings"] = String[
        "Cached single-g result; overlap to another g depends on scan order and is not stored",
        "Same-label energy rank can switch at a crossing; global ground across all blocks is unverified",
    ]
    return clean
end

function load_point(store::CheckpointStore, g::Float64)
    path = point_path(store, g)
    isfile(path) || return nothing
    point = validate_point(TOML.parsefile(path), store, g)
    return plan_neutral_point(point)
end

function save_point!(store::CheckpointStore, point)
    g = Float64(point["g"])
    path = point_path(store, g)
    isfile(path) && error("Refusing to overwrite completed g=$g checkpoint")
    clean = plan_neutral_point(point)
    record = Dict(
        "format_version" => FORMAT_VERSION,
        "physics_fingerprint" => store.physics_fingerprint,
        "physical_sha256" => store.physical_sha256,
        "source_sha256" => store.source_sha256,
        "status" => "complete", "g_bits" => bitstring(g), "point" => clean)
    validate_point(record, store, g)
    write_toml_atomic(path, record)
    return path
end

function read_previous_output(store::CheckpointStore)
    isfile(store.output) || return nothing
    record = TOML.parsefile(store.output)
    check_plan_identity(record, store, "Output")
    return record
end

end # module
