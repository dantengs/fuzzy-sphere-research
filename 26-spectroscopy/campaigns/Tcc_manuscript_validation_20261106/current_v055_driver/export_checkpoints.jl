using Serialization, SHA, TOML

function checked_load(root, relative_path)
    path = joinpath(root, relative_path)
    payload = read(joinpath(path, "payload.jls"))
    digest = bytes2hex(sha256(payload))
    expected = strip(read(joinpath(path, "sha256.txt"), String))
    digest == expected || error("Checkpoint SHA mismatch at $relative_path")
    return deserialize(IOBuffer(payload)), digest
end

plain(x) = x
plain(x::AbstractDict) = Dict(string(k) => plain(v) for (k, v) in x)
plain(x::NamedTuple) = Dict(string(k) => plain(v) for (k, v) in pairs(x))
plain(x::Tuple) = [plain(v) for v in x]
plain(x::AbstractVector) = [plain(v) for v in x]

function write_edge(root, output, key, relative_path; kk=false)
    edge, digest = checked_load(root, relative_path)
    rows, columns = size(first(edge.overlaps))
    all(m -> size(m) == (rows, columns) && all(isfinite, m), edge.overlaps) ||
        error("Inconsistent overlap shape at $relative_path")
    parts = length(edge.overlaps)
    size(edge.image_gram) == (parts, parts, columns) && all(isfinite, edge.image_gram) ||
        error("Invalid image Gram at $relative_path")
    name = key * ".f64"
    path = joinpath(output, name)
    open(path, "w") do io
        for matrix in edge.overlaps
            write(io, Float64.(matrix))
        end
        write(io, Float64.(edge.image_gram))
    end
    meta = Dict{String,Any}(
        "relative_path" => relative_path,
        "checkpoint_sha256" => digest,
        "bin" => name,
        "bin_sha256" => bytes2hex(open(sha256, path)),
        "nt" => rows,
        "ns" => columns,
        "parts" => parts,
    )
    if kk
        for field in (:li, :lf, :source_E, :source_C2, :target_E, :target_C2,
                      :energy_atol, :target_frontier, :source_sha, :target_sha, :input_binding)
            meta[string(field)] = plain(getproperty(edge, field))
        end
        meta["name"] = key
    else
        meta["name"] = edge.name
        meta["scols"] = edge.scols
        meta["identity"] = plain(edge.identity)
    end
    return meta
end

function main(root, output)
    mkdir(output)
    manifest = Dict{String,Any}()
    paths = Dict(
        "normalization_gamma0" => "production_3663/edges/gamma2_r0_L0_L0.ckpt",
        "production_forward" => "production_3663/half/edges/half_gamma2_r1_phi_L1.ckpt",
        "production_reverse" => "production_3663/half/edges/half_gamma2_r1_rev_L1.ckpt",
        "stageB_projected_gamma1" => "stageB_prelim81/edges/half_gamma2_L1.ckpt",
        "stageB_raw_control" => "stageB_prelim81/edges/raw_phi_J_control.ckpt",
    )
    manifest["ope_edges"] = Dict(key => write_edge(root, output, key, path) for (key, path) in paths)
    manifest["kk_edges"] = [
        write_edge(root, output, key, "stageB_prelim81/kk/edges/$key.ckpt"; kk=true)
        for key in ("L0_L1", "L1_L0", "L1_L1", "L1_L2")
    ]
    calibration, calibration_sha = checked_load(root, "production_3663/run_kk/calibration.ckpt")
    manifest["calibration"] = Dict("coefficients" => calibration.coefficients,
        "alpha" => calibration.alpha, "E0" => calibration.E0, "checkpoint_sha256" => calibration_sha)
    mode_sets = Dict{String,Any}()
    for l in 0:1
        projection, digest = checked_load(root, "stageB_prelim81/kk/L$l.ckpt")
        # These modes give the row and column coordinates of the stored OPE matrix.
        # Deliberately omit the saved K2 and all classification/coverage fields.
        modes = [Dict("label" => m.label, "c2" => m.c2, "P" => m.P, "pseg" => m.pseg,
                      "energy" => m.energy, "coeff" => m.coeff, "source_sha" => m.source_sha)
                 for m in projection.modes]
        mode_sets["L$l"] = Dict("N" => projection.N, "L" => projection.L, "sector" => projection.sector,
            "modes" => modes, "source_sha" => projection.source_sha, "threshold" => projection.threshold,
            "input_binding" => projection.input_binding, "vacuum_raw_factor" => projection.vacuum_raw_factor,
            "calibration" => Dict("coefficients" => projection.calibration.coefficients,
                "alpha" => projection.calibration.alpha, "E0" => projection.calibration.E0),
            "checkpoint_sha256" => digest)
    end
    manifest["kk_modes"] = mode_sets
    manifest["julia_version"] = string(VERSION)
    open(joinpath(output, "checkpoints.toml"), "w") do io
        TOML.print(io, manifest; sorted=true)
    end
    println("Decoded and checked 12 small Julia checkpoints locally.")
end

main(ARGS[1], ARGS[2])
