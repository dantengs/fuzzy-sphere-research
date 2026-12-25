#!/usr/bin/env julia
# One new g evaluation, with branch overlap anchored to saved g=0.9437 vectors.
using LinearAlgebra
using Serialization
using SHA
using TOML

include(joinpath(@__DIR__, "so5_g_scan.jl"))

length(ARGS) == 3 || error("usage: run_so5_n11_refine_from_eig.jl CONFIG.toml OUTPUT.toml REFERENCE_CHECKPOINT_DIR")
config_path, output_path, reference_root = ARGS
cfg = TOML.parsefile(config_path)
cfg["N"] == 11 && cfg["mode"] == "paper_stress" || error("N=11 paper-stress config required")
length(cfg["g_values"]) == 1 || error("Exactly one new g is required")
g_new = Float64(only(cfg["g_values"]))
isfinite(g_new) && 0.9437 < g_new < 0.98 || error("Refinement g must lie inside the verified bracket")
seed_path = joinpath(dirname(output_path), "g-seed-n11.toml")
seed = TOML.parsefile(seed_path)
seed["N"] == 11 && seed["status"] == "complete" &&
    seed["mode"] == "paper_stress" || error("Incomplete N=11 seed scan")
seed_points = sort(seed["points"]; by=p -> Float64(p["g"]))
Float64[p["g"] for p in seed_points] == [0.9, 0.9437, 0.98] ||
    error("Unexpected seed g grid")
x0, x1, x2 = Float64[p["g"] for p in seed_points]
y0, y1, y2 = Float64[p["objective"] for p in seed_points]
y1 > 0 && y2 < 0 || error("The physical F(g) root is not bracketed")
for name in ("ground", "current", "stress")
    overlap = Float64(seed_points[end]["states"][name]["overlap_previous_evaluation"])
    isfinite(overlap) && overlap >= 0.7 ||
        error("The seed scan lost $name branch continuity")
end
left_slope = (y1-y0)/(x1-x0)
right_slope = (y2-y1)/(x2-x1)
quadratic = (right_slope-left_slope)/(x2-x0)
abs(quadratic) > 1e-12 || error("Seed curvature is too small for quadratic refinement")
linear = left_slope-quadratic*(x0+x1)
constant = y0-quadratic*x0^2-linear*x0
discriminant = linear^2-4*quadratic*constant
discriminant >= 0 || error("Seed interpolation has no real root")
roots = [(-linear+sqrt(discriminant))/(2*quadratic),
         (-linear-sqrt(discriminant))/(2*quadratic)]
estimates = filter(r -> x1 < r < x2, roots)
length(estimates) == 1 && abs(g_new-only(estimates)) < 1e-6 ||
    error("Refinement g does not match the seed's bracketed quadratic root")
if get(ENV, "ZHOU_REFINE_PREFLIGHT_ONLY", "0") == "1"
    println("refinement_preflight_g=", g_new,
            " interpolated_g=", only(estimates),
            " seed_scan_sha256=", bytes2hex(open(sha256, seed_path)))
    exit()
end

targets = ZhouGScan.Target[ZhouGScan.GROUND, ZhouGScan.CURRENT, ZhouGScan.STRESS]
scan = ZhouGScan.prepare_scan(11, targets;
                             row_cache_mib=Int(get(cfg, "segment_cache_mib", 256)))
ZhouGScan.set_g!(scan, 0.9437)

function sha_file(path)
    bytes2hex(open(sha256, path))
end

function checked_checkpoint(path)
    payload = joinpath(path, "payload.jls")
    digest = joinpath(path, "sha256.txt")
    isfile(payload) && isfile(digest) || error("Missing reference checkpoint $path")
    sha_file(payload) == strip(read(digest, String)) ||
        error("Reference checkpoint checksum mismatch $path")
    return open(deserialize, payload), sha_file(payload)
end

reference = Dict{String,Any}()
for (name, key, c2) in (("ground", (0, 0, 0), 0.0),
                        ("current", (0, 1, 1), 3.0),
                        ("stress", (0, 0, 2), 0.0))
    sa, sb, l = key
    blockdir = joinpath(reference_root, "blocks", "s$(sa)_s$(sb)_L$(l)")
    saved, result_sha = checked_checkpoint(joinpath(blockdir, "result_h.ckpt"))
    eig, eig_sha = checked_checkpoint(joinpath(blockdir, "eig.ckpt"))
    saved.meta.run.nm == 11 && saved.meta.run.g == 0.9437 ||
        error("Wrong N or g in $name reference")
    eig.meta.run == saved.meta.run || error("Reference eig/result metadata mismatch")
    block = scan.blocks[key]
    saved.dim == eig.dim == block.h.cpspd.dim ||
        error("Reference and affine basis dimensions differ for $name")
    length(saved.rows) == length(eig.energy) == size(eig.vectors, 2) ||
        error("Reference energy and vector counts differ for $name")
    ids = findall(i -> abs(saved.rows[i].c2 - c2) < 1e-5 &&
                       saved.rows[i].rc < 1e-6 &&
                       saved.rows[i].rh !== nothing && saved.rows[i].rh < 1e-6,
                  eachindex(saved.rows))
    isempty(ids) && error("No verified $name reference C2 state")
    index = sort(ids; by=i -> saved.rows[i].energy)[1]
    psi = Vector{Float64}(@view eig.vectors[:, index])
    energy = Float64(saved.rows[index].energy)
    energy == eig.energy[index] || error("Reference energy/index mismatch")
    hpsi = block.h * psi
    cpsi = block.c2 * psi
    rh = norm(hpsi - energy * psi) / max(1.0, norm(hpsi))
    rc = norm(cpsi - c2 * psi) / max(1.0, norm(cpsi))
    rh < 1e-7 && rc < 1e-7 ||
        error("Affinely reconstructed H/C2 basis disagrees with $name reference: rH=$rh rC=$rc")
    scan.previous[name] = (0.9437, psi)
    reference[name] = Dict("block" => string(key), "energy" => energy,
                           "index" => index, "h_residual_in_affine_basis" => rh,
                           "c2_residual_in_affine_basis" => rc,
                           "result_sha256" => result_sha, "eig_sha256" => eig_sha)
    eig = nothing
    saved = nothing
    GC.gc()
end

store = ZhouGScan.SO5GCheckpoint.open_store(config_path, output_path)
isfile(ZhouGScan.SO5GCheckpoint.point_path(store, g_new)) &&
    error("New g already cached without this reference-vector continuity test")
result = ZhouGScan.scan!(scan, cfg; store)
point = only(result["points"])
for name in ("ground", "current", "stress")
    overlap = Float64(point["states"][name]["overlap_previous_evaluation"])
    isfinite(overlap) && overlap >= 0.7 ||
        error("Unverified SO(5) branch continuity for $name at g=$g_new")
end
result["reference_g"] = 0.9437
result["seed_scan_sha256"] = sha_file(seed_path)
result["interpolated_g"] = only(estimates)
result["reference_vectors"] = reference
result["reference_policy"] = "Saved 0.9437 eigenvectors were SHA-checked and revalidated against the affine H/C2 basis before measuring absolute overlaps"
ZhouGScan.SO5GCheckpoint.write_toml_atomic(output_path, result)
println("refinement g=", g_new, " F=", point["objective"])
