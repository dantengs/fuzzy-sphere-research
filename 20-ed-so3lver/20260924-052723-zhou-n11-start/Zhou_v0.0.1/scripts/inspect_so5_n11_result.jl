#!/usr/bin/env julia
# Read only the compact, checksum-protected per-block result checkpoint.
using Serialization
using SHA
using Printf

length(ARGS) == 3 || error("usage: inspect_so5_n11_result.jl RESULT_CKPT EXPECTED_D TARGET_C2")
path, expected_dim, target_c2 = ARGS[1], parse(Int, ARGS[2]), parse(Float64, ARGS[3])
payload = joinpath(path, "payload.jls")
receipt = joinpath(path, "sha256.txt")
isfile(payload) && isfile(receipt) || error("Incomplete result checkpoint")
digest = bytes2hex(open(sha256, payload))
strip(read(receipt, String)) == digest || error("Result checkpoint SHA-256 mismatch")
x = open(deserialize, payload)
x.dim == expected_dim || error("Wrong block dimension: $(x.dim)")
rows = sort(x.rows; by=r -> r.energy)
length(rows) >= 32 || error("Fewer than 32 returned states")
all(r -> isfinite(r.energy) && isfinite(r.c2) && isfinite(r.rc) &&
         r.rh !== nothing && isfinite(r.rh) && isfinite(r.norm), rows) ||
    error("Invalid state data")
max_rc = maximum(r.rc for r in rows)
max_rh = maximum(r.rh for r in rows)
max_rc < 1e-6 && max_rh < 1e-6 || error("H/C2 residual gate failed")
gap = rows[end].energy - rows[end-1].energy
gap_tol = max(1e-7, 1e-8 * max(1.0, abs(rows[end].energy)))
gap > gap_tol || error("Open energy boundary: gap=$gap tol=$gap_tol")
matches = filter(r -> abs(r.c2 - target_c2) < 1e-5, rows)
isempty(matches) && error("No requested C2 target")
target = first(matches)
@printf("dimension=%d returned=%d gap=%.17g gap_tolerance=%.17g max_rH=%.17g max_rC=%.17g\n",
        x.dim, length(rows), gap, gap_tol, max_rh, max_rc)
@printf("target_E=%.17g target_C2=%.17g target_rH=%.17g target_rC=%.17g target_norm=%.17g\n",
        target.energy, target.c2, target.rh, target.rc, target.norm)
