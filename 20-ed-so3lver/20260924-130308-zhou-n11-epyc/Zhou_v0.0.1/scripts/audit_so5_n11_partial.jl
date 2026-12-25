#!/usr/bin/env julia
# Read compact, SHA-protected per-block results without loading eigenvectors.
using Serialization
using SHA
using Printf

length(ARGS) == 1 || error("usage: audit_so5_n11_partial.jl CHECKPOINT_DIR")
root = ARGS[1]
dimensions = Dict(
    (0,0,0)=>1280172, (0,0,1)=>3785172, (0,0,2)=>6235308,
    (0,1,0)=>2107440, (0,1,1)=>6295212, (0,1,2)=>10323096,
    (0,2,0)=>1046222, (0,2,1)=>3103550, (0,2,2)=>5098606,
    (1,1,0)=>3513968, (1,1,1)=>10446552, (1,1,2)=>17155256,
    (1,2,0)=>1738024, (1,2,1)=>5179662, (1,2,2)=>8488658,
    (2,2,0)=>869902, (2,2,1)=>2583110, (2,2,2)=>4234386)

sha_file(path) = bytes2hex(open(sha256, path))
all_rows = NamedTuple[]
complete = 0
println("block\tdimension\treturned\tlowest_E\tboundary_gap\tmax_rH\tmax_rC\tobserved_C2")
for key in sort(collect(keys(dimensions)))
    sa, sb, l = key
    path = joinpath(root, "blocks", "s$(sa)_s$(sb)_L$(l)", "result_h.ckpt")
    isdir(path) || continue
    payload = joinpath(path, "payload.jls")
    receipt = joinpath(path, "sha256.txt")
    isfile(payload) && isfile(receipt) || error("Incomplete checkpoint $key")
    sha_file(payload) == strip(read(receipt, String)) ||
        error("SHA-256 mismatch $key")
    saved = open(deserialize, payload)
    saved.dim == dimensions[key] || error("Wrong N=11 dimension $key")
    saved.meta.run.nm == 11 && saved.meta.run.g == 0.9753477137817606 ||
        error("Wrong N or approved g in $key")
    rows = sort(saved.rows; by=r -> r.energy)
    length(rows) >= 40 || error("Fewer than 40 returned states in $key")
    all(r -> (r.si, r.sj, r.l) == key &&
             all(isfinite, (r.energy, r.c2, r.rc, r.norm)) &&
             r.rh !== nothing && isfinite(r.rh) &&
             r.rc < 1e-6 && r.rh < 1e-6 && abs(r.norm - 1) < 1e-6,
        rows) || error("Invalid H/C2 state in $key")
    gap = rows[end].energy - rows[end-1].energy
    tolerance = max(1e-7, 1e-8 * max(1.0, abs(rows[end].energy)))
    gap > tolerance || error("Open energy window in $key: gap=$gap")
    labels = join(sort(unique(round(r.c2; digits=6) for r in rows)), ",")
    @printf("%s\t%d\t%d\t%.17g\t%.9g\t%.9g\t%.9g\t%s\n",
            string(key), saved.dim, length(rows), rows[1].energy, gap,
            maximum(r.rh for r in rows), maximum(r.rc for r in rows), labels)
    append!(all_rows, rows)
    global complete += 1
end
println("verified_blocks=", complete, "/18 saved_states=", length(all_rows))
if complete == 18
    ground = minimum(r.energy for r in all_rows if
                     (r.si, r.sj, r.l) == (0,0,0) && abs(r.c2) < 1e-5)
    ground == minimum(r.energy for r in all_rows) ||
        error("C2=0 ground is not the global lowest among 18 blocks")
    println("global_ground_verified_among_18_blocks=true")
end
