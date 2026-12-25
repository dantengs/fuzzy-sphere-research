# overlap_chain.jl -- T05b identity tracking: |<v(g)|v(g')>| of each stfig5 target between consecutive g (2026-10-26).
# Read-only on stfig5_runner(_v2) point checkpoints; no eigensolves.
#
#   julia --threads=T overlap_chain.jl N OUT.csv ROOT1 [ROOT2 ...]
#
# Every ROOT is an output root of stfig5_runner_v2 (ROOT/points/<g bits>/result.ckpt).  Points of all roots are pooled
# by g; a target's vector at g is taken from the first root that holds it.  Consecutive points (sorted by g) are paired
# per target only when the basis fingerprint of that target's block is identical in both rows (otherwise the pair is
# written with status basis_mismatch and no overlap).  Optional ENV OVL_G = comma list of g (decimal or hex) restricts
# the pooled points.  Vectors are compared through |dot| (the sign of an eigenvector is arbitrary).
using Serialization, LinearAlgebra, Printf, SHA

N = parse(Int, ARGS[1]); outcsv = ARGS[2]; roots = ARGS[3:end]
const BLOCK = Dict(:E0 => "s0_s0_L0", :S => "s0_s0_L0", :T => "s0_s0_L0", :J => "s0_s1_L1", :curlJ => "s0_s1_L1",
                   :dphi => "s0_s0_L1", :stress => "s0_s0_L2", :ddphi => "s0_s0_L2")
const TARGETS = (:E0, :S, :T, :J, :curlJ, :dphi, :stress, :ddphi)
gsel = haskey(ENV, "OVL_G") ? Set(parse.(Float64, split(ENV["OVL_G"], ","; keepempty=false))) : nothing

function loadp(p)
    f = joinpath(p, "payload.jls")
    strip(read(joinpath(p, "sha256.txt"), String)) == open(io -> bytes2hex(sha256(io)), f) || error("checksum mismatch $p")
    open(deserialize, f)
end
bits2g(b) = reinterpret(Float64, parse(UInt64, b; base=2))

# index: g => list of (root, path)
pts = Dict{Float64,Vector{Tuple{String,String}}}()
for r in roots, b in readdir(joinpath(r, "points"))
    p = joinpath(r, "points", b, "result.ckpt"); isdir(p) || continue
    g = bits2g(b); (gsel === nothing || g in gsel) || continue
    push!(get!(pts, g, Tuple{String,String}[]), (r, p))
end
gs = sort(collect(keys(pts)))
println("OVL_START N=$N points=$(length(gs)) roots=$(roots) g=$(gs)")

rowget(row, k) = (i = findfirst(x -> first(x) == k, row); i === nothing ? nothing : last(row[i]))
prev = Dict{Symbol,Any}()          # target => (g, vec, sha, E, root)
out = String["N,target,g_from,g_to,overlap,status,E_from,E_to,root_from,root_to,norm_from,norm_to"]
for g in gs
    cur = Dict{Symbol,Any}()
    for (r, p) in pts[g]
        x = loadp(p)
        for t in TARGETS
            haskey(cur, t) && continue
            haskey(x.vectors, t) || continue
            sha = rowget(x.row, "basis_sha_" * BLOCK[t]); E = rowget(x.row, "E_$t")
            cur[t] = (g=g, v=copy(x.vectors[t]), sha=sha, E=E, root=r)
        end
        x = nothing
    end
    GC.gc()
    for t in TARGETS
        haskey(cur, t) || continue
        c = cur[t]
        if haskey(prev, t)
            q = prev[t]
            if q.sha == c.sha && length(q.v) == length(c.v)
                ov = abs(dot(q.v, c.v)); st = "ok"
            else
                ov = NaN; st = "basis_mismatch"
            end
            push!(out, @sprintf("%d,%s,%.17g,%.17g,%.12f,%s,%.15g,%.15g,%s,%s,%.12f,%.12f", N, t, q.g, c.g, ov, st, q.E, c.E,
                                basename(q.root), basename(c.root), norm(q.v), norm(c.v)))
            println(@sprintf("OVL N=%d %-6s g %.6g -> %.6g  |<.|.>| = %.6f  %s", N, t, q.g, c.g, ov, st))
        end
        prev[t] = c
    end
    flush(stdout)
end
mkpath(dirname(abspath(outcsv)))
open(io -> foreach(l -> println(io, l), out), outcsv, "w")
println("OVL_DONE N=$N pairs=$(length(out) - 1) -> $outcsv")
