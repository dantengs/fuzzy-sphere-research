# idcheck_readonly.jl -- read-only identity evidence beyond T05b (2026-10-27).  No eigensolves.
#
#   julia idcheck_readonly.jl N OUT.csv GREF LABEL1=ROOT1 [LABEL2=ROOT2 ...]
#
# For every target vector stored in the point checkpoints (ROOT/points/<g bits>/result.ckpt) it writes one row with
#   ov_prev : |<v(g_prev)|v(g)>| to the previous g holding that target in the SAME basis (fingerprint of its block),
#   ov_ref  : |<v(GREF)|v(g)>|   direct overlap with the reference point (each N's g*), same basis only,
#   gap_below / gap_above : distance to the nearest state of the same label (C2, P_phys) in that sector's window,
#   n_same  : number of same-label states in the window; above_in_window=false means no higher same-label state was
#             resolved (the gap above is then unknown, not infinite).
# Several roots holding the same target at the same g: the first is "primary" (feeds ov_prev of the next g); the others
# are "dup" rows with ov_prev = overlap with the primary when the basis matches (expected 1).
# Optional ENV OVL_G = comma list of decimal g restricting the points read.  Overlaps use |dot| (eigenvector sign is arbitrary).
using Serialization, LinearAlgebra, Printf, SHA

N = parse(Int, ARGS[1]); outcsv = ARGS[2]; gref = parse(Float64, ARGS[3])
roots = [(String(first(split(a, "=", limit=2))), String(last(split(a, "=", limit=2)))) for a in ARGS[4:end]]
const BLOCK = Dict(:E0 => "s0_s0_L0", :S => "s0_s0_L0", :T => "s0_s0_L0", :phi => "s0_s0_L0", :J => "s0_s1_L1",
                   :curlJ => "s0_s1_L1", :dphi => "s0_s0_L1", :dT => "s0_s0_L1", :stress => "s0_s0_L2",
                   :ddphi => "s0_s0_L2", :dJ => "s0_s1_L2")
gsel = haskey(ENV, "OVL_G") ? parse.(Float64, split(ENV["OVL_G"], ","; keepempty=false)) : nothing
insel(g) = gsel === nothing || g == gref || any(x -> abs(x - g) <= 1e-12, gsel)

function loadp(p)
    f = joinpath(p, "payload.jls")
    strip(read(joinpath(p, "sha256.txt"), String)) == open(io -> bytes2hex(sha256(io)), f) || error("checksum mismatch $p")
    open(deserialize, f)
end
bits2g(b) = reinterpret(Float64, parse(UInt64, b; base=2))
rowget(row, k) = (i = findfirst(x -> first(x) == k, row); i === nothing ? nothing : last(row[i]))

pts = Dict{Float64,Vector{Tuple{String,String}}}()
for (lab, r) in roots
    isdir(joinpath(r, "points")) || (println("IDC_WARN no points dir in $r"); continue)
    for b in readdir(joinpath(r, "points"))
        p = joinpath(r, "points", b, "result.ckpt"); isdir(p) || continue
        g = bits2g(b); insel(g) || continue
        push!(get!(pts, g, Tuple{String,String}[]), (lab, p))
    end
end
gs = sort(collect(keys(pts)))
println("IDC_START N=$N gref=$gref points=$(length(gs)) g=$(gs)")

"""Window evidence for target t: (sector, k, n_same, gap_below, gap_above, above_in_window)."""
function wininfo(x, t)
    for (sec, w) in x.windows
        haskey(w.idx, t) || continue
        i = w.idx[t]; (1 <= i <= length(w.E)) || continue
        same = [j for j in eachindex(w.E) if j != i && abs(w.C2[j] - w.C2[i]) <= 1e-6 && w.P_phys[j] == w.P_phys[i]]
        below = [w.E[i] - w.E[j] for j in same if w.E[j] <= w.E[i]]
        above = [w.E[j] - w.E[i] for j in same if w.E[j] > w.E[i]]
        return (sec, w.k, length(same) + 1, isempty(below) ? NaN : minimum(below), isempty(above) ? NaN : minimum(above), !isempty(above))
    end
    return ("", 0, 0, NaN, NaN, false)
end

ref = Dict{Symbol,Any}()                   # target => (v, sha, root)
if haskey(pts, gref)
    for (lab, p) in pts[gref]
        x = loadp(p)
        for (t, v) in x.vectors
            haskey(BLOCK, t) && !haskey(ref, t) || continue
            ref[t] = (v=copy(v), sha=rowget(x.row, "basis_sha_" * BLOCK[t]), root=lab)
        end
        x = nothing; GC.gc()
    end
end
println("IDC_REF targets=$(sort(collect(keys(ref))))")

out = String["N,target,g,root,role,E,sector,window_k,n_same,gap_below,gap_above,above_in_window,ov_prev,g_prev,root_prev,ov_ref,ref_root,sha8"]
prev = Dict{Symbol,Any}()
for g in gs
    cur = Dict{Symbol,Any}()
    for (lab, p) in pts[g]
        x = loadp(p)
        for (t, v) in x.vectors
            haskey(BLOCK, t) || continue
            sha = rowget(x.row, "basis_sha_" * BLOCK[t]); E = rowget(x.row, "E_$t")
            sec, k, nsame, gb, ga, ain = wininfo(x, t)
            r = get(ref, t, nothing)
            ovr = (r !== nothing && r.sha == sha && length(r.v) == length(v)) ? abs(dot(r.v, v)) : NaN
            if haskey(cur, t)                       # duplicate at the same g
                c = cur[t]; ovp = (c.sha == sha && length(c.v) == length(v)) ? abs(dot(c.v, v)) : NaN
                role, gp, rp = "dup", g, c.root
            else
                q = get(prev, t, nothing)
                ovp = (q !== nothing && q.sha == sha && length(q.v) == length(v)) ? abs(dot(q.v, v)) : NaN
                role, gp, rp = "primary", q === nothing ? NaN : q.g, q === nothing ? "" : q.root
                cur[t] = (g=g, v=copy(v), sha=sha, root=lab)
            end
            push!(out, @sprintf("%d,%s,%.17g,%s,%s,%.15f,%s,%d,%d,%.6e,%.6e,%s,%.12f,%.17g,%s,%.12f,%s,%s", N, t, g, lab, role, E,
                                sec, k, nsame, gb, ga, ain, ovp, gp, rp, ovr, r === nothing ? "" : r.root, sha === nothing ? "" : first(sha, 8)))
        end
        x = nothing; GC.gc()
    end
    for (t, c) in cur
        prev[t] = c
    end
    println(@sprintf("IDC g=%.6g targets=%s", g, join(sort(string.(collect(keys(cur)))), "/"))); flush(stdout)
end
mkpath(dirname(abspath(outcsv)))
open(io -> foreach(l -> println(io, l), out), outcsv, "w")
println("IDC_DONE N=$N rows=$(length(out) - 1) -> $outcsv")
