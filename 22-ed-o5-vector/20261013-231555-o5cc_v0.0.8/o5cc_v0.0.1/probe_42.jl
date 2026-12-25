# v0.0.8b: 4+2 segmentation probe (basis level only).
# 2+2+2: A=(v+e1,v-e1), B=(v+e2,v-e2), C=(v0,s0)   (o5_v0.0.4 pruned segments, unchanged)
# 4+2:   AB=(v+e1,v-e1,v+e2,v-e2), C=(v0,s0)      (same QN rows, same pruning rule)
# Both must give the same composite dimension for every (L,Q1,Q2,p); the probe records what the
# larger AB segment costs (local Fock rows, multiplets, local L^2 diagonalisation time, peak RSS).
# usage: julia probe_42.jl N L q1 q2 p mode(222|42) out.toml
include(joinpath(@__DIR__, "common_cc.jl"))
const PB = Main.O5PrunedBasis

function ab_sectors(n, q1, q2)
    cols = Vector{Int64}[]
    for ne in 0:2n
        ok = false
        for a in 0:n, b in 0:n
            c1p2 = ne - a - b   # a = n(+e1), b = n(-e1), remaining split between +e2/-e2
            iseven(c1p2 + q2) || continue
            cp = (c1p2 + q2) ÷ 2; cm = (c1p2 - q2) ÷ 2
            (a - b == q1 && 0 <= cp <= n && 0 <= cm <= n) && (ok = true; break)
        end
        ok || continue
        ne <= n || continue                       # total Ne = n
        push!(cols, Int64[ne, mod((n - 1) * ne, 2), q1, q2, mod(ne, 2)])
    end
    reduce(hcat, cols)
end

ab_qns(n) = [GetNeQNDiag(4n), GetLz2QNDiag(n, 4), GetFlavQNDiag(n, 4, [1, -1, 0, 0], 1),
             GetFlavQNDiag(n, 4, [0, 0, 1, -1], 2), GetFlavQNDiag(n, 4, [1, 1, 1, 1], 0, 2)]

seginfo(s) = Dict{String,Any}("sectors" => size(s.sec, 2), "fock_rows" => sum(size(a, 1) for a in s.sts),
    "multiplets" => sum(size(a, 2) for a in s.sts), "sts_GiB" => PB._multiplet_payload(s) / 2^30,
    "max_sector_rows" => maximum(size(a, 1) for a in s.sts))

function main(args)
    n, L, q1, q2, p = parse.(Int, args[1:5]); mode = args[6]; out = args[7]
    cc_setup!(Threads.nthreads())
    r = Dict{String,Any}("n" => n, "L" => L, "q1" => q1, "q2" => q2, "p" => p, "mode" => mode, "threads" => Threads.nthreads())
    m0 = memory()
    if mode == "222"
        t = @elapsed seg = build_pruned_segments(n; L, q1, q2, parity=p, num_th=Threads.nthreads())
        tc = @elapsed sp = build_pruned_space(seg)
        r["segments"] = [seginfo(seg.spaces[i]) for i in (seg.ident_seg[2] == seg.ident_seg[1] ? (1, 3) : (1, 2, 3))]
    else
        t = @elapsed begin
            secab = ab_sectors(n, q1, q2)
            raw = BuildSegSpace(4n, secab, ab_qns(n), GetLzLpTerms(n, 4), zero(Terms), [0.0], PB.Baseline.MODUL;
                                eltype=Float64, num_th=Threads.nthreads(), disp_std=false)
            ab, _ = PB._prune_segment(raw, n, L); raw = nothing; GC.gc()
            secc = PB.Baseline.segment_sectors(n, 3, q1, q2, p)
            keep = findall(k -> mod(k, 2) == mod(n - q1 - q2, 2), vec(secc[1, :]))
            rawc = BuildSegSpace(2n, secc[:, keep], PB.Baseline.segment_qns(n, 3), GetLzLpTerms(n, 2), zero(Terms), [0.0],
                                 PB.Baseline.MODUL; eltype=Float64, num_th=Threads.nthreads(), disp_std=false)
            cseg, _ = PB._prune_segment(rawc, n, L)
        end
        tc = @elapsed sp = BuildCompSpace(SegSpace{Float64}[ab, cseg], Int64[n, 0, q1, q2, p], 2L; disp_std=false)
        r["segments"] = [seginfo(ab), seginfo(cseg)]
    end
    r["segments_s"] = t; r["compspace_s"] = tc; r["dim"] = sp.dim; r["channels"] = sp.nch
    r["peak_GiB"] = memory()["peak_rss_bytes"] / 2^30; r["start_GiB"] = m0["peak_rss_bytes"] / 2^30
    println(mode, " n=", n, " L=", L, " dim=", sp.dim, " nch=", sp.nch, " seg=", round(t; digits=2), "s comp=", round(tc; digits=2),
            "s peak=", round(r["peak_GiB"]; digits=2), " segs=", [(s["fock_rows"], s["multiplets"]) for s in r["segments"]])
    r["status"] = "complete"; save_atomic(out, r)
end
main(ARGS)
