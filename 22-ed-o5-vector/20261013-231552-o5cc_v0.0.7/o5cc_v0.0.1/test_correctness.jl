# G1/G2/G3 correctness against the unmodified o5_v0.0.4/6 block (dense, small N).
# usage: julia test_correctness.jl N out.toml [dense_max=7000] [channels=all]
include(joinpath(@__DIR__, "common_cc.jl"))

function multiset_diff(Ea, ca, Eb, cb)
    labels = sort(unique(round.(Int, vcat(ca, cb))))
    worst = 0.0; ok = true
    for l in labels
        a = sort(Ea[round.(Int, ca) .== l]); b = sort(Eb[round.(Int, cb) .== l])
        length(a) == length(b) || (ok = false; continue)
        isempty(a) || (worst = max(worst, maximum(abs.(a - b))))
    end
    ok, worst
end

function xsign(q1)
    iseven(q1) ? 1 : -1
end

function run_channel(n, ch, dense_max)
    name, L, q1, q2, p, c, count = ch
    row = Dict{String,Any}("channel" => name, "L" => L, "q1" => q1, "q2" => q2, "p" => p, "C2" => c)
    base = cc_baseline(n, L, q1, q2, p)
    row["dim"] = base.dim
    base.dim <= dense_max || (row["skipped"] = "dim > dense_max"; return row)
    ref = cc_dense_spectrum(base.H, base.C, base.dim)
    row["baseline_tasks"] = base.tasks_H; row["baseline_bytes_H"] = base.bytes_H
    tgt = findall(x -> abs(x - c) < 1e-6, ref.c2)
    row["target_energies_baseline"] = ref.E[tgt[1:min(end, count + 2)]]
    ys = collect(Iterators.product(reflection_sectors(q1, q2)...))
    subs = Dict{String,Any}[]
    allE = Float64[]; allc = Float64[]
    best = nothing
    for (y1, y2) in ys
        (y1 === nothing && y2 === nothing) && continue
        blk = cc_block(n, L, q1, q2, p; y1, y2)
        sp = cc_dense_spectrum(blk.H, blk.C, blk.dim)
        append!(allE, sp.E); append!(allc, sp.c2)
        s = Dict{String,Any}("y1" => string(y1), "y2" => string(y2), "dim" => blk.dim,
                             "tasks_H" => blk.tasks_H, "bytes_H" => blk.bytes_H, "bytes_C" => blk.bytes_C,
                             "hermiticity" => sp.herr)
        t = findall(x -> abs(x - c) < 1e-6, sp.c2)
        s["target_count"] = length(t)
        isempty(t) || (s["lowest_target"] = sp.E[t[1]])
        # ---- G1: exchange parity inside the sub-block
        if q1 == q2 == 0 && blk.space.sgsp[1] === blk.space.sgsp[2]
            perm, sgn = exchange_map(blk.space)
            xv(v) = (w = similar(v); for i in eachindex(v); w[perm[i]] = sgn[i] * v[i]; end; w)
            x = normalize(randn(MersenneTwister(7), blk.dim))
            s["X_commutator_H"] = norm(blk.H(xv(x)) - xv(blk.H(x))) / norm(blk.H(x))
            s["X_commutator_C2"] = norm(blk.C(xv(x)) - xv(blk.C(x))) / norm(blk.C(x))
            xE = Float64[]; xc = Float64[]
            for sigma in (1, -1)
                sec = ExchangeSector(perm, sgn, sigma)
                length(sec) == 0 && continue
                rH = ReducedAction(blk.H, sec); rC = ReducedAction(blk.C, sec)
                rs = cc_dense_spectrum(rH, rC, length(sec))
                append!(xE, rs.E); append!(xc, rs.c2)
                tx = findall(v -> abs(v - c) < 1e-6, rs.c2)
                s["X$(sigma > 0 ? "+" : "-")"] = Dict("dim" => length(sec), "target_count" => length(tx),
                    "lowest_target" => isempty(tx) ? NaN : rs.E[tx[1]])
            end
            okx, dx = multiset_diff(xE, xc, sp.E, sp.c2)
            s["X_union_matches"] = okx; s["X_union_max_dE"] = dx
        end
        # ---- G3: H + lambda (C2 - c) with ordinary Lanczos in this sector
        if length(t) >= count + 2
            tops = sp.E[t[count+2]] - sp.E[1]
            lambda = max(1.0, 2tops)
            A = PenaltyAction(blk.H, blk.C, lambda, c)
            sector_op = A; dd = blk.dim
            if haskey(s, "X+") && s["X+"]["target_count"] >= count + 2
                perm, sgn = exchange_map(blk.space)
                sector_op = ReducedAction(A, ExchangeSector(perm, sgn, 1)); dd = length(sector_op.sector)
                s["G3_sector"] = "X+"
            end
            k = count + 2
            if dd > k + 2
                r = cc_lanczos(sector_op, dd, k)
                want = sp.E[t[1:k]]
                if haskey(s, "G3_sector")    # X+ targets only
                    rr = ReducedAction(blk.C, sector_op.sector)
                    rs = cc_dense_spectrum(ReducedAction(blk.H, sector_op.sector), rr, dd)
                    tx = findall(v -> abs(v - c) < 1e-6, rs.c2); want = rs.E[tx[1:k]]
                end
                s["G3"] = Dict("lambda" => lambda, "k" => k, "dim" => dd, "calls" => r.calls,
                               "max_dE_vs_dense" => maximum(abs.(r.E - want)))
            end
        end
        push!(subs, s)
        best = blk
        GC.gc()
    end
    if !isempty(subs)
        ok, d = multiset_diff(allE, allc, ref.E, ref.c2)
        row["sectors"] = subs
        row["sum_dims"] = sum(s["dim"] for s in subs)
        row["union_matches"] = ok && row["sum_dims"] == base.dim
        row["union_max_dE"] = d
    end
    # G3 also on the unsplit block (J, or any block): penalty vs dense
    if length(tgt) >= count + 2
        lambda = max(1.0, 2(ref.E[tgt[count+2]] - ref.E[1])); k = count + 2
        r = cc_lanczos(PenaltyAction(base.H, base.C, lambda, c), base.dim, k)
        row["G3_unsplit"] = Dict("lambda" => lambda, "k" => k, "calls" => r.calls,
                                 "max_dE_vs_dense" => maximum(abs.(r.E - ref.E[tgt[1:k]])),
                                 "full_index_of_kth_target" => tgt[k])
    end
    row
end

function main(args)
    n = parse(Int, args[1]); out = args[2]
    dense_max = length(args) >= 3 ? parse(Int, args[3]) : 7000
    pick = length(args) >= 4 ? split(args[4], ",") : nothing
    cc_setup!(Threads.nthreads())
    res = Dict{String,Any}("n" => n, "threads" => Threads.nthreads(), "channels" => Any[])
    for ch in CHANNELS
        pick === nothing || ch[1] in pick || continue
        t = @elapsed row = run_channel(n, ch, dense_max)
        row["seconds"] = t
        push!(res["channels"], row)
        println("N$n ", ch[1], " dim=", row["dim"], " union=", get(row, "union_matches", "-"),
                " dE=", get(row, "union_max_dE", "-"), " t=", round(t; digits=1)); flush(stdout)
        save_atomic(out, res)
    end
    res["status"] = "complete"; save_atomic(out, res)
end
main(ARGS)
