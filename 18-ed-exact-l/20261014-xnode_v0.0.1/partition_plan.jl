# xnode v0.0.1 phase 0: exact tile partition planner for distributed Tcc (no vectors, no operator elements).
#
#   skeleton N SRC OUT.jls                    SRC = segment_spaces.ckpt dir | segment_split dir | build
#   plan     SKEL.jls OUTDIR [P=1,2,4,6,8] [blocks=all|s0_s1_L3,...] [lmax=4] [alpha=0.25] [exchange=1]
#   validate N g [P=2,3] [L=0,1,2]            small N: real operators; exact structural + matvec checks
#
# Model (see README.md): a tile is (destination channel, part-1 column range J); tiles are grouped by the
# part-1 row block (sector s1, multiplet l1) so every rank stores only rows J of the part-1 segment-operator
# blocks it touches and full part-2 blocks.  A rank owns the Krylov/eigenvector rows of its tiles.
# For diagonal blocks with segment exchange only representative channels are owned/computed (X-symmetric y).
# Only colptr/rowid of the segment operators enter BuildCompOperator, so a skeleton operator (sector
# connectivity, no element matrices) gives exactly the production mat9j / wklist; block sizes come from ptr_st.
include(get(ENV, "TCC_SRC", joinpath(@__DIR__, "..", ".agent-worktrees", "Tcc_v021", "Tcc_v0.0.1", "src", "Tcc.jl")))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, Serialization, LinearAlgebra, Printf, Random
const SO3 = FuzzifiED.SO3lver
FuzzifiED.SilentStd = true
const XNODE_VERSION = "xnode-0.0.1"

light(sp) = SO3.SegSpace{Float64}(sp.sec, sp.sec_modul, sp.l_rng, sp.l_lookup, sp.ptr_st,
                                  FuzzifiED.Basis[], FuzzifiED.Basis[], Matrix{Float64}[], Matrix{Float64}[])
lbsize(sp, sec, il) = sp.ptr_st[sec][il+1] - sp.ptr_st[sec][il]

# ---------------------------------------------------------------- skeleton spaces
function cmd_skeleton(N::Int, src::String, outf::String)
    t0 = time(); sk = Any[]
    if src == "build"
        for s in build_segment_spaces(N); push!(sk, light(s)); end
    elseif isdir(joinpath(src, "space_0"))
        for s in 0:2
            x = Tcc._checked_load(joinpath(src, "space_$s")).space
            push!(sk, light(x)); x = nothing; GC.gc(true)
            @printf("XN\tskeleton\tspace_%d\t%.1f s\n", s, time() - t0); flush(stdout)
        end
    else
        sp = Tcc.load_segment_spaces(src).spaces
        for s in sp; push!(sk, light(s)); end
        sp = nothing; GC.gc(true)
    end
    serialize(outf, (N=N, src=src, version=XNODE_VERSION, spaces=sk))
    @printf("XN\tskeleton_done\tN=%d\t%.1f s\t%s\n", N, time() - t0, outf)
end

# ---------------------------------------------------------------- skeleton segment operators
struct OpRef
    key::Tuple
    op::SegOperator{Float64}
    ei::Vector{Int}      # element -> final sector
    ej::Vector{Int}      # element -> initial sector
    s::Int               # space index (spd == spf in H / C2)
    ll::Int
end

function skel_segop(sp, ll::Int, secop::Vector{Int}, key, s)
    colptr = zeros(Int, size(sp.sec, 2) + 1); colptr[1] = 1
    rowid = Int[]; ei = Int[]; ej = Int[]; idx = 0
    for j in axes(sp.sec, 2)
        for i in axes(sp.sec, 2)
            SO3.EquivSec(sp.sec[:, j] .+ secop, sp.sec[:, i], sp.sec_modul) || continue
            idx += 1; push!(rowid, i); push!(ei, i); push!(ej, j)
        end
        colptr[j+1] = idx + 1
    end
    OpRef(key, SegOperator{Float64}(colptr, rowid, Matrix{Matrix{Float64}}[]), ei, ej, s, ll)
end

"""Bytes of every reduced block the builders allocate (triangle rule), i.e. the stored operator."""
function opbytes(r::OpRef, sp)
    b = 0
    for e in eachindex(r.ei)
        i = r.ei[e]; j = r.ej[e]
        for jl in eachindex(sp.l_rng[j]), il in eachindex(sp.l_rng[i])
            ld = sp.l_rng[j][jl]; lf = sp.l_rng[i][il]
            (r.ll < abs(ld - lf) || r.ll > ld + lf) && continue
            b += 8 * lbsize(sp, i, il) * lbsize(sp, j, jl)
        end
    end
    b
end

function skel_ops!(cache, akeys, spaces, sidx, cpd, tag)
    nd = length(cpd)
    sg = Matrix{SegOperator}(undef, 2, nd); refs = Matrix{OpRef}(undef, 2, nd)
    for (d, c) in enumerate(cpd), p in 1:2
        ll = c.ch[1, p]; secop = Vector{Int}(c.sec[:, p])
        ak = get!(() -> Tcc.amd_key_normalised(c.amd[p], ll)[1], akeys, (tag, d, p))
        s = sidx[p]; key = (s, ak, ll, secop)
        r = get!(() -> skel_segop(spaces[s+1], ll, secop, key, s), cache, key)
        sg[p, d] = r.op; refs[p, d] = r
    end
    sg, refs
end

# ---------------------------------------------------------------- channels, cost, exchange partners
struct Chan
    isec::Int; ich::Int; off::Int; m1::Int; m2::Int; s1::Int; il1::Int; s2::Int; il2::Int
end

function channels(cp)
    out = Chan[]
    for isec in axes(cp.idsec, 2), ich in eachindex(cp.chs[isec])
        m1 = Tcc._dims_part(cp, isec, ich, 1); m2 = Tcc._dims_part(cp, isec, ich, 2)
        s1 = cp.idsec[1, isec]; s2 = cp.idsec[2, isec]
        il1 = cp.sgsp[1].l_lookup[s1][cp.chs[isec][ich][1, 1]]
        il2 = cp.sgsp[2].l_lookup[s2][cp.chs[isec][ich][1, 2]]
        push!(out, Chan(isec, ich, cp.ptr_st[isec][ich], m1, m2, s1, il1, s2, il2))
    end
    out
end

function incoming(op)
    nsec = size(op.cpspf.idsec, 2)
    inc = [Int[] for _ in 1:nsec]
    for (iw, (_, d, e)) in enumerate(op.wklist); push!(inc[op.rowid[d][e]], iw); end
    inc
end

const TINY = sqrt(eps(Float64))

"""Per-channel cost exactly as Tcc.matvec_plan (n2*n1*m1 + m2*n2*m1 per nonzero 9j entry)."""
function chan_costs(op, chs, inc)
    dsp = op.cpspd
    [begin
         c = 0.0
         for iw in inc[ch.isec]
             jsec, d, e = op.wklist[iw]; m9 = op.mat9j[d][e]
             for jch in eachindex(dsp.chs[jsec])
                 abs(m9[ch.ich, jch]) < TINY && continue
                 n1 = Tcc._dims_part(dsp, jsec, jch, 1); n2 = Tcc._dims_part(dsp, jsec, jch, 2)
                 c += n2 * n1 * ch.m1 + ch.m2 * n2 * ch.m1
             end
         end
         c
     end for ch in chs]
end

"""Channel-level partner under PermFirstSecondSegs (same pairing rule as FuzzifiED)."""
function chan_partner(cp, chs)
    idx = Dict((c.isec, c.ich) => k for (k, c) in enumerate(chs))
    part = zeros(Int, length(chs))
    for (k, c) in enumerate(chs)
        part[k] != 0 && continue
        jsec = findfirst(j -> cp.idsec[:, c.isec] == [cp.idsec[2, j]; cp.idsec[1, j]; cp.idsec[3:end, j]], axes(cp.idsec, 2))
        jsec === nothing && error("no exchange partner sector")
        chi = cp.chs[c.isec][c.ich]
        for (jch, chj) in enumerate(cp.chs[jsec])
            (chi[1, 2] == chj[1, 1] && chi[1, 1] == chj[1, 2] && chi[2, 2] == chj[2, 2]) || continue
            q = idx[(jsec, jch)]
            part[q] != 0 && q != k && continue
            part[k] = q; part[q] = k; break
        end
        part[k] == 0 && error("no exchange partner channel")
    end
    part
end

# weight of a channel in the stored (reduced) vector: 1, 1/2 (self-partnered), 0 (image of a representative)
xweights(chs, part) = [part[k] == k ? 0.5 : (chs[k].off < chs[part[k]].off ? 1.0 : 0.0) for k in eachindex(chs)]

# ---------------------------------------------------------------- partition
struct Unit
    g::Tuple{Int,Int}; chans::Vector{Int}; j0::Int; j1::Int; cost::Float64; vec::Float64
end

function partition(chs, cost, wt, P::Int; alpha=0.25)
    groups = Dict{Tuple{Int,Int},Vector{Int}}()
    for (k, c) in enumerate(chs)
        (wt[k] == 0 || c.m1 == 0 || c.m2 == 0) && continue
        push!(get!(groups, (c.s1, c.il1), Int[]), k)
    end
    Ctot = sum(cost[k] for v in values(groups) for k in v; init=0.0)
    Vtot = sum(wt[k] * chs[k].m1 * chs[k].m2 for v in values(groups) for k in v; init=0.0)
    T = max(Ctot / P, 1.0); units = Unit[]
    for (g, cs) in groups
        Cg = sum(cost[cs]); m1 = chs[cs[1]].m1
        all(chs[k].m1 == m1 for k in cs) || error("group $g with different m1")
        s = P == 1 ? 1 : clamp(ceil(Int, Cg / (alpha * T)), 1, m1); step = cld(m1, s)
        for j0 in 1:step:m1
            j1 = min(j0 + step - 1, m1); w = j1 - j0 + 1
            push!(units, Unit(g, cs, j0, j1, Cg * w / m1, sum(wt[k] * chs[k].m2 * w for k in cs)))
        end
    end
    # LPT on the mean of the normalised cost and vector shares
    score(u) = 0.5 * (u.cost / max(Ctot, 1) + u.vec / max(Vtot, 1))
    sort!(units; by=u -> -score(u))
    load = zeros(P); own = [Unit[] for _ in 1:P]
    for u in units
        r = argmin(load); push!(own[r], u); load[r] += score(u)
    end
    own
end

# ---------------------------------------------------------------- per-rank requirements
mutable struct Need
    full::Bool
    rows::Vector{UnitRange{Int}}
end
addrows!(n::Need, J) = (n.full || push!(n.rows, J); n)

function rank_needs!(need::Dict{Any,Need}, src::Set{Tuple{Int,Int}}, op, refs, chs, units, inc; record_src=true)
    dsp = op.cpspd
    for u in units, k in u.chans
        ch = chs[k]; J = u.j0:u.j1
        for iw in inc[ch.isec]
            jsec, d, e = op.wklist[iw]; m9 = op.mat9j[d][e]
            r1 = refs[1, d]; r2 = refs[2, d]
            e1 = op.idel[d][1, e]; e2 = op.idel[d][2, e]
            for jch in eachindex(dsp.chs[jsec])
                abs(m9[ch.ich, jch]) < TINY && continue
                jl1 = dsp.sgsp[1].l_lookup[dsp.idsec[1, jsec]][dsp.chs[jsec][jch][1, 1]]
                jl2 = dsp.sgsp[2].l_lookup[dsp.idsec[2, jsec]][dsp.chs[jsec][jch][1, 2]]
                b1 = (r1.key, r1.ei[e1], ch.il1, r1.ej[e1], jl1)
                b2 = (r2.key, r2.ei[e2], ch.il2, r2.ej[e2], jl2)
                addrows!(get!(() -> Need(false, UnitRange{Int}[]), need, b1), J)
                n2 = get!(() -> Need(true, UnitRange{Int}[]), need, b2); n2.full = true
                record_src && push!(src, (jsec, jch))
            end
        end
    end
    need
end

function rowcount(n::Need, nrow::Int)
    n.full && return nrow
    isempty(n.rows) && return 0
    rs = sort(n.rows; by=first); cnt = 0; cur = rs[1]
    for r in rs[2:end]
        if first(r) <= last(cur) + 1
            cur = first(cur):max(last(cur), last(r))
        else
            cnt += length(cur); cur = r
        end
    end
    cnt + length(cur)
end

function need_bytes(need, spaces)
    b = 0
    for (k, n) in need
        key, i, il, j, jl = k; sp = spaces[key[1]+1]
        b += 8 * rowcount(n, lbsize(sp, i, il)) * lbsize(sp, j, jl)
    end
    b
end

src_bytes(src, cp) = 8 * sum(Tcc._dims_part(cp, j, c, 1) * Tcc._dims_part(cp, j, c, 2) for (j, c) in src; init=0)

# ---------------------------------------------------------------- plan
blockname(a, b, L) = "s$(a)_s$(b)_L$(L)"
GB(x) = x / 2^30

function cmd_plan(skelf, outdir; Ps=[1, 2, 4, 6, 8], blocks="all", lmax=4, alpha=0.25, useX=true, budget=170.0)
    sk = deserialize(skelf); N = sk.N; spaces = sk.spaces
    mkpath(outdir)
    tpl = hamiltonian_template(N)
    cache = Dict{Any,OpRef}(); akeys = Dict{Any,String}()
    want = blocks == "all" ? [(a, b, L) for a in 0:2 for b in a:2 for L in 0:lmax] :
           [Tuple(parse.(Int, m.captures)) for m in match.(r"^s(\d)_s(\d)_L(\d+)$", split(blocks, ","))]
    nth = Threads.nthreads()
    rk = open(joinpath(outdir, "ranks.tsv"), "w"); sm = open(joinpath(outdir, "summary.tsv"), "w")
    println(rk, join(["block", "D", "Dstore", "P", "rank", "units", "cost_share", "vec_elems", "vec_GB", "opsH_C2_GB",
                      "xneed_GB", "allgather_in_GB", "fixed_GB", "krylov_GB_per100"], "\t"))
    println(sm, join(["block", "D", "Dstore", "exchange", "P", "cost_imbalance", "vec_imbalance", "ops_P1_GB", "ops_rank_max_GB",
                      "ops_replication", "xneed_max_GB", "allgather_in_max_GB", "fixed_max_GB", "krylov_GB_per100_max",
                      "rank_GB_k100", "rank_GB_k225", "rank_GB_k450", "seconds"], "\t"))
    for (a, b, L) in want
        t0 = time(); name = blockname(a, b, L)
        cp = BuildCompSpace([spaces[a+1], spaces[b+1]], [2N, 0, 0], 2L); D = cp.dim
        D == 0 && continue
        sgH, refH = skel_ops!(cache, akeys, spaces, [a, b], tpl.template, :H)
        sgC, refC = skel_ops!(cache, akeys, spaces, [a, b], tpl.c2, :C2)
        H = BuildCompOperator(cp, tpl.template, sgH; num_th=nth)
        C = BuildCompOperator(cp, tpl.c2, sgC; num_th=nth)
        chs = channels(cp); incH = incoming(H); incC = incoming(C)
        cost = chan_costs(H, chs, incH)
        X = useX && a == b
        wt = X ? xweights(chs, chan_partner(cp, chs)) : ones(length(chs))
        Dst = sum(wt[k] * chs[k].m1 * chs[k].m2 for k in eachindex(chs))
        Ctot = sum(cost[k] for k in eachindex(chs) if wt[k] > 0)
        @printf("XN\tblock\t%s\tD=%d\tDstore=%.0f\tX=%s\tchannels=%d\tasm %.1f s\n", name, D, Dst, X, length(chs), time() - t0); flush(stdout)
        ops1 = 0.0
        for P in Ps
            t1 = time()
            own = partition(chs, cost, wt, P; alpha)
            rows = NamedTuple[]
            for r in 1:P
                need = Dict{Any,Need}(); src = Set{Tuple{Int,Int}}()
                rank_needs!(need, src, H, refH, chs, own[r], incH)
                rank_needs!(need, src, C, refC, chs, own[r], incC; record_src=false)
                ob = need_bytes(need, spaces); xb = src_bytes(src, cp)
                vec = sum(u.vec for u in own[r]; init=0.0); cs = sum(u.cost for u in own[r]; init=0.0) / max(Ctot, 1)
                agin = P == 1 ? 0.0 : 8 * (Dst - vec)
                fixed = ob + 8 * D + 8 * Dst + 3 * 8 * vec       # ops + full x + gathered stored x + y/work
                kry = 100 * 8 * vec
                push!(rows, (r=r, n=length(own[r]), cs=cs, vec=vec, ob=ob, xb=xb, agin=agin, fixed=fixed, kry=kry))
                println(rk, join([name, D, round(Int, Dst), P, r, length(own[r]), @sprintf("%.4f", cs), round(Int, vec),
                                  @sprintf("%.3f", GB(8vec)), @sprintf("%.3f", GB(ob)), @sprintf("%.3f", GB(xb)),
                                  @sprintf("%.3f", GB(agin)), @sprintf("%.3f", GB(fixed)), @sprintf("%.3f", GB(kry))], "\t"))
            end
            P == 1 && (ops1 = rows[1].ob)
            mx(f) = maximum(f, rows); mean(f) = sum(f, rows) / P
            rank_GB(k) = GB(maximum(x -> x.fixed + k / 100 * x.kry, rows))
            println(sm, join([name, D, round(Int, Dst), X, P,
                              @sprintf("%.3f", mx(x -> x.cs) / mean(x -> x.cs)), @sprintf("%.3f", mx(x -> x.vec) / mean(x -> x.vec)),
                              @sprintf("%.2f", GB(ops1)), @sprintf("%.2f", GB(mx(x -> x.ob))),
                              @sprintf("%.3f", sum(x -> x.ob, rows) / max(ops1, 1)),
                              @sprintf("%.2f", GB(mx(x -> x.xb))), @sprintf("%.2f", GB(mx(x -> x.agin))),
                              @sprintf("%.2f", GB(mx(x -> x.fixed))), @sprintf("%.2f", GB(mx(x -> x.kry))),
                              @sprintf("%.1f", rank_GB(100)), @sprintf("%.1f", rank_GB(225)), @sprintf("%.1f", rank_GB(450)),
                              @sprintf("%.1f", time() - t1)], "\t"))
            flush(rk); flush(sm)
            @printf("XN\tplan\t%s\tP=%d\tcost_imb=%.3f\tops_max=%.1f GB\trank(k225)=%.1f GB\t%.1f s\n", name, P,
                    mx(x -> x.cs) / mean(x -> x.cs), GB(mx(x -> x.ob)), rank_GB(225), time() - t1); flush(stdout)
        end
        H = nothing; C = nothing; GC.gc(false)
    end
    # whole-library totals (every operator the production library would hold for these blocks)
    tot = sum(opbytes(r, spaces[r.s+1]) for r in values(cache); init=0)
    open(joinpath(outdir, "library.tsv"), "w") do io
        println(io, "key_space\tll\tsecop\tbytes_GB")
        for r in sort(collect(values(cache)); by=r -> -opbytes(r, spaces[r.s+1]))
            println(io, r.s, "\t", r.ll, "\t", join(r.key[4], ","), "\t", @sprintf("%.3f", GB(opbytes(r, spaces[r.s+1]))))
        end
    end
    @printf("XN\tplan_done\tN=%d\tlibrary_ops=%d\tlibrary_GB=%.2f\n", N, length(cache), GB(tot))
    close(rk); close(sm)
end

# ---------------------------------------------------------------- validation against real operators
function cmd_validate(N::Int, g::Float64; Ps=[2, 3], Ls=[0, 1, 2])
    nth = Threads.nthreads(); FuzzifiED.NumThreads = nth
    sp = build_segment_spaces(N); sk = [light(s) for s in sp]
    tpl = hamiltonian_template(N); lib = SegLibrary(builder=:tiled, tile_width=64, workers=nth, opmat_threads=8)
    cache = Dict{Any,OpRef}(); akeys = Dict{Any,String}(); worst = 0.0; ok = true
    for a in 0:2, b in a:2, L in Ls
        ss = [sp[a+1], sp[b+1]]; cp = BuildCompSpace(ss, [2N, 0, 0], 2L); cp.dim == 0 && continue
        sH, fH = segops_shared!(lib, ss, tpl.template)
        H = absorb!(set_g!(BuildCompOperator(cp, tpl.template, sH; num_th=nth), tpl, g), fH)
        cps = BuildCompSpace([sk[a+1], sk[b+1]], [2N, 0, 0], 2L)
        sgH, refH = skel_ops!(cache, akeys, sk, [a, b], tpl.template, :H)
        Hs = BuildCompOperator(cps, tpl.template, sgH; num_th=nth)
        same = cps.dim == cp.dim && H.rowid == Hs.rowid && H.idel == Hs.idel && H.mat9j == Hs.mat9j && H.wklist == Hs.wklist
        chs = channels(cps); inc = incoming(Hs); cost = chan_costs(Hs, chs, inc)
        plan0 = matvec_plan(H; workers=nth)
        ctot_plan = sum(t.cost for t in plan0.tasks)
        X = a == b
        part = X ? chan_partner(cps, chs) : collect(eachindex(chs))
        wt = X ? xweights(chs, part) : ones(length(chs))
        D = cp.dim
        if X
            perm, sgn = exchange_map(cp)
        end
        for P in Ps
            own = partition(chs, cost, wt, P)
            for sigma in (X ? (1, -1) : (1,))
                if X
                    xs = ExchangeSector(perm, sgn, sigma)
                    r = randn(MersenneTwister(7), length(xs)); x = zeros(D); sector_expand!(x, xs, r)
                else
                    x = randn(MersenneTwister(7), D)
                end
                yref = *(H, x; num_th=nth)
                y = zeros(D)
                for rr in 1:P
                    tasks = Tcc._MVTask[]
                    for u in own[rr], k in u.chans
                        push!(tasks, Tcc._MVTask(chs[k].isec, chs[k].ich, u.j0, u.j1, u.cost))
                    end
                    pl = Tcc.MatvecPlan(tasks, plan0.incoming_ptr, plan0.incoming_wk, plan0.maxscr, 0.0)
                    y .+= tcc_mul!(zeros(D), H, x, pl; workers=nth)      # disjoint outputs
                end
                if X
                    rref = sector_reduce!(zeros(length(xs)), xs, yref)
                    rd = [xs.second[k] == 0 ? y[xs.first[k]] : sqrt(2) * y[xs.first[k]] for k in eachindex(xs.first)]
                    err = norm(rd - rref) / norm(rref)
                else
                    err = norm(y - yref) / norm(yref)
                end
                worst = max(worst, err); ok &= same && err < 1e-13
                @printf("XN\tvalidate\t%s\tD=%d\tP=%d\tsigma=%d\tstructure_identical=%s\tcost_plan=%.6e\tcost_skel=%.6e\trel_err=%.2e\n",
                        blockname(a, b, L), D, P, sigma, same, ctot_plan, sum(cost), err)
            end
        end
    end
    lib_real = sum(values(lib.bytes); init=0); lib_skel = sum(opbytes(r, sk[r.s+1]) for r in values(cache); init=0)
    @printf("XN\tvalidate_bytes\tH_library_real=%.4f GB\tskeleton_H=%.4f GB\tratio=%.4f\n", GB(lib_real), GB(lib_skel), lib_real / max(lib_skel, 1))
    @printf("XN\tvalidate_done\tN=%d\tworst_rel_err=%.2e\t%s\n", N, worst, ok ? "PASS" : "FAIL")
end

# ---------------------------------------------------------------- main
kv(args) = Dict(split(a, "=", limit=2)[1] => split(a, "=", limit=2)[2] for a in args if occursin('=', a))
let cmd = ARGS[1]
    println("XN\tstart\t", XNODE_VERSION, "\t", cmd, "\tthreads=", Threads.nthreads(), "\tTcc ", TCC_VERSION); flush(stdout)
    if cmd == "skeleton"
        cmd_skeleton(parse(Int, ARGS[2]), ARGS[3], ARGS[4])
    elseif cmd == "plan"
        o = kv(ARGS[4:end])
        cmd_plan(ARGS[2], ARGS[3]; Ps=parse.(Int, split(get(o, "P", "1,2,4,6,8"), ",")), blocks=get(o, "blocks", "all"),
                 lmax=parse(Int, get(o, "lmax", "4")), alpha=parse(Float64, get(o, "alpha", "0.25")),
                 useX=get(o, "exchange", "1") == "1", budget=parse(Float64, get(o, "budget", "170")))
    elseif cmd == "validate"
        o = kv(ARGS[4:end])
        cmd_validate(parse(Int, ARGS[2]), parse(Float64, ARGS[3]); Ps=parse.(Int, split(get(o, "P", "2,3"), ",")),
                     Ls=parse.(Int, split(get(o, "L", "0,1,2"), ",")))
    else
        error("unknown command $cmd")
    end
end
