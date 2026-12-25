# B17: what does splitting a block by a Z2 symmetry buy for a window solve?  Proxy for the
# particle-hole (spacetime parity) split, measured with the existing segment-exchange parity X of
# diagonal blocks: the same number of states solved (a) in the full block, (b) as two half-size
# sectors (k/2 each, reduced action).
#   julia --threads=T b17_symsplit.jl N segment_checkpoint g "a,L,k;a,L,k" out.tsv
include(get(ENV, "TCC_SRC", joinpath(@__DIR__, "..", "src", "Tcc.jl")))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Random, Printf
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); seg = ARGS[2]; g = parse(Float64, ARGS[3])
cases = [Tuple(parse.(Int, split(x, ","))) for x in split(ARGS[4], ";")]; outf = ARGS[5]
T = Threads.nthreads(); FuzzifiED.NumThreads = 8
io = open(outf, "a")
rec(fields...) = (l = join(string.(fields), "\t"); println(io, l); flush(io); println("B17\t", l); flush(stdout))
timed(fn) = (GC.gc(); c0 = Tcc.cpu_seconds(); t0 = time(); r = fn(); w = time() - t0; (r, w, (Tcc.cpu_seconds() - c0) / w))
sp = load_segment_spaces(seg).spaces; tpl = hamiltonian_template(N)
lib = SegLibrary(builder=:tiled, tile_width=64, workers=T, opmat_threads=8)
for (a, L, k) in cases
    ss = [sp[a+1], sp[a+1]]; BLAS.set_num_threads(16)
    sH, fH = segops_shared!(lib, ss, tpl.template); cp = BuildCompSpace(ss, [2N, 0, 0], 2L); D = cp.dim
    H = absorb!(set_g!(BuildCompOperator(cp, tpl.template, sH; num_th=T), tpl, g), fH)
    key = "s$(a)_s$(a)_L$L"
    perm, sgn = exchange_map(cp)
    secs = [(s, ExchangeSector(perm, sgn, s)) for s in (1, -1)]
    rec("block", key, "D", D, "dims", join([length(x) for (_, x) in secs], "/"), "k_total", k)
    f = v -> *(H, v; num_th=T)
    (Ef, _, inf), wf, bf = timed(() -> Tcc.lowest(f, D, k, 5; tol=1e-10))
    rec("full", key, "k", k, "wall", wf, "busy", bf, "numops", inf.numops)
    # the same k lowest states, split by sector: count how many of them each sector holds
    tot = 0.0; Es = Float64[]; nops = 0
    for (s, x) in secs
        fx = reduced_action(H, x; num_th=T)
        ks = k ÷ 2 + 16                                  # a little more than half (sector counts differ)
        (E, _, inf2), w, b = timed(() -> Tcc.lowest(fx, length(x), ks, 6 + s; tol=1e-10))
        rec("sector", key, "X", s, "dim", length(x), "k", ks, "wall", w, "busy", b, "numops", inf2.numops)
        tot += w; append!(Es, E); nops += inf2.numops
    end
    sort!(Es)
    rec("split_total", key, "wall", tot, "speedup_vs_full", wf / tot, "maxdE_lowest_k", maximum(abs.(Es[1:k] - Ef[1:k])))
    H = nothing; GC.gc()
end
rec("done"); close(io)
