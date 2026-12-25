# B19: where does the column-split kernel (tcc_mul_block!) overtake FuzzifiED's single-vector action?
# Times both per vector on blocks of increasing dimension D (sets act_block!'s NATIVE_DIM_MAX).
#   julia --threads=T b19_crossover.jl N segckpt|build|build_ph g "D1,D2,..." out.tsv [b]
# For each target dimension the block (sA,sB,L) with the nearest D is used ("max" = largest block).
include(get(ENV, "TCC_SRC", joinpath(@__DIR__, "..", "src", "Tcc.jl")))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Random, Statistics
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); src = ARGS[2]; g = parse(Float64, ARGS[3]); want = split(ARGS[4], ","); outf = ARGS[5]
bw = length(ARGS) >= 6 ? parse(Int, ARGS[6]) : 8
T = Threads.nthreads(); FuzzifiED.NumThreads = 8
io = open(outf, "a")
rec(fields...) = (l = join(string.(fields), "\t"); println(io, l); flush(io); println("B19\t", l); flush(stdout))
t0 = time()
sp = src == "build" ? build_segment_spaces(N) : src == "build_ph" ? build_segment_spaces(N; ph=true) : load_segment_spaces(src).spaces
rec("segments", N, src, "s", time() - t0)
tpl = hamiltonian_template(N)
dims = Dict((a, b, L) => BuildCompSpace([sp[a+1], sp[b+1]], [2N, 0, 0], 2L).dim for a in 0:2 for b in a:2 for L in 0:2)
rec("dims", join(["s$(k[1])$(k[2])L$(k[3])=$(v)" for (k, v) in sort(collect(dims); by=last)], " "))
pick(w) = w == "max" ? argmax(dims) : argmin(k -> abs(log(dims[k] / parse(Float64, w))), collect(keys(dims)))
blocks = unique(pick.(want))
for (a, b, L) in blocks
    lib = SegLibrary(builder=:tiled, tile_width=64, workers=T, opmat_threads=8)
    ss = [sp[a+1], sp[b+1]]; BLAS.set_num_threads(16)
    sH, fH = segops_shared!(lib, ss, tpl.template); cp = BuildCompSpace(ss, [2N, 0, 0], 2L); D = cp.dim
    H = absorb!(set_g!(BuildCompOperator(cp, tpl.template, sH; num_th=T), tpl, g), fH)
    BLAS.set_num_threads(16)                         # as in the solver; tcc_mul_block! sets 1 itself
    X = randn(MersenneTwister(1), D, bw); x = X[:, 1]
    y1 = *(H, x; num_th=T)
    tn = median([@elapsed(*(H, x; num_th=T)) for _ in 1:(D > 5_000_000 ? 3 : 5)])
    plan = matvec_plan(H; workers=T, granularity=4); Y = zeros(D, bw)
    tcc_mul_block!(Y, H, X, plan; workers=T); err = norm(Y[:, 1] - y1) / norm(y1)
    tb = median([@elapsed(tcc_mul_block!(Y, H, X, plan; workers=T)) for _ in 1:(D > 5_000_000 ? 2 : 3)])
    rec("block", "s$(a)$(b)L$L", "D", D, "threads", T, "native_s_per_vec", tn, "tccblock_s_per_vec", tb / bw, "b", bw,
        "native_over_tcc", tn / (tb / bw), "relerr", err)
    H = nothing; lib = nothing; sH = nothing; fH = nothing; GC.gc()
end
rec("done"); close(io)
