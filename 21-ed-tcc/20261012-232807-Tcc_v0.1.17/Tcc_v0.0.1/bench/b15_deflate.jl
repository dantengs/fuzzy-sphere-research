# B15: cost of growing a window by deflation (targets: k 405 -> 608) versus a fresh solve.
#   julia --threads=T b15_deflate.jl N segment_checkpoint g a b L k0 k1 out.tsv
# (a) current lowest_deflated: g = Q f Q + sigma P with P applied three times per action
# (b) same operator, P(v) computed once (two projections per action), BLAS 16 and BLAS T
# (c) fresh lowest(k1)
include(get(ENV, "TCC_SRC", joinpath(@__DIR__, "..", "src", "Tcc.jl")))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Random, Printf
import KrylovKit
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); seg = ARGS[2]; g = parse(Float64, ARGS[3])
a, b, L, k0, k1 = parse.(Int, ARGS[4:8]); outf = ARGS[9]
T = Threads.nthreads(); FuzzifiED.NumThreads = 8
io = open(outf, "a")
rec(fields...) = (l = join(string.(fields), "\t"); println(io, l); flush(io); println("B15\t", l); flush(stdout))
sp = load_segment_spaces(seg).spaces; tpl = hamiltonian_template(N)
lib = SegLibrary(builder=:tiled, tile_width=64, workers=T, opmat_threads=8)
ss = [sp[a+1], sp[b+1]]; BLAS.set_num_threads(16)
sH, fH = segops_shared!(lib, ss, tpl.template); cp = BuildCompSpace(ss, [2N, 0, 0], 2L); D = cp.dim
H = absorb!(set_g!(BuildCompOperator(cp, tpl.template, sH; num_th=T), tpl, g), fH)
f = v -> *(H, v; num_th=T); key = "s$(a)_s$(b)_L$L"
timed(fn) = (GC.gc(); c0 = Tcc.cpu_seconds(); t0 = time(); r = fn(); w = time() - t0; (r, w, (Tcc.cpu_seconds() - c0) / w))
rec("block", key, "D", D, "k0", k0, "k1", k1)
(E0, V0l, i0), w0, b0 = timed(() -> Tcc.lowest(f, D, k0, 11; tol=1e-10))
rec("fresh", key, "k", k0, "wall", w0, "busy", b0, "numops", i0.numops)
V0 = reduce(hcat, V0l); V0l = nothing
x = randn(D); tP = @elapsed for _ in 1:5; V0 * (V0' * x); end
tf = @elapsed for _ in 1:5; f(x); end
rec("unit", key, "projection_s", tP / 5, "action_s", tf / 5, "m", size(V0, 2))

# (a) production lowest_deflated
(Ea, Va, ia), wa, ba = timed(() -> lowest_deflated(f, D, k1 - k0, V0, 13; tol=1e-10, Eref=E0))
rec("deflated_current", key, "wall", wa, "busy", ba, "numops", ia.numops)
Va = nothing; GC.gc()

# (b) one projection of v per action
function deflated_lean(f, n, k, V0, seed; tol=1e-10, Eref)
    sigma = 10 * maximum(abs, Eref; init=1.0) + 100
    buf = zeros(size(V0, 2))
    function gop(v)
        mul!(buf, transpose(V0), v); pv = V0 * buf
        w = v - pv; y = f(w)
        mul!(buf, transpose(V0), y); mul!(y, V0, buf, -1.0, 1.0)
        y .+= sigma .* pv; y
    end
    E, V, info = Tcc.lowest(gop, n, k, seed; tol)
    W = reduce(hcat, [v - V0 * (V0' * v) for v in V]); Qw = Matrix(qr(W).Q)[:, 1:size(W, 2)]
    Hs = Qw' * reduce(hcat, [f(Qw[:, j]) for j in axes(Qw, 2)]); F = eigen(Symmetric((Hs + Hs') / 2))
    Float64.(F.values), info
end
for nb in (16, T)
    BLAS.set_num_threads(nb)
    (Eb, ib), wb, bb = timed(() -> deflated_lean(f, D, k1 - k0, V0, 13; tol=1e-10, Eref=E0))
    rec("deflated_lean", key, "blas", nb, "wall", wb, "busy", bb, "numops", ib.numops, "maxdE_vs_current", maximum(abs.(Eb - Ea)))
end
BLAS.set_num_threads(16)
V0 = nothing; GC.gc()
# (c) fresh k1
(E1, V1, i1), w1, b1 = timed(() -> Tcc.lowest(f, D, k1, 11; tol=1e-10))
Eu = sort(vcat(E0, Ea))
rec("fresh", key, "k", k1, "wall", w1, "busy", b1, "numops", i1.numops, "maxdE_vs_deflated_union", maximum(abs.(E1 - Eu)))
rec("done")
close(io)
