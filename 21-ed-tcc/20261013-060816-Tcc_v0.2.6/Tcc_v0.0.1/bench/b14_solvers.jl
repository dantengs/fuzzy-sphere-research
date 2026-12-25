# B14: where do the cores go in window solves, and what do block actions / CGS2 / block Lanczos /
# concurrent blocks buy?  (Tcc v0.1.16 research benchmark; nothing here changes production code.)
#
#   julia --threads=T b14_solvers.jl N segment_checkpoint g "a,b,L,k;a,b,L,k;..." "a,b,L,k;..." out.tsv
#
# arg 4: blocks for the solver comparison (each: matvec scaling, Lanczos MGS2 (current), Lanczos CGS2,
#        BlockLanczos with a block action);  arg 5: blocks for the concurrency test (serial with all
#        threads vs all blocks at once, threads split evenly).  Every line of out.tsv is one measurement.
include(get(ENV, "TCC_SRC", joinpath(@__DIR__, "..", "src", "Tcc.jl")))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Random, Printf, Statistics
import KrylovKit
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); seg = ARGS[2]; g = parse(Float64, ARGS[3])
parseblocks(s) = isempty(s) ? NTuple{4,Int}[] : [Tuple(parse.(Int, split(x, ","))) for x in split(s, ";")]
B1 = parseblocks(ARGS[4]); B2 = parseblocks(ARGS[5]); outf = ARGS[6]
T = Threads.nthreads(); FuzzifiED.NumThreads = 8
io = open(outf, "a")
rec(fields...) = (l = join(string.(fields), "\t"); println(io, l); flush(io); println("B14\t", l); flush(stdout))
cpu() = Tcc.cpu_seconds()

sp = load_segment_spaces(seg).spaces
tpl = hamiltonian_template(N)
lib = SegLibrary(builder=:tiled, tile_width=64, workers=T, opmat_threads=8)
function hamiltonian(a, b, L)
    ss = [sp[a+1], sp[b+1]]; BLAS.set_num_threads(16)
    sH, fH = segops_shared!(lib, ss, tpl.template)
    cp = BuildCompSpace(ss, [2N, 0, 0], 2L)
    absorb!(set_g!(BuildCompOperator(cp, tpl.template, sH; num_th=T), tpl, g), fH), cp.dim
end

# block action wrapper for KrylovKit.BlockLanczos
struct BlockOp{H}
    H::H
    plan::Any
    act::Int
end
(op::BlockOp)(v::AbstractVector) = *(op.H, Vector{Float64}(v); num_th=op.act)
function KrylovKit.apply(op::BlockOp, b::KrylovKit.Block)
    X = reduce(hcat, b.vec); Y = zeros(size(X))
    tcc_mul_block!(Y, op.H, X, op.plan; workers=op.act)
    KrylovKit.Block([Y[:, j] for j in axes(Y, 2)])
end

function timed(f)
    GC.gc(); c0 = cpu(); t0 = time(); r = f(); w = time() - t0; (r, w, (cpu() - c0) / w)
end
maxres(H, E, V, act; n=8) = maximum(norm(*(H, V[i]; num_th=act) - E[i] * V[i]) for i in round.(Int, range(1, length(E); length=min(n, length(E)))))

KrylovKit.set_num_threads(T)
for (a, b, L, k) in B1
    H, D = hamiltonian(a, b, L); key = "s$(a)_s$(b)_L$L"
    rec("block", key, "D", D, "k", k)
    # 1. action: single vector (FuzzifiED channel-owned) and block action (Tcc column split)
    BLAS.set_num_threads(1)
    x = randn(MersenneTwister(1), D); *(H, x; num_th=T)
    t1 = median([@elapsed(*(H, x; num_th=T)) for _ in 1:5]); rec("matvec", key, "m", 1, "s_per_vec", t1, "kernel", "fuzzified")
    pl = matvec_plan(H; workers=T)
    for m in (1, 4, 8, 16, 32)
        X = randn(MersenneTwister(2), D, m); Y = zeros(D, m); tcc_mul_block!(Y, H, X, pl; workers=T)
        tm = median([@elapsed(tcc_mul_block!(Y, H, X, pl; workers=T)) for _ in 1:3])
        rec("matvec", key, "m", m, "s_per_vec", tm / m, "kernel", "tcc_block")
    end
    # 2./3. Lanczos with the two orthogonalisers (same start vector, same Krylov dimension)
    BLAS.set_num_threads(16)
    kd = Tcc.krylovdim(k); x0 = normalize(randn(MersenneTwister(7), D)); f = v -> *(H, v; num_th=T)
    Eref = nothing
    for (nm, orth) in (("MGS2", KrylovKit.ModifiedGramSchmidt2()), ("CGS2", KrylovKit.ClassicalGramSchmidt2()))
        alg = KrylovKit.Lanczos(krylovdim=min(D, kd), tol=1e-10, maxiter=500, verbosity=0, orth=orth)
        (E, V, info), w, busy = timed(() -> KrylovKit.eigsolve(f, x0, k, :SR, alg))
        E = Float64.(E[1:k]); V = V[1:k]
        Eref === nothing && (Eref = E)
        rec("lanczos", key, "orth", nm, "wall", w, "busy", busy, "numops", info.numops, "conv", info.converged,
            "matvec_share", info.numops * t1 / w, "maxdE_vs_MGS2", maximum(abs.(E - Eref)), "maxres", maxres(H, E, V, T))
        V = nothing; GC.gc()
    end
    # 4. block Lanczos with the block action (block sizes 8 and 16)
    for bs in (8, 16)
        op = BlockOp(H, pl, T)
        X0 = KrylovKit.Block([normalize(randn(MersenneTwister(100 + j), D)) for j in 1:bs])
        alg = KrylovKit.BlockLanczos(krylovdim=min(D, max(kd, k + 4bs)), tol=1e-10, maxiter=500, verbosity=0,
                                     orth=KrylovKit.ModifiedGramSchmidt2())     # the only one BlockLanczos supports
        r = try
            timed(() -> KrylovKit.eigsolve(op, X0, k, :SR, alg))
        catch err
            rec("blocklanczos", key, "bs", bs, "error", replace(sprint(showerror, err), r"\s+" => " ")[1:min(end, 200)]); nothing
        end
        r === nothing && continue
        (E, V, info), w, busy = r
        m = min(k, length(E)); E = Float64.(E[1:m])
        rec("blocklanczos", key, "bs", bs, "wall", w, "busy", busy, "numops", info.numops, "conv", info.converged,
            "maxdE_vs_MGS2", maximum(abs.(E - Eref[1:m])), "maxres", maxres(H, E, V[1:m], T))
        V = nothing; GC.gc()
    end
    H = nothing; GC.gc()
end

# 5. concurrency: the B2 blocks one after another with all threads, then all at once
if !isempty(B2)
    ops = [(hamiltonian(a, b, L)..., k, "s$(a)_s$(b)_L$L") for (a, b, L, k) in B2]
    function solve(H, D, k, act, orth)
        f = v -> *(H, v; num_th=act)
        alg = KrylovKit.Lanczos(krylovdim=min(D, Tcc.krylovdim(k)), tol=1e-10, maxiter=500, verbosity=0, orth=orth)
        Float64.(KrylovKit.eigsolve(f, normalize(randn(MersenneTwister(7), D)), k, :SR, alg)[1][1:k])
    end
    for (nm, orth) in (("MGS2", KrylovKit.ModifiedGramSchmidt2()), ("CGS2", KrylovKit.ClassicalGramSchmidt2()))
        BLAS.set_num_threads(16); KrylovKit.set_num_threads(T)
        Es, w, busy = timed(() -> [solve(H, D, k, T, orth) for (H, D, k, _) in ops])
        rec("concurrency", nm, "mode", "serial", "blocks", length(ops), "threads_each", T, "wall", w, "busy", busy)
        nb = length(ops); act = max(1, T ÷ nb)
        BLAS.set_num_threads(1); KrylovKit.set_num_threads(act)
        Ec, w2, busy2 = timed(() -> begin
            res = Vector{Any}(undef, nb)
            @sync for i in 1:nb
                Threads.@spawn (res[i] = solve(ops[i][1], ops[i][2], ops[i][3], act, orth))
            end
            res
        end)
        rec("concurrency", nm, "mode", "concurrent", "blocks", nb, "threads_each", act, "wall", w2, "busy", busy2,
            "speedup", w / w2, "maxdE", maximum(maximum(abs.(x - y)) for (x, y) in zip(Es, Ec)))
    end
end
rec("done")
close(io)
