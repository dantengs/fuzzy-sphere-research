# B6: KK generator operators built from the library, applied to b source vectors:
# original per-vector action vs block kernel.  usage: julia b6_kkblock.jl N segckpt sA sB Li Lf b workers out
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Random, TOML
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); src = ARGS[2]; a = parse(Int, ARGS[3]); bb = parse(Int, ARGS[4])
Li = parse(Int, ARGS[5]); Lf = parse(Int, ARGS[6]); nb = parse(Int, ARGS[7]); W = parse(Int, ARGS[8]); out = ARGS[9]
mkpath(out); st = Stage(joinpath(out, "stages.tsv"))
FuzzifiED.NumThreads = 8; BLAS.set_num_threads(16)
spaces = stage!(st, "segment_load") do; load_segment_spaces(src).spaces; end
ss = [spaces[a+1], spaces[bb+1]]
c = stage!(st, "kk_terms") do; Tcc.ZhouGenerator.generator_candidates(N); end
terms = [c.density_squared, c.symplectic_pair_squared]
lib = SegLibrary(builder=:tiled, tile_width=64, workers=min(64, Threads.nthreads()), opmat_threads=8)
ref_sg = [stage!(st, "ref_SG_$i") do; BuildSegOperators(ss, terms[i]; num_th=8); end for i in 1:2]
new_sg = [stage!(st, "lib_SG_$i") do; segops!(lib, ss, terms[i]); end for i in 1:2]
sdiff = maximum(segop_difference(r[k], n[k]).worst for (r, n) in zip(ref_sg, new_sg) for k in eachindex(r))
sp = BuildCompSpace(ss, [2N, 0, 0], 2Li); tp = BuildCompSpace(ss, [2N, 0, 0], 2Lf)
ops = [stage!(st, "asm_$i"; detail="Ds=$(sp.dim) Dt=$(tp.dim)") do; BuildCompOperator(sp, tp, terms[i], new_sg[i], 2; num_th=W); end for i in 1:2]
BLAS.set_num_threads(1)
X = randn(MersenneTwister(3), sp.dim, nb); foreach(normalize!, eachcol(X))
res = Dict{String,Any}("N"=>N, "pair"=>"$a$bb", "Li"=>Li, "Lf"=>Lf, "b"=>nb, "workers"=>W, "Ds"=>sp.dim, "Dt"=>tp.dim, "segop_maxdiff"=>sdiff)
for (i, op) in enumerate(ops)
    Yref = stage!(st, "pervector_op$i"; detail="b=$nb") do; reduce(hcat, [*(op, X[:, k]; num_th=W) for k in 1:nb]); end
    plan = matvec_plan(op; workers=W, granularity=1)
    Y = similar(Yref)
    for rep in 1:2
        stage!(st, "block_op$(i)_r$rep"; detail="b=$nb") do; tcc_mul_block!(Y, op, X, plan; workers=W); end
    end
    res["relerr_op$i"] = norm(Y - Yref) / norm(Yref)
end
open(io -> TOML.print(io, res; sorted=true), joinpath(out, "summary.toml"), "w"); println(res)
