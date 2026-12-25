# B3: H*psi scaling with action worker count on one block (no eigensolve).
# usage: julia --threads=256 b3_matvec.jl N segckpt g sA sB L workers(csv) out
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Random, TOML
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); src = ARGS[2]; g = parse(Float64, ARGS[3]); a = parse(Int, ARGS[4]); b = parse(Int, ARGS[5])
L = parse(Int, ARGS[6]); W = parse.(Int, split(ARGS[7], ',')); out = ARGS[8]
mkpath(out); st = Stage(joinpath(out, "stages.tsv"))
if get(ENV, "TCC_INTERLEAVE", "0") == "1"; r = interleave_memory!(); println("INTERLEAVE ", unique(r)); end
FuzzifiED.NumThreads = 8; BLAS.set_num_threads(16)
spaces = stage!(st, "segment_load") do; load_segment_spaces(src).spaces; end
tpl = hamiltonian_template(N)
lib = SegLibrary(builder=:tiled, tile_width=64, workers=min(64, Threads.nthreads()), opmat_threads=8)
ss = [spaces[a+1], spaces[b+1]]
sH = stage!(st, "seg_H") do; segops!(lib, ss, tpl.template); end
cp = BuildCompSpace(ss, [2N, 0, 0], 2L); D = cp.dim
H = stage!(st, "asm_H"; detail="D=$D") do; set_g!(BuildCompOperator(cp, tpl.template, sH; num_th=64), tpl, g); end
BLAS.set_num_threads(1)
x = normalize(randn(MersenneTwister(5), D))
ref = nothing; res = Dict{String,Any}("N"=>N, "D"=>D, "block"=>"$a$b L$L")
for rep in 1:2, w in (rep == 1 ? W : reverse(W))
    y = stage!(st, "act_w$(w)_r$rep"; detail="D=$D") do; *(H, x; num_th=w); end
    global ref = ref === nothing ? y : ref
    res["relerr_w$(w)_r$rep"] = norm(y - ref) / norm(ref)
end
# column-split balanced kernel
plan1 = matvec_plan(H; workers=1, granularity=1)   # one task per destination channel (= original granularity)
res["channel_tasks"] = length(plan1.tasks); res["max_channel_share"] = plan1.max_task_share
y = similar(x)
for w in W
    plan = stage!(st, "plan_w$w") do; matvec_plan(H; workers=w, granularity=4); end
    res["tasks_w$w"] = length(plan.tasks); res["max_task_share_w$w"] = plan.max_task_share
    for rep in 1:2
        stage!(st, "tcc_w$(w)_r$rep"; detail="D=$D") do; tcc_mul!(y, H, x, plan; workers=w); end
    end
    res["tcc_relerr_w$w"] = norm(y - ref) / norm(ref)
end
open(io -> TOML.print(io, res; sorted=true), joinpath(out, "summary.toml"), "w"); println(res)
