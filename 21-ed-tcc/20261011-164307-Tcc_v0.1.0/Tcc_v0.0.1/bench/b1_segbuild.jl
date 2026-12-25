# B1: segment-operator construction A/B at production size (no eigensolve).
# usage: julia --threads=T b1_segbuild.jl N mode segckpt outdir g pairs Ls
#   mode = baseline | tcc ; segckpt = path to segment_spaces.ckpt or "fresh"
#   pairs like "00,01,02,11,12,22" ; Ls like "0,1,2"
# env: B1_NATIVE (8), B1_BLAS (16, baseline build BLAS), B1_ACTION (64), B1_TILE (64), B1_WORKERS (threads)
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Random, TOML, SHA
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); mode = ARGS[2]; src = ARGS[3]; out = ARGS[4]; g = parse(Float64, ARGS[5])
pairs = [(parse(Int, p[1]), parse(Int, p[2])) for p in split(ARGS[6], ',')]
Ls = ARGS[7] == "none" ? Int[] : parse.(Int, split(ARGS[7], ','))
native = parse(Int, get(ENV, "B1_NATIVE", "8")); blas = parse(Int, get(ENV, "B1_BLAS", "16"))
action = parse(Int, get(ENV, "B1_ACTION", "64")); tile = parse(Int, get(ENV, "B1_TILE", "64"))
workers = parse(Int, get(ENV, "B1_WORKERS", string(Threads.nthreads())))
mode in ("baseline", "tcc") || error("mode")
ispath(joinpath(out, "summary.toml")) && error("refuse to overwrite $out")
mkpath(joinpath(out, "vec")); st = Stage(joinpath(out, "stages.tsv"))
FuzzifiED.NumThreads = native; BLAS.set_num_threads(blas)
spaces, basis_sha = if src == "fresh"
    stage!(st, "segment_build") do; (build_segment_spaces(N), "fresh"); end
else
    stage!(st, "segment_load") do; s = load_segment_spaces(src); (s.spaces, s.sha); end
end
tpl = stage!(st, "terms") do; hamiltonian_template(N); end
sec_tot = [2N, 0, 0]
lastuse = Dict{Int,Int}()
for (k, (a, b)) in enumerate(pairs); lastuse[a] = k; lastuse[b] = k; end
lib = mode == "tcc" ? SegLibrary(builder=:tiled, tile_width=tile, workers=workers, opmat_threads=native) : nothing
results = Dict{String,Any}[]
t_run = time()
for (k, (a, b)) in enumerate(pairs)
    ss = [spaces[a+1], spaces[b+1]]
    if mode == "baseline"
        BLAS.set_num_threads(blas)
        sH = stage!(st, "seg_H_$a$b") do; BuildSegOperators(ss, tpl.template; num_th=native); end
        sC = stage!(st, "seg_C2_$a$b") do; BuildSegOperators(ss, tpl.c2; num_th=native); end
    else
        sH = stage!(st, "seg_H_$a$b") do; segops!(lib, ss, tpl.template); end
        sC = stage!(st, "seg_C2_$a$b") do; segops!(lib, ss, tpl.c2); end
    end
    for L in Ls
        cp = BuildCompSpace(ss, sec_tot, 2L); D = cp.dim; D == 0 && continue
        H = stage!(st, "asm_H_$a$b" * "_L$L"; detail="D=$D") do; set_g!(BuildCompOperator(cp, tpl.template, sH; num_th=action), tpl, g); end
        C = stage!(st, "asm_C2_$a$b" * "_L$L"; detail="D=$D") do; BuildCompOperator(cp, tpl.c2, sC; num_th=action); end
        x = normalize(randn(MersenneTwister(1000a + 100b + L), D))
        BLAS.set_num_threads(1)
        hx = stage!(st, "act_H_$a$b" * "_L$L"; detail="D=$D") do; *(H, x; num_th=action); end
        cx = stage!(st, "act_C2_$a$b" * "_L$L"; detail="D=$D") do; *(C, x; num_th=action); end
        for (nm, v) in (("H", hx), ("C2", cx))
            open(io -> write(io, v), joinpath(out, "vec", "s$a$b" * "_L$L" * "_$nm.f64"), "w")
        end
        push!(results, Dict("sa"=>a, "sb"=>b, "L"=>L, "dim"=>D, "xH"=>dot(x, hx), "xC2"=>dot(x, cx)))
        H = nothing; C = nothing
    end
    if lib !== nothing
        stage!(st, "library_resident_$a$b"; detail="bytes=$(resident_bytes(lib)) builds=$(lib.builds)") do; nothing; end
    end
    sH = nothing; sC = nothing
    if lib !== nothing
        for s in (a, b); lastuse[s] == k && release!(lib, spaces[s+1]); end
    end
    GC.gc(true)
end
rss, hwm = memory_kib()
summary = Dict("N"=>N, "mode"=>mode, "g"=>g, "basis_sha"=>basis_sha, "threads"=>Threads.nthreads(),
    "native"=>native, "build_blas"=>blas, "action"=>action, "tile"=>tile, "workers"=>workers,
    "wall_total_s"=>time() - t_run, "final_hwm_kib"=>hwm, "blocks"=>results,
    "library"=>lib === nothing ? Dict() : Dict("builds"=>lib.builds, "hits"=>lib.hits, "build_seconds"=>lib.build_seconds))
open(io -> TOML.print(io, summary; sorted=true), joinpath(out, "summary.toml"), "w")
println("B1_DONE ", mode, " total=", summary["wall_total_s"], " hwm_kib=", hwm)
