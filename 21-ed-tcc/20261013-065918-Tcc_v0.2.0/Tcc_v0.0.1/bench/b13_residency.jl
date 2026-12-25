# B13: memory of the residency modes at production size (one pair, one L, a few actions).
# usage: julia --threads=T b13_residency.jl N mode src out a b L g
#   mode = split    : load the frozen segment checkpoint `src`, write the split store to `out`
#          pair     : split store `src`; spaces a,b + bases resident; H and C2 operators together
#          minimal  : split store `src`; H phase (build, assemble, act), library emptied, C2 phase
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Random, Printf
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); mode = ARGS[2]; src = ARGS[3]; out = ARGS[4]
a, b, L = parse.(Int, ARGS[5:7]); g = parse(Float64, ARGS[8])
native = 8; action = Threads.nthreads()
FuzzifiED.NumThreads = native; BLAS.set_num_threads(16)
mkpath(out); st = Stage(joinpath(out, "stages_$mode.tsv"))
gib() = Sys.maxrss() / 2^30
if mode == "split"
    s = stage!(st, "segment_load") do; load_segment_spaces(src); end
    # particle-hole halving estimate: multiplet-state bytes by segment particle number
    by = Dict("ne<N" => 0, "ne=N" => 0, "ne>N" => 0)
    for sp in s.spaces, i in axes(sp.sec, 2)
        ne = sp.sec[1, i]; k = ne < N ? "ne<N" : ne == N ? "ne=N" : "ne>N"
        by[k] += sizeof(sp.sts[i]) + (isassigned(sp.sts1, i) ? sizeof(sp.sts1[i]) : 0)
    end
    tot = sum(values(by))
    @printf("B13 PH estimate N=%d states bytes: ne<N %.2f GiB, ne=N %.2f GiB, ne>N %.2f GiB -> PH-halved %.1f%%\n",
            N, by["ne<N"] / 2^30, by["ne=N"] / 2^30, by["ne>N"] / 2^30, 100 * (tot - by["ne>N"]) / tot)
    stage!(st, "split_write") do; split_segment_spaces(s.spaces, out; source_sha=s.sha); end
    @printf("B13 split done peak=%.1f GiB\n", gib()); exit(0)
end
store = Tcc.SpaceStore(src)
ss = stage!(st, "space_load") do; [Tcc.getspace!(store, a), Tcc.getspace!(store, b)]; end
tpl = hamiltonian_template(N)
lib = SegLibrary(builder=:tiled, tile_width=64, workers=action, opmat_threads=native)
cp = BuildCompSpace(ss, [2N, 0, 0], 2L); D = cp.dim
x = normalize(randn(MersenneTwister(7), D))
function phase(label, terms; coefs=nothing)
    sg, f = stage!(st, "seg_$label") do; segops_shared!(lib, ss, terms); end
    op = stage!(st, "asm_$label"; detail="D=$D") do
        o = BuildCompOperator(cp, terms, sg; num_th=action)
        coefs === nothing || coefs(o); absorb!(o, f)
    end
    pl = matvec_plan(op; workers=action)
    y = zeros(D)
    for k in 1:2; stage!(st, "act_$(label)_$k"; detail="D=$D") do; tcc_mul!(y, op, x, pl; workers=action); end; end
    @printf("B13 %s %s lib=%.1f GiB peak=%.1f GiB <x|op|x>=%.12e\n", mode, label, resident_bytes(lib) / 2^30, gib(), dot(x, y)); flush(stdout)
    op, sg
end
if mode == "pair"
    H, _ = phase("H", tpl.template; coefs=o -> set_g!(o, tpl, g))
    C, _ = phase("C2", tpl.c2)
elseif mode == "minimal"
    H, sg = phase("H", tpl.template; coefs=o -> set_g!(o, tpl, g))
    H = nothing; sg = nothing; GC.gc(true)          # v0.1.11: H operators stay; C2 adds only its own
    C, _ = phase("C2", tpl.c2)
end
@printf("B13_DONE N=%d mode=%s pair=(%d,%d) L=%d D=%d peak=%.1f GiB\n", N, mode, a, b, L, D, gib()); flush(stdout)
