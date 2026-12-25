# B18: hyperthreading on/off.  Same block, same work; the allocation (Slurm --hint, cpus) differs per job.
#   julia --threads=T b18_smt.jl N segment_checkpoint g a b L k label out.tsv
include(get(ENV, "TCC_SRC", joinpath(@__DIR__, "..", "src", "Tcc.jl")))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Random, Statistics
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); seg = ARGS[2]; g = parse(Float64, ARGS[3])
a, b, L, k = parse.(Int, ARGS[4:7]); label = ARGS[8]; outf = ARGS[9]
T = Threads.nthreads(); FuzzifiED.NumThreads = 8
io = open(outf, "a")
rec(fields...) = (l = join(string.(fields), "\t"); println(io, l); flush(io); println("B18\t", l); flush(stdout))
aff = try; strip(read(`taskset -cp $(getpid())`, String)); catch; "?"; end
sp = load_segment_spaces(seg).spaces; tpl = hamiltonian_template(N)
lib = SegLibrary(builder=:tiled, tile_width=64, workers=T, opmat_threads=8)
ss = [sp[a+1], sp[b+1]]; BLAS.set_num_threads(16)
t0b = time(); sH, fH = segops_shared!(lib, ss, tpl.template); tb = time() - t0b
cp = BuildCompSpace(ss, [2N, 0, 0], 2L); D = cp.dim
H = absorb!(set_g!(BuildCompOperator(cp, tpl.template, sH; num_th=T), tpl, g), fH)
x = randn(MersenneTwister(1), D); *(H, x; num_th=T)
tm = median([@elapsed(*(H, x; num_th=T)) for _ in 1:7])
f = v -> *(H, v; num_th=T)
c0 = Tcc.cpu_seconds(); t0 = time(); E, V, info = Tcc.lowest(f, D, k, 11; tol=1e-10); tl = time() - t0; cl = Tcc.cpu_seconds() - c0
rec(label, "threads", T, "affinity", replace(aff, r"\s+" => " "), "D", D, "segbuild_s", tb, "matvec_s", tm, "lanczos_k", k, "lanczos_s", tl,
    "busy", cl / tl, "numops", info.numops, "E1", E[1], "Ek", E[k])
close(io)
