# B20: segment-space build time vs BLAS threads (the pipeline basis stage inherits OMP_NUM_THREADS=1).
#   julia --threads=T b20_segbuild_blas.jl N "1,16,64" [ph|direct]
include(get(ENV, "TCC_SRC", joinpath(@__DIR__, "..", "src", "Tcc.jl")))
using .Tcc, FuzzifiED, LinearAlgebra, Printf
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); bl = parse.(Int, split(ARGS[2], ",")); ph = length(ARGS) < 3 || ARGS[3] == "ph"
build_segment_spaces(4; ph)                                   # compile
println("B20 start N=$N ph=$ph julia_threads=$(Threads.nthreads()) blas_default=$(BLAS.get_num_threads())"); flush(stdout)
for b in bl
    BLAS.set_num_threads(b); GC.gc()
    c0 = Tcc.cpu_seconds(); t = @elapsed sp = build_segment_spaces(N; ph); c = Tcc.cpu_seconds() - c0
    @printf("B20 N=%d ph=%s blas=%d build_s=%.1f busy=%.1f\n", N, ph, b, t, c / t); flush(stdout)
    sp = nothing
end
