#!/usr/bin/env julia

include(joinpath(@__DIR__, "Julia111WindowsCompilecache.jl"))
using .Julia111WindowsCompilecache
const JULIA111_WINDOWS_COMPILECACHE_WORKAROUND =
    Julia111WindowsCompilecache.install!()

include(joinpath(@__DIR__, "O5NativeExactLFullGPU.jl"))
using .O5NativeExactLFullGPU
using SparseArrays

function arg(name, default)
    prefix = "--$(name)="
    item = findfirst(x -> startswith(x, prefix), ARGS)
    item === nothing ? default : split(ARGS[item], "="; limit=2)[2]
end

N = parse(Int, arg("N", "8"))
out = abspath(arg("output", joinpath(@__DIR__, "..", "results", "native-exact-l-warm-profile-n$(N)")))
ispath(out) && error("refusing to overwrite warm-profile directory: $out")
mkpath(out)

for pass in 1:2
    result = build_native_exact_l_full_gpu(N; nev=8, solve_states=16, ncv=80,
        eig_tol=1e-8, validate_cpu=(N == 6))
    pass_output = joinpath(out, "pass$(pass)")
    write_native_exact_l_full_gpu(result, pass_output)
    phase = result.report["phase_seconds"]
    build_seconds = phase["basis"] + phase["coefficient"] + phase["operator"]
    eigensolve_seconds = phase["gpu_eigensolve"]
    total_seconds = result.report["total_compute_seconds"]
    println("pass=$(pass) N=$(N) dimension=$(result.dimension) nnz=$(nnz(result.full)) " *
        "build=$(build_seconds) gpu_eigensolve=$(eigensolve_seconds) total=$(total_seconds)")
end
