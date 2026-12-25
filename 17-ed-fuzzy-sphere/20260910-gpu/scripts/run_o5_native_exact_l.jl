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

N = parse(Int, arg("N", "6"))
out = abspath(arg("output", joinpath(@__DIR__, "..", "results", "native-exact-l-n$(N)")))
result = build_native_exact_l_full_gpu(N; nev=8, solve_states=16, ncv=80,
    eig_tol=1e-8, validate_cpu=(N == 6))
write_native_exact_l_full_gpu(result, out)
total_seconds = result.report["total_compute_seconds"]
println("N=$(N) native_dim=$(result.dimension) nnz=$(nnz(result.full)) total=$(total_seconds) output=$(out)")
