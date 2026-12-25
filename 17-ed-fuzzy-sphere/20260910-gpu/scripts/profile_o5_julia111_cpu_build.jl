#!/usr/bin/env julia

using FuzzifiED
using LinearAlgebra
using SparseArrays

include(joinpath(@__DIR__, "O5NativeExactLRecoupled.jl"))
using .O5NativeExactLRecoupled

seconds_since(t0) = (time_ns() - t0) / 1.0e9

length(ARGS) == 2 || error("usage: profile_o5_julia111_cpu_build.jl N output.csv")
N = parse(Int, ARGS[1])
N in (6, 7, 8) || error("N must be 6, 7, or 8")
output = abspath(ARGS[2])
ispath(output) && error("refusing to overwrite $output")
mkpath(dirname(output))

FuzzifiED.ElementType = Float64
FuzzifiED.NumThreads = 1
BLAS.set_num_threads(1)

records = NamedTuple[]
for pass in 1:2
    GC.gc(true)
    started = time_ns()
    built = Base.invokelatest(
        O5NativeExactLRecoupled.build_native_exact_l_recoupled,
        N;
        sector="00p",
        ell=0,
        clear_caches=true,
        full_only=true,
    )
    outer = seconds_since(started)
    timings = built.timings
    internal = Float64(timings["total"])
    record = (
        N=N,
        pass=pass,
        dimension=Int(built.dimension),
        nnz=nnz(built.full),
        outer_build_seconds=outer,
        internal_basis_seconds=Float64(timings["basis"]),
        internal_coefficient_seconds=Float64(timings["coefficient_projection"]),
        internal_operator_seconds=Float64(timings["operator"]),
        internal_total_seconds=internal,
        outside_internal_timers_seconds=outer - internal,
    )
    push!(records, record)
    println("N=$N pass=$pass outer=$(record.outer_build_seconds) " *
            "internal=$(record.internal_total_seconds) " *
            "outside=$(record.outside_internal_timers_seconds)")
    flush(stdout)
end

open(output, "w") do io
    println(io, "N,pass,dimension,nnz,outer_build_seconds,internal_basis_seconds,internal_coefficient_seconds,internal_operator_seconds,internal_total_seconds,outside_internal_timers_seconds")
    for r in records
        println(io, join((r.N, r.pass, r.dimension, r.nnz,
            r.outer_build_seconds, r.internal_basis_seconds,
            r.internal_coefficient_seconds, r.internal_operator_seconds,
            r.internal_total_seconds, r.outside_internal_timers_seconds), ','))
    end
end
