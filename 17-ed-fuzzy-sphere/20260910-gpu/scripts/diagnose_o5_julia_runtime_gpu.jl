#!/usr/bin/env julia

include(joinpath(@__DIR__, "O5NativeExactLFullGPU.jl"))
using .O5NativeExactLFullGPU
using CUDA
using LinearAlgebra

function milestone(name)
    println("MILESTONE=", name)
    flush(stdout)
end

N = isempty(ARGS) ? 6 : parse(Int, ARGS[1])
milestone("module_loaded")
native = build_native_exact_l_full_gpu(N; solve=false)
milestone("operator_assembled")

CUDA.functional() || error("CUDA is not functional")
CUDA.allowscalar(false)
x = collect(range(1.0, 2.0; length=native.dimension))
x ./= norm(x)
gpu_operator = CUDA.CUSPARSE.CuSparseMatrixCSC(native.full)
gpu_x = CUDA.CuArray(x)
CUDA.synchronize()
milestone("operator_uploaded")

gpu_y = gpu_operator * gpu_x
CUDA.synchronize()
relative_error = norm(native.full * x - Array(gpu_y)) /
    max(norm(native.full * x), 1.0)
println("MATVEC_RELATIVE_ERROR=", relative_error)
milestone("sparse_matvec_complete")
