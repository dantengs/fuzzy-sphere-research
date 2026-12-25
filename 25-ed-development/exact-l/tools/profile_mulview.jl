# Is sparse*dense with a strided row-range view hitting the generic fallback?
include(raw"X:\research\fuzzy sphere计算优化\kimi-ds\scripts\load.jl")
using O5Vector, LinearAlgebra, SparseArrays, Printf
const N5 = O5Vector.NativeO5
BLAS.set_num_threads(1)

function bench(N)
    ctx = O5Vector.ExactLContext(N)
    src = O5Vector.build_exact_l_space(N; L=0, M=0, q1=0, q2=0, parity=0, context=ctx)
    tgt = O5Vector.build_exact_l_space(N; L=1, M=0, q1=0, q2=0, parity=0, context=ctx)
    A = O5Vector.generator_candidate(src, tgt, 1)
    rows = 1:min(4096, length(src)); cols = 1:min(64, 209)
    W = randn(ComplexF64, length(src), 64)
    Z = zeros(ComplexF64, length(tgt), length(cols))
    Xv = view(W, rows, cols)
    Xc = W[rows, cols]
    t_view = @elapsed mul!(Z, view(A, :, rows), Xv)
    Z .= 0
    t_copy = @elapsed mul!(Z, view(A, :, rows), Xc)
    Ablk = A[:, rows]
    Z .= 0
    t_block = @elapsed mul!(Z, Ablk, Xc)
    @printf("N=%d nnz=%d  view=%.3fs  copy=%.3fs  sliced_block=%.3fs\n",
            N, nnz(A), t_view, t_copy, t_block)
end
bench(7)
bench(8)
