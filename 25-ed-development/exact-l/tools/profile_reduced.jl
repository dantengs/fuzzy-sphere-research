# Compare the real streaming path against the materialised path at N=7/8.
include(raw"X:\research\fuzzy sphere计算优化\kimi-ds\scripts\load.jl")
using O5Vector, LinearAlgebra, SparseArrays, Printf
BLAS.set_num_threads(1)

function bench(N)
    ctx = O5Vector.ExactLContext(N)
    src = O5Vector.build_exact_l_space(N; L=0, M=0, q1=0, q2=0, parity=0, context=ctx)
    tgt = O5Vector.build_exact_l_space(N; L=1, M=0, q1=0, q2=0, parity=0, context=ctx)
    Ws = Matrix(qr(randn(ComplexF64, length(src), 209)).Q)
    Wt = Matrix(qr(randn(ComplexF64, length(tgt), 363)).Q)
    t_mat = @elapsed for k in 1:3
        A = O5Vector.generator_candidate(src, tgt, k)
        Wt' * (A * Ws)
    end
    t_stream = @elapsed for k in 1:3
        O5Vector.generator_candidate_reduced(src, tgt, k, Ws, Wt)
    end
    t_stream1 = @elapsed O5Vector.generator_candidate_reduced(src, tgt, 1, Ws, Wt;
                                                              column_block=10442, rhs_block=209)
    @printf("N=%d  materialised(3)=%.2fs  streaming(3)=%.2fs  streaming 1 block(1)=%.2fs\n",
            N, t_mat, t_stream, t_stream1)
end
bench(7)
bench(8)
