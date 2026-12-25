# Cost structure of the rectangular exact-L operators used by the KK/OPE
# analysis: assembly vs contraction, nnz, cold vs warm, at N=7/8.
include(raw"X:\research\fuzzy sphere计算优化\kimi-ds\scripts\load.jl")
using O5Vector, FuzzySphereCore, LinearAlgebra, SparseArrays, Printf
BLAS.set_num_threads(1)

function report(N)
    ctx = O5Vector.ExactLContext(N)
    scalar = O5Vector.build_exact_l_space(N; L=0, M=0, q1=0, q2=0, parity=0, context=ctx)
    desc = O5Vector.build_exact_l_space(N; L=1, M=0, q1=0, q2=0, parity=0, context=ctx)
    vec = O5Vector.build_exact_l_space(N; L=0, M=0, q1=1, q2=0, parity=1, context=ctx)
    println("== N=$N  dims scalar=$(length(scalar)) descendant=$(length(desc)) vector=$(length(vec))")

    for (label, args) in (("generator k=1 (scalar->descendant)",
                           () -> O5Vector.generator_candidate(scalar, desc, 1)),
                          ("vector insertion (scalar->vector)",
                           () -> O5Vector.transition(scalar, vec; channel=:vector,
                                                     component=1, l=0)))
        t_cold = @elapsed O = args()
        t_warm = @elapsed O2 = args()
        nnzO = nnz(O)
        r_s, r_t = min(209, length(scalar)), min(363, length(desc))
        Ws = Matrix(qr(randn(ComplexF64, length(scalar), r_s)).Q)
        Wt = Matrix(qr(randn(ComplexF64, size(O, 1), r_t)).Q)
        t_sandwich = @elapsed begin
            Z = O * Ws
            M = Wt' * Z
        end
        @printf("   %-34s cold=%6.2fs warm=%6.2fs nnz=%.3e (%.1f MB)  sandwich(q=%d)=%6.2fs\n",
                label, t_cold, t_warm, float(nnzO), nnzO * 16 / 2^20, r_s, t_sandwich)
        @printf("      nnz/col=%.0f  nnz*%d MACs=%.3e  fill-vs-total: cold-warm=%6.2fs\n",
                nnzO / length(scalar), r_s, float(nnzO) * r_s, t_cold - t_warm)
    end
end

report(7)
report(8)
