# Split the streaming path at N=8: index tables vs block assembly vs contraction.
include(raw"X:\research\fuzzy sphere计算优化\kimi-ds\scripts\load.jl")
using O5Vector, LinearAlgebra, SparseArrays, Printf
const N5 = O5Vector.NativeO5
const FZ = O5Vector.FuzzifiED
BLAS.set_num_threads(1)

N = 8
ctx = O5Vector.ExactLContext(N)
src = O5Vector.build_exact_l_space(N; L=0, M=0, q1=0, q2=0, parity=0, context=ctx)
tgt = O5Vector.build_exact_l_space(N; L=1, M=0, q1=0, q2=0, parity=0, context=ctx)
terms = FZ.SimplifyTerms(FZ.GetComponent(O5Vector._generator_observable(src, 1), 1, 0))
proj = N5.project_terms(ctx.orbit, terms, 2)
Oref = O5Vector.generator_candidate(src, tgt, 1)          # warms caches, materialised
channels = N5.assembly_inputs(ctx.orbit, src.states, tgt.states, proj; num_th=Threads.nthreads())
println("reference nnz = ", nnz(Oref))

for cb in (10442, 4096)
    t = @elapsed O = N5.assemble_columns(ctx.orbit, ctx.nodes, src.states, tgt.states,
                                         proj, channels, src.L, tgt.L, src.M, tgt.M,
                                         1:cb; num_th=Threads.nthreads())
    println("assemble_columns(1:$cb) = ", round(t, digits=2), "s  nnz=", nnz(O),
            "  equal_to_reference=", size(O) == size(Oref[:, 1:cb]) &&
                                    iszero(O - Oref[:, 1:cb]))
end

O = N5.assemble_columns(ctx.orbit, ctx.nodes, src.states, tgt.states, proj, channels,
                        src.L, tgt.L, src.M, tgt.M, 1:10442; num_th=Threads.nthreads())
W = Matrix(qr(randn(ComplexF64, length(src), 209)).Q)
Wt = Matrix(qr(randn(ComplexF64, length(tgt), 363)).Q)
Z = Matrix{ComplexF64}(undef, length(tgt), 209)
for (label, f) in (("sparse*dense view", () -> mul!(view(Z,:,1:209), O, view(W,1:10442,1:209))),
                   ("sparse*dense copy", () -> mul!(view(Z,:,1:209), O, W[1:10442,1:209])),
                   ("Wt'*Z", () -> mul!(zeros(ComplexF64,363,209), adjoint(Wt), view(Z,:,1:209))))
    println(label, " = ", round(@elapsed(f()), digits=3), "s")
end
