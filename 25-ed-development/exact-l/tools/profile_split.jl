# Where does the rectangular-operator cost actually sit? Split the warm
# assembly into setup (index tables), column kernel and CSC staging, and
# compare with the streaming contraction cost. Serial split, N=8.
include(raw"X:\research\fuzzy sphere计算优化\kimi-ds\scripts\load.jl")
using O5Vector, LinearAlgebra, SparseArrays, Printf
const N5 = O5Vector.NativeO5
const FZ = O5Vector.FuzzifiED
const SimplifyTerms = FZ.SimplifyTerms
const GetComponent = FZ.GetComponent
BLAS.set_num_threads(1)

N = 8
ctx = O5Vector.ExactLContext(N)
scalar = O5Vector.build_exact_l_space(N; L=0, M=0, q1=0, q2=0, parity=0, context=ctx)
desc = O5Vector.build_exact_l_space(N; L=1, M=0, q1=0, q2=0, parity=0, context=ctx)
n_s, n_t = length(scalar), length(desc)
println("N=$N  source=$n_s  target=$n_t")

terms = SimplifyTerms(GetComponent(O5Vector._generator_observable(scalar, 1), 1, 0))
t_proj = @elapsed proj = N5.project_terms(ctx.orbit, terms, 2)
t_proj2 = @elapsed proj = N5.project_terms(ctx.orbit, terms, 2)
println("project_terms cold=$(round(t_proj,digits=2))s cached=$(round(t_proj2,digits=4))s  channels=$(length(proj.channels)) rank=$(proj.rank)")

num_th = Threads.nthreads()
t_inputs = @elapsed channels = N5.assembly_inputs(ctx.orbit, scalar.states, desc.states, proj; num_th)
println("assembly_inputs = $(round(t_inputs,digits=2))s   (% of warm total)")

cgweight = N5.cg(2scalar.L, 2scalar.M, proj.rank, 0, 2desc.L, 2desc.M)
diagonal = nothing
arena = N5.worker_arenas!(ctx.orbit, 1)[1]
arena.filled = 0
colcounts = Vector{Int}(undef, n_s)
t_fill = @elapsed N5.fill_columns!(arena, ctx.orbit, ctx.nodes, scalar.states, desc.states,
                                   channels, scalar.L, desc.L, cgweight, eachindex(scalar.states),
                                   diagonal, proj.constants, proj.localpairs, colcounts)
nnz_arena = arena.filled
println("fill_columns!   = $(round(t_fill,digits=2))s   nnz=$nnz_arena (serial, no CSC staging)")

t_csc = @elapsed A = N5._arena_to_csc(arena, colcounts, n_t, n_s, 1, 1)
println("csc staging     = $(round(t_csc,digits=3))s")

t_par = @elapsed A2 = O5Vector.generator_candidate(scalar, desc, 1)
println("exact_operator  = $(round(t_par,digits=2))s (parallel, warm, full pipeline)")

# streaming contraction cost: scatter-accumulate the same entries into Z
q = 209
Ws = Matrix(qr(randn(ComplexF64, n_s, q)).Q)
Wt = Matrix(qr(randn(ComplexF64, n_t, 363)).Q)
t_mul = @elapsed Z1 = A * Ws
t_gemm = @elapsed M1 = Wt' * Z1
colptr = Vector{Int}(undef, n_s + 1)
colptr[1] = 1
for c in 1:n_s
    colptr[c+1] = colptr[c] + colcounts[c]
end
Z = zeros(ComplexF64, n_t, q)
t_stream = @elapsed for c in 1:n_s
    for k in colptr[c]:colptr[c+1]-1
        v = arena.vals[k]
        r = arena.rows[k]
        @inbounds for j in 1:q
            Z[r, j] += v * Ws[c, j]
        end
    end
end
println("sparse*dense    = $(round(t_mul,digits=3))s    Wt'*(...) = $(round(t_gemm,digits=3))s")
println("stream scatter  = $(round(t_stream,digits=3))s (same nnz, q=$q, serial)")
println("=> streaming replaces (csc staging + sparse*dense) = ",
        round(t_csc + t_mul, digits = 3), "s by ", round(t_stream, digits = 3), "s")
