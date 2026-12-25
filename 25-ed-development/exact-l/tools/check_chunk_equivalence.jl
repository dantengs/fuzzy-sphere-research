# Does chunking change the filtered block or the Gram rank? Same seed, same
# block width, different chunk sizes, at N=7.
include(raw"X:\research\fuzzy sphere计算优化\kimi-ds\scripts\load.jl")
using O5Vector, FuzzySphereCore, LinearAlgebra, Random, Printf
const FSC = FuzzySphereCore

N = 7
ctx = O5Vector.ExactLContext(N)
space = O5Vector.build_exact_l_space(N; L=0, M=0, q1=0, q2=0, parity=0, context=ctx)
A = O5Vector.exact_operator(space, space, ctx.terms.C2, 0; key=:C2)
isreal(A) && (A = real.(A))
n = length(space)

function filtered_block(ch)
    rng = MersenneTwister(7)
    hi = FSC._upper_spectral_bound(A; rng)
    xc = abs((0.0 - 1.0 - hi) / (hi - 1.0))
    d = clamp(ceil(Int, log(2 / 1e-13) / acosh(xc)), 1, 4000)
    Fp = FSC._chebyshev_filter_block(A, Float64, n, 32, 0.0, 1.0, hi, d; chunk=ch, rng)
    est = clamp(round(Int, (sort!([norm(c) for c in eachcol(Fp)])[17])^2), 1, n)
    F = FSC._chebyshev_filter_block(A, Float64, n, 64, 0.0, 1.0, hi, d; chunk=ch, rng)
    vals = eigvals(Hermitian(F' * F))
    r = count(>(maximum(vals) * 1e-20), vals)
    (; degree=d, probe=est, block=F, rank=r)
end

a = filtered_block(64)
b = filtered_block(32)
c = filtered_block(16)
Printf.@printf("degree=%d probe=%d\n", a.degree, a.probe)
Printf.@printf("max|F(64)-F(32)| = %.3e\n", maximum(abs.(a.block .- b.block)))
Printf.@printf("max|F(64)-F(16)| = %.3e\n", maximum(abs.(a.block .- c.block)))
Printf.@printf("ranks: chunk=64 -> %d, chunk=32 -> %d, chunk=16 -> %d\n", a.rank, b.rank, c.rank)
