# Chebyshev-filter subspace extraction for operators with a quantised
# spectrum: projects onto the eigenspace at `center` when every other
# eigenvalue is at least `gap` away (one-sided above; use a shifted argument
# for interior targets). Model-agnostic: works with any A supporting
# matrix products (sparse CSC uses a threaded column-sliced kernel).
#
# Method: phi(lambda) = T_d(x(lambda))/T_d(x(center)) with x mapping
# [center+gap, lamax] to [-1,1]; applied to a Gaussian block it keeps the
# target eigenspace at unit scale and suppresses everything else below tol.
# Rank is estimated from a probe pass (column norms concentrate at
# sqrt(r/n) after normalisation), then read off the Gram spectrum of the
# filtered main block, and purified by a Rayleigh-Ritz step on A.

using Random

"""Threaded sparse-times-dense product Y = A*X, split over X column blocks."""
function _blockmul!(Y::AbstractMatrix, A::SparseMatrixCSC, X::AbstractMatrix)
    ncols = size(X, 2)
    chunks = min(ncols, max(1, Threads.nthreads() * 4))
    bounds = [1 + fld(i * ncols, chunks) for i in 0:chunks]
    Threads.@threads for c in 1:chunks
        cols = bounds[c]:bounds[c+1]-1
        isempty(cols) && continue
        mul!(view(Y, :, cols), A, view(X, :, cols), true, false)
    end
    Y
end
_blockmul!(Y::AbstractMatrix, A, X::AbstractMatrix) = mul!(Y, A, X)
_blockmul(A, X::AbstractMatrix) =
    _blockmul!(similar(X, promote_type(eltype(A), eltype(X)), (size(A, 1), size(X, 2))), A, X)

"""Upper spectral bound for Hermitian A via power iterations with safety factor."""
function _upper_spectral_bound(A; iterations=24, rng=MersenneTwister(3))
    v = randn(rng, eltype(A), size(A, 2))
    lam = 0.0
    for _ in 1:iterations
        w = A * v
        lam = dot(v, w) / dot(v, v)
        v = w ./ norm(w)
    end
    w = A * v
    lam = dot(v, w)
    abs(lam) * 1.25 + 1.0
end

"""Apply the Chebyshev filter phi(A) to block B; phi(center)=1, |phi|<=tol on [lo,hi]."""
function _chebyshev_apply(A, B, center, lo, hi, degree)
    alpha = 2 / (hi - lo)
    beta = -(hi + lo) / (hi - lo)
    T = promote_type(eltype(A), eltype(B))
    prev = T.(B)
    cur = alpha .* _blockmul(A, prev) .+ beta .* prev
    xc = abs((2 * center - lo - hi) / (hi - lo))
    scale = degree == 0 ? 1.0 : cosh(degree * acosh(xc))
    degree == 0 && return prev
    degree == 1 && return cur ./ scale
    next = similar(cur)
    for _ in 2:degree
        _blockmul!(next, A, cur)
        @inbounds @simd for i in eachindex(next)
            next[i] = 2 * (alpha * next[i] + beta * cur[i]) - prev[i]
        end
        prev, cur, next = cur, next, prev
    end
    cur ./ scale
end

"""
    chebyshev_subspace(A; center, gap=1.0, tol=1e-12, probe_cols=32,
                       oversample=1.6, lamax=nothing, maxdegree=4000, rng)

Orthonormal basis W of the A-eigenspace at `center`, assuming every other
eigenvalue lies at least `gap` above center and below `lamax`. Returns
(; W, dim, degree, probe, lamax, residual) with residual = ||A W - center*W||_F.
"""
function chebyshev_subspace(A; center::Real=0.0, gap::Real=1.0, tol::Real=1e-12,
                            probe_cols::Int=32, oversample::Real=1.6,
                            lamax=nothing, maxdegree::Int=4000,
                            rng=MersenneTwister(7))
    T = eltype(A)
    n = size(A, 1)
    hi = isnothing(lamax) ? _upper_spectral_bound(A; rng) : Float64(lamax)
    lo = center + gap
    xc = abs((2 * center - lo - hi) / (hi - lo))
    d = clamp(ceil(Int, log(2 / tol) / acosh(xc)), 1, maxdegree)
    # Probe pass: every Gaussian column has overlap ~sqrt(r/n) with the
    # r-dimensional target subspace, and the filter maps that component to
    # ~unit norm while suppressing the rest below tol, so column norms
    # concentrate at sqrt(r); estimate r from the median norm (standard
    # Gaussian columns: E||P x||^2 = r).
    np = min(probe_cols, n)
    Fp = _chebyshev_apply(A, randn(rng, T, n, np), center, lo, hi, d)
    pnorms = sort!([norm(c) for c in eachcol(Fp)])
    est = clamp(round(Int, (pnorms[div(np, 2) + 1])^2), 1, n)
    k = min(n, max(est + 8, ceil(Int, oversample * est)))
    # Main pass: the filtered block has numerical rank r; read it from the
    # Gram spectrum (suppressed directions sit ~tol^2 below the kept ones).
    FB = _chebyshev_apply(A, randn(rng, T, n, k), center, lo, hi, d)
    Ge = eigen(Hermitian(FB' * FB))
    smax = maximum(Ge.values)
    r = count(>(smax * 1e-20), Ge.values)
    Q = FB * Ge.vectors[:, end-r+1:end]
    Q = Matrix(qr(Q).Q)
    # Ritz purification inside the filtered span.
    CQ = _blockmul(A, Q)
    F = eigen(Hermitian(Q' * CQ))
    sel = findall(e -> abs(e - center) < gap / 4, F.values)
    W = Q * F.vectors[:, sel]
    W = Matrix(qr(W).Q)
    R = _blockmul(A, W) .- center .* W
    (; W, dim=size(W, 2), degree=d, probe=est, lamax=hi, residual=norm(R))
end
