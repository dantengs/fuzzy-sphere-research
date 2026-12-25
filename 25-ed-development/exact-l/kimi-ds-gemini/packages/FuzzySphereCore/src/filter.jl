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
    _chebyshev_filter_block(A, T, n, k, center, lo, hi, degree; chunk, rng)

phi(A) applied to a fresh Gaussian `n x k` block, `chunk` columns at a time.
The random columns are drawn per chunk, so the live recurrence footprint is the
`n x k` output plus three `n x chunk` buffers instead of three `n x k` blocks.
The arithmetic per column is identical to one `_chebyshev_apply` call on the
whole block.
"""
function _chebyshev_filter_block(A, ::Type{T}, n::Int, k::Int, center, lo, hi, degree;
                                 chunk::Int=256, rng) where {T}
    out = Matrix{T}(undef, n, k)
    width = chunk <= 0 ? k : min(chunk, k)
    for start in 1:width:k
        stop = min(start + width - 1, k)
        # Columns are drawn one at a time on purpose: Julia's bulk randn! for
        # Float64 arrays consumes the stream in a length-dependent way, so a
        # bulk draw would make the block (and hence the probe estimate and the
        # Gram rank) depend on the chunk size.
        Bc = Matrix{T}(undef, n, stop - start + 1)
        for j in axes(Bc, 2)
            copyto!(view(Bc, :, j), randn(rng, T, n))
        end
        Fc = _chebyshev_apply(A, Bc, center, lo, hi, degree)
        out[:, start:stop] .= Fc
    end
    out
end

"""
    _orthonormalize!(Q)

In-place QR orthonormalisation of the columns of a dense `m x n` block
(`m >= n`), via LAPACK so that no second `m x n` buffer is allocated. The
Ritz stage of the filter is `n x r` sized, which is the largest single
allocation at production N.
"""
function _orthonormalize!(Q::AbstractMatrix{T}) where {T}
    m, ncol = size(Q)
    m >= ncol || throw(DimensionMismatch("orthonormalisation needs m >= n"))
    _, tau = LinearAlgebra.LAPACK.geqrf!(Q)
    LinearAlgebra.LAPACK.orgqr!(Q, tau)
    Q
end

"""
    chebyshev_subspace(A; center, gap=1.0, tol=1e-9, probe_cols=32,
                       oversample=1.15, oversample_max=1.6, saturation_margin=16,
                       chunk=256, lamax=nothing, maxdegree=4000, rng)

Orthonormal basis W of the A-eigenspace at `center`, assuming every other
eigenvalue lies at least `gap` above center and below `lamax`. Returns
(; W, dim, degree, probe, lamax, residual, block_width) with
residual = ||A W - center*W||_F.

Two memory/size controls on top of the plain filtered block (N2a/N2b):

* `chunk` bounds the live recurrence buffers: the degree-`d` polynomial is
  applied `chunk` columns at a time with the random columns drawn on the fly,
  so instead of three full `n x k` recurrence blocks only three `n x chunk`
  buffers are live. The arithmetic per column is unchanged.
* The main block starts at `oversample * probe` columns (1.15 by default) and
  is only widened, up to `oversample_max * probe`, when the Gram rank reaches
  the block edge (`r + saturation_margin > k`), i.e. when the probe
  under-estimated. The measured probe error at N=8/9 was well under 1%.
"""
function chebyshev_subspace(A; center::Real=0.0, gap::Real=1.0, tol::Real=1e-9,
                            probe_cols::Int=32, oversample::Real=1.15,
                            oversample_max::Real=1.6, saturation_margin::Int=16,
                            chunk::Int=256,
                            lamax=nothing, maxdegree::Int=4000,
                            rng=MersenneTwister(7))
    isfinite(tol) && tol > 0 || throw(ArgumentError("tol must be finite and positive"))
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
    Fp = _chebyshev_filter_block(A, T, n, np, center, lo, hi, d; chunk, rng)
    pnorms = sort!([norm(c) for c in eachcol(Fp)])
    est = clamp(round(Int, (pnorms[div(np, 2) + 1])^2), 1, n)
    # Main pass: the filtered block has numerical rank r; read it from the
    # Gram spectrum (suppressed directions sit ~tol^2 below the kept ones).
    # The block is widened only while the rank saturates it.
    kmin = min(n, max(est + saturation_margin, ceil(Int, oversample * est)))
    kmax = min(n, max(est + saturation_margin, ceil(Int, oversample_max * est)))
    k = kmin
    FB = nothing
    Ge = nothing
    r = 0
    while true
        FB = _chebyshev_filter_block(A, T, n, k, center, lo, hi, d; chunk, rng)
        Ge = eigen(Hermitian(FB' * FB))
        smax = maximum(Ge.values)
        r = count(>(smax * 1e-20), Ge.values)
        (k >= kmax || r + saturation_margin <= k) && break
        k = min(kmax, max(2k, ceil(Int, 1.25k)))
    end
    Q = FB * Ge.vectors[:, end-r+1:end]
    FB = nothing
    GC.gc(false)          # release the filtered block before the Ritz step
    _orthonormalize!(Q)
    # Ritz purification inside the filtered span.
    CQ = _blockmul(A, Q)
    F = eigen(Hermitian(Q' * CQ))
    CQ = nothing
    GC.gc(false)          # Q' * CQ and Q' * Q are r x r; drop the n x r product
    sel = findall(e -> abs(e - center) < gap / 4, F.values)
    W = Q * F.vectors[:, sel]
    Q = nothing
    GC.gc(false)
    _orthonormalize!(W)
    R = _blockmul(A, W)
    LinearAlgebra.axpy!(-center, W, R)
    (; W, dim=size(W, 2), degree=d, probe=est, lamax=hi, residual=norm(R),
       block_width=k)
end
