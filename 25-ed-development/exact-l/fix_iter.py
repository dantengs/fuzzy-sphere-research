import io
p = r"X:\research\fuzzy-sphere-physics-core-kimi\models\O5Vector\src\flavor_hw_iter.jl"
text = io.open(p, encoding="utf-8", newline="").read()
old = """    # Probe pass: estimate the HW dimension from survivor fraction.
    np = min(probe_cols, n)
    Fp = _chebyshev_apply(A, randn(rng, T, n, np), casimir, lo, hi, d)
    pnorms = [norm(c) for c in eachcol(Fp)]
    pthresh = 0.1 * maximum(pnorms)
    est = ceil(Int, count(>(pthresh), pnorms) * n / np)
    k = min(n, max(est + 8, ceil(Int, oversample * est)))
    # Main pass.
    FB = _chebyshev_apply(A, randn(rng, T, n, k), casimir, lo, hi, d)
    bnorms = [norm(c) for c in eachcol(FB)]
    bthresh = 0.1 * maximum(bnorms)
    keep = findall(>(bthresh), bnorms)
    isempty(keep) && error("Chebyshev filter found no HW directions; increase block or degree")
    Q = Matrix(qr(FB[:, keep]).Q)"""
new = """    # Probe pass: every Gaussian column has overlap ~sqrt(r/n) with the
    # r-dimensional HW subspace, and the filter maps that component to ~unit
    # norm while suppressing the rest below tol, so column norms concentrate
    # at sqrt(r/n); estimate r from the median norm.
    np = min(probe_cols, n)
    Fp = _chebyshev_apply(A, randn(rng, T, n, np), casimir, lo, hi, d)
    pnorms = sort!([norm(c) for c in eachcol(Fp)])
    est = clamp(round(Int, n * pnorms[np div 2 + 1]^2), 1, n)
    k = min(n, max(est + 8, ceil(Int, oversample * est)))
    # Main pass: the filtered block has numerical rank r; read it from the
    # Gram spectrum (suppressed directions sit ~tol^2 below the kept ones).
    FB = _chebyshev_apply(A, randn(rng, T, n, k), casimir, lo, hi, d)
    Ge = eigen(Hermitian(FB' * FB))
    smax = maximum(Ge.values)
    r = count(>(smax * 1e-20), Ge.values)
    Q = FB * Ge.vectors[:, end-r+1:end]
    Q = Matrix(qr(Q).Q)"""
assert text.count(old) == 1, "old block not found"
text = text.replace(old, new)
io.open(p, "w", encoding="utf-8", newline="").write(text)
print("patched")
