"""One or two lowest local roots. Real contiguous vectors and absolute residual tolerance.

Use the installed block2 0.5.4 Olsen solver via its Python binding (also
used in pyblock2.uc.ci). Keep v0.3.0/tests/perf_dav's thick restart,
count the true operator calls and independently check every returned vector.
"""
from operator import index

import numpy as np


def _initial(diag, guess, nroots=2):
    """Orthogonalize incoming vectors and seed sectors absent in a warm start."""
    n = len(diag)
    a = np.zeros((nroots, n)) if guess is None else np.asarray(guess)
    if a.shape != (nroots, n) or np.iscomplexobj(a) or not np.isfinite(a).all():
        raise ValueError("expected finite real trial rows")
    # A projected guess may be rank deficient or even an exact higher pair
    # in an invariant block. Include both low diagonal and generic probes.
    seeds = np.random.default_rng(1300702).standard_normal((nroots, n)) / np.sqrt(n)
    seeds[np.arange(nroots), np.argpartition(diag, nroots-1)[:nroots]] += 1.
    rows = []
    for v, z in zip(a, seeds):
        norm = np.linalg.norm(v)
        w = v/norm if norm else np.zeros_like(z)
        if rows:
            w -= (w @ rows[0])*rows[0]
        w = w + (1.e-5 if np.linalg.norm(w) > 1.e-8 else 1.)*z
        if rows:
            w -= (w @ rows[0])*rows[0]
        rows.append(w/np.linalg.norm(w))
    return rows


def solve(apply, diag, guess, *, tol=1.e-9, space=16, nroots=2):
    """Return ascending values, vector rows, and JSON-safe diagnostics.

    diag supplies the effective-H diagonal for preconditioning. apply(v)
    returns H v for one flat vector. napply includes all fresh checks.
    A Ritz residual certifies the local eigen-equation, not global root order.
    """
    d = np.asarray(diag)
    space = index(space)
    nroots = index(nroots)
    if (nroots not in (1,2) or d.ndim != 1 or d.size < nroots or np.iscomplexobj(d) or not np.isfinite(d).all()
            or not 0 < tol < np.inf or space < 5):
        raise ValueError("expected a finite real diagonal, positive tolerance and space >= 5")
    d = np.ascontiguousarray(d, dtype=float)
    n = d.size
    napply = 0

    def mv(v):
        nonlocal napply
        y = np.asarray(apply(np.asarray(v).reshape(n)))
        napply += 1
        if y.shape != (n,) or np.iscomplexobj(y) or not np.isfinite(y).all():
            raise ValueError("invalid local operator result")
        return np.ascontiguousarray(y, dtype=float)

    if n==1:
        method, iterations = "scalar", 0
        x = np.ones((1,1))
        values = mv(x[0])
    elif nroots==2 and n <= 32:
        method, iterations = "dense", 1
        h = np.empty((n, n))
        e = np.zeros(n)
        for i in range(n):
            e[i] = 1.
            h[:, i] = mv(e)
            e[i] = 0.
        if not np.allclose(h, h.T, rtol=1.e-12, atol=1.e-12):
            raise ValueError("non-Hermitian local action")
        val, cols = np.linalg.eigh(h)
        values, x = val[:2].copy(), cols[:, :2].T.copy()
    else:
        from block2 import IterativeMatrixFunctions
        method = "block2-olsen"
        rows = _initial(d, guess, nroots)
        val, iterations = IterativeMatrixFunctions.davidson(
            mv, d, rows, conv_thrd=(0.75*tol)**2, rel_conv_thrd=0.,
            deflation_min_size=min(4,n-1), deflation_max_size=min(space, n),
            soft_max_iter=4000, max_iter=4100)
        if iterations >= 4000 or len(val) != nroots:
            raise ArithmeticError(f"Davidson did not return {nroots} converged roots after {iterations} iterations")
        order = np.argsort(val)
        values, x = np.asarray(val)[order], np.asarray(rows)[order]

    gram = float(np.max(np.abs(x @ x.T - np.eye(nroots))))
    residual = np.array([np.linalg.norm(mv(row) - energy*row)
                         for energy, row in zip(values, x)])
    if not (gram <= 1.e-10 and np.all(residual <= tol)):
        raise ArithmeticError(f"{method} validation failed: gram={gram}, residual={residual}, tol={tol}")
    return values, x, dict(method=method, iterations=int(iterations), napply=napply,
                           residual=residual.tolist(), gram=gram)
