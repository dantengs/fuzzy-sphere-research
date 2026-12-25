"""Small full-matrix checks for the transfer kernel, separate from production.

Put dqcp_standalone on PYTHONPATH to import its validation package.
The returned diagnostics contain discrepancies only.
"""
from math import comb, isfinite

import numpy as np
from scipy import sparse
from validation import fock, singlet_ed

if __package__:
    from .discrete import make_step
else:
    from discrete import make_step


def _reference(n, nu, nd, dt):
    """Unscaled product @ product^dagger in validation.fock ordering."""
    dim = comb(2*n, nu) * comb(2*n, nd)
    eye = sparse.eye(dim, dtype=complex, format="csr")
    product = np.eye(dim, dtype=complex)
    for c, coefficient, matrix in fock.generators(n, 1.0):
        if (nu, nd) == (n, n):
            factor, _ = singlet_ed._half_step(n, c, coefficient, matrix, dt)
        else:
            # In the current sector build each generator on the full space.
            # Interpolate its exponential at the centered square's three
            # eigenvalues 0, 1 and 4, without using any orbital rotations.
            b = sum(fock.bilinear(n, (nu, nd), matrix, spin, spin)
                    for spin in (0, 1))
            if c == 0:
                b = b - 2*eye
            square = b @ b
            p4 = (square @ square - square) / 12
            p1 = square - 4*p4
            a = -dt * coefficient / 2
            factor = (eye + np.expm1(a)*p1 + np.expm1(4*a)*p4).toarray()
        product = product @ factor
    return product @ product.conj().T


def _check_sector(n, nu, nd, dt, atol):
    target = _reference(n, nu, nd, dt)
    dim = len(target)
    step = make_step(n, nu, nd, dt)
    # A ket is transported as a column even though the batch stores rows.
    actual = step(np.eye(dim, dtype=np.complex128)).T
    # Exercise superpositions with all valley blocks simultaneously active.
    k = np.arange(dim, dtype=float)
    batch = np.stack((np.exp(0.37j*k), np.sin(0.13*k) + 1j*np.cos(0.83*k)))
    batch /= np.sqrt(dim)
    original = batch.copy()
    result = step(batch)
    labels = np.array([sum(i % 2 == 0 for i in u+d)
                       for u in fock.occ(2*n, nu) for d in fock.occ(2*n, nd)])
    forbidden = labels[:, None] != labels[None, :]
    errors = {
        "full_matrix_max_abs": float(np.max(abs(actual - target))),
        "hermiticity_max_abs": float(np.max(abs(actual - actual.conj().T))),
        "complex_batch_max_abs": float(np.max(abs(result - original @ target.T))),
        "valley_leakage_max_abs": float(np.max(abs(actual[forbidden]))),
    }
    preserved = (np.array_equal(batch, original) and not np.shares_memory(batch, result)
                 and result.flags.c_contiguous and result.dtype == np.complex128)
    passed = (preserved and errors["valley_leakage_max_abs"] == 0.0
              and all(isfinite(e) and e <= atol for e in errors.values()))
    return dict(n=n, nu=nu, nd=nd, dimension=dim, passed=bool(passed),
                input_and_layout_ok=bool(preserved), **errors)


def check_discrete(dt=0.04, atol=1e-11):
    """Check both spin sectors at N=2,3 and return JSON-compatible diagnostics."""
    dt, atol = float(dt), float(atol)
    if not (isfinite(dt) and dt > 0 and isfinite(atol) and atol >= 0):
        raise ValueError("need finite positive dt and finite nonnegative atol")
    checks = [_check_sector(n, n+shift, n-shift, dt, atol)
              for n in (2, 3) for shift in (0, 1)]
    return dict(passed=all(item["passed"] for item in checks),
                dt=dt, atol=atol, sectors=checks)


if __name__ == "__main__":
    import json

    diagnostics = check_discrete()
    print(json.dumps(diagnostics, sort_keys=True, allow_nan=False))
    raise SystemExit(0 if diagnostics["passed"] else 1)
