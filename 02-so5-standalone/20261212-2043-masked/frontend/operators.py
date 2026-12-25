"""Prepare SO(5) orbital coefficients at binary64 precision, once per problem.

The C++ program receives C-order arrays. Orbital a has m = a - (N-1)/2
and the spin-block index is 2*a + valley. No measured data enter these tables.
"""
from functools import lru_cache

import numpy as np
from scipy.special import gammaln


# Names and dimensions in the observation record. Operators omit phi_para,
# evaluated directly with J. Within every multiplet, m runs from -ell to +ell.
_CHANNELS = (("phi_perp", 1), ("dphi", 3), ("ddphi", 5),
             ("current_J", 3), ("dJ", 5), ("phi_para", 1),
             ("tensor_T", 1), ("dT", 3))


def widths(n):
    if isinstance(n, bool) or not isinstance(n, (int, np.integer)) or n < 2:
        raise ValueError("spin multiplets require integer N >= 2")
    return tuple((name, k) for name, k in _CHANNELS if k//2 < n)


def _contact(n, a, b):
    # Coupling of two spin-s orbitals to their highest total L=2s.
    def log_choose(m, k):
        return gammaln(m+1) - gammaln(k+1) - gammaln(m-k+1)
    return np.exp((log_choose(n-1, a) + log_choose(n-1, b)
                   - log_choose(2*n-2, a+b))/2)


def _pair_tables(n, relatives):
    """Symmetric, orthonormal Hahn modes W[k,s,a], with b=s-a implicit."""
    if not relatives or len(set(relatives)) != len(relatives) or any(
            isinstance(k, bool) or not isinstance(k, (int, np.integer)) or
            not 0 <= k < n or k % 2 for k in relatives):
        raise ValueError("expected distinct even singlet momenta in [0,N)")
    # Energy always uses the contact mode k=0, even if omitted from the basis.
    requested = {k: j for j, k in enumerate(relatives)}
    out = np.zeros((len(relatives), 2*n-1, n), dtype="<f8")
    contact = np.zeros((2*n-1, n), dtype="<f8")
    for s in range(2*n-1):
        a = np.arange(max(0, s-n+1), min(n-1, s)+1)
        b = s-a
        w = np.array([_contact(n, int(i), int(j)) for i, j in zip(a,b)])
        w /= np.linalg.norm(w)
        contact[s,a] = w
        modes = [w]
        u2 = ((a-b)/float(n))**2
        last = min(max(relatives), s, 2*n-2-s)
        for k in range(0, last+1, 2):
            if k:
                candidate = u2*modes[-1]
                for _ in range(2):
                    for previous in modes:
                        candidate -= np.dot(previous, candidate)*previous
                norm = np.linalg.norm(candidate)
                if not np.isfinite(norm) or norm < 1e-14:
                    raise ArithmeticError("unresolved singlet pair mode")
                modes.append(candidate / norm)
            if k in requested:
                q = modes[-1]
                out[requested[k],s,a] = -q if q[-1] < 0 else q
        basis = np.stack(modes)
        if not np.allclose(basis @ basis.T, np.eye(len(modes)), rtol=0, atol=1e-12):
            raise ArithmeticError("nonorthogonal singlet pair modes")
    return out, contact


@lru_cache(maxsize=64)
def _harmonic(n, ell, m):
    """Real LLL Y_lm/Y_00 matrix with ladder phases in increasing m order."""
    s = (n-1)/2
    z = np.arange(n)-s
    if ell == 0:
        diag = np.ones(n)
    elif ell == 1:
        diag = np.sqrt(3)*z/(s+1)
    elif ell == 2:
        diag = np.sqrt(5)*(3*z*z-s*(s+1))/((s+1)*(2*s+3))
    else:
        raise ValueError("only ell=0,1,2 are defined")
    a = np.arange(n-1)
    raising = np.diag(np.sqrt((n-1-a)*(a+1)), -1).astype(complex)
    mat = np.diag(diag).astype(complex)
    for k in range(abs(m)):
        mat = (raising @ mat - mat @ raising) / np.sqrt(ell*(ell+1)-k*(k+1))
    if m < 0:
        mat = (-1)**abs(m) * mat.conj().T
    mat.setflags(write=False)
    return mat


def tables(n, relatives):
    """Return the exact real column-sparse representation of C = J A."""
    groups = widths(n)
    n = int(n)
    weights, contact = _pair_tables(n, tuple(relatives))
    metric = np.tile([1.,-1.], n)
    ops = []
    for name, count in groups:
        if name == "phi_para":
            continue
        valley = np.eye(2) if name in ("current_J","dJ") else np.diag([1.,-1.])
        ell = count//2
        for m in range(-ell,ell+1):
            ops.append(np.kron(_harmonic(n,ell,m),valley))
    mats = np.stack(ops)
    if (not np.isfinite(mats).all() or np.any(mats.imag)
            or np.any(np.count_nonzero(mats,axis=1) > 1)
            or np.any(mats*metric[:,None] != mats*metric[None,:])):
        raise ArithmeticError("spin operator is incompatible with sparse J contraction")
    mats *= metric[:,None]
    rows = np.ascontiguousarray(np.argmax(abs(mats), axis=1), dtype="<i4")
    values = np.ascontiguousarray(mats.real.sum(axis=1), dtype="<f8")
    return dict(w_anti=weights, w0=contact, op_row=rows, op_value=values)
