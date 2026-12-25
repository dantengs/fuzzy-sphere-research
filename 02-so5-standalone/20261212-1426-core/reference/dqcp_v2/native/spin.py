"""Packed, column-sparse SO(5) multiplets for the native measurement backend."""
import ctypes as ct
from functools import lru_cache

import numpy as np

from .runtime import get_library, tensor_mode
from ..model import _check_n


_KEYS = ("density_t2", "density_t1", "G_t2_t1", "H_t1_t2")
_ONE = (("phi_perp", 1), ("dphi", 3), ("ddphi", 5), ("current_J", 3), ("dJ", 5))
_TENSORS = (("tensor_T", 1), ("dT", 3))


@lru_cache(maxsize=64)
def _operators(n, current_only):
    from ..correlators import _cached_multiplet_matrices

    if n < 2:
        raise ValueError("C++ spin multiplets require at least two orbitals")
    one, a0, tensors, j = _cached_multiplet_matrices(n)
    widths = tuple((name, size) for name, size in _ONE if n > 2 or size != 5)
    if (tuple((name, len(mats)) for name, mats in one + tensors) != widths + _TENSORS
            or not np.array_equal(a0, j)
            or not np.array_equal(j, np.diag(np.tile([1., -1.], n)))):
        raise ValueError("unsupported SO(5) multiplet operators")
    mats = dict(one)["current_J"] if current_only else [m for _, group in one+tensors for m in group]
    ops = np.stack(mats)
    # Each column of C = JA has at most one nonzero. Refuse unsupported
    # operators rather than applying a drop tolerance to their coefficients.
    if (ops.shape != (len(mats), 2*n, 2*n) or not np.isfinite(ops).all() or np.any(ops.imag)
            or np.any(np.count_nonzero(ops, axis=1) > 1)
            or np.any(ops*j.diagonal()[None, :, None] != ops*j.diagonal()[None, None, :])):
        raise ValueError("expected real column-sparse operators commuting with J")
    ops *= j.diagonal()[None, :, None]
    row = np.ascontiguousarray(np.argmax(abs(ops), axis=1), dtype=np.intc)
    value = np.ascontiguousarray(ops.real.sum(axis=1), dtype=np.float64)
    return row, value, widths + (("phi_para", 1),) + _TENSORS


def _run(n, pairs, current_only):
    n = _check_n(n)
    if not pairs or 2*n > np.iinfo(np.intc).max:
        raise ValueError("invalid multiplet dimensions")
    keys = ("G_t2_t1",) if current_only else _KEYS
    p, d = len(pairs), 2*n
    shape = np.shape(pairs[0][keys[0]])
    if len(shape) != 3 or not shape[0] or shape[1:] != (d, d):
        raise ValueError("expected batched (2N,2N) spin blocks")
    chains = shape[0]
    data = np.empty((p, chains, len(keys), d, d), dtype=np.complex128)
    for i, entry in enumerate(pairs):
        for j, key in enumerate(keys):
            if np.shape(entry[key]) != shape:
                raise ValueError(f"mismatched {key} spin block")
            data[i, :, j] = entry[key]
    if not np.isfinite(data).all():
        raise ValueError("expected finite spin blocks")
    row, value, widths = _operators(n, current_only)
    width = 3 if current_only else sum(w for _, w in widths) + 3  # mean dT and two endpoints
    out = np.empty((p, chains, width), dtype=np.complex128)
    lib = get_library()
    fn = lib.dqcp_v2_spin_current if current_only else lib.dqcp_v2_spin
    args = [d, p*chains, data.ctypes.data, row.ctypes.data, value.ctypes.data, out.ctypes.data]
    types = [ct.c_int, ct.c_size_t] + [ct.c_void_p]*4
    if not current_only:
        mode = tensor_mode()
        refined = ct.c_size_t()
        args.extend((int(mode == "guarded"), ct.byref(refined)))
        types.extend((ct.c_int, ct.POINTER(ct.c_size_t)))
    fn.argtypes = types
    fn.restype = ct.c_int
    rc = fn(*args)
    if rc == 2:
        raise FloatingPointError("nonfinite C++ spin contraction")
    if rc == 3:
        raise RuntimeError("guarded tensors require long double with at least 64 mantissa bits")
    if rc == 4:
        raise MemoryError("cannot allocate spin workspace")
    if rc:
        raise ValueError(f"invalid C++ spin inputs (status {rc})")
    guard = None if current_only else dict(rows=p*chains, refined=refined.value, mode=mode)
    return out, widths, guard


def current(n, pairs):
    """Return current_J averaged over M in (chain, pair) order."""
    out, _, _ = _run(n, pairs, True)
    return out.mean(axis=2).T.copy()


def multiplets(n, pairs):
    """Return the usual per-pair channels and per-call tensor guard counts."""
    out, widths, guard = _run(n, pairs, False)
    groups = {k: {} for k in ("components", "two_point", "early_one_point", "late_one_point")}
    offset = 0
    for name, width in widths:
        comp = out[:, :, offset:offset+width].copy()
        groups["components"][name] = comp
        groups["two_point"][name] = out[:, :, -3].copy() if name == "dT" else comp.mean(axis=2)
        for col, key in ((-2, "early_one_point"), (-1, "late_one_point")):
            groups[key][name] = (out[:, :, col].copy() if name == "phi_para"
                                 else np.zeros(out.shape[:2], dtype=complex))
        offset += width
    rows = [dict({key: {name: v[i] for name, v in group.items()} for key, group in groups.items()},
                 normalization="equal M average; one spin-raising component",
                 status="CONDITIONAL_ON_GREEN_INPUT_AND_DUALITY") for i in range(len(pairs))]
    return rows, guard
