"""Opt-in, full scalar-operator checks for a single J or stress-tensor state.

The two AB sectors need their actual right boundary. No L lowering, parity,
variational environment, projection or rank truncation is used here.
"""
from time import perf_counter

import numpy as np
from scipy.linalg.blas import dgemm
from scipy.linalg.lapack import dgeqrf

from fsdmrg.targets import TARGETS_AB
from fsdmrg.verify_state import _label
from . import stream_verify as sv


_SECTORS = {tuple(TARGETS_AB[name][q] for q in ("twos_a", "twos_b", "two_lz"))
            for name in ("current", "stress")}


def packed_append(acc, left, right, *, form=sv._form, words=1 << 21):
    """Reuse one transposed two-column buffer for assembly and Householder QR."""
    keys = [k for k in left if k in right]
    if not keys:
        return acc
    rows, h = sv._rows(left, keys)
    cols, w = sv._rows(right, keys)
    width_limit = max(1, words // (h + w))
    tile = max(1, words // w)
    for start in range(0, h, tile):
        count = min(h-start, tile)
        m = len(acc)
        # The previous R occupies at most two columns. Both branches use
        # precisely the same row order, including identity-only sectors.
        buf = np.zeros((2, m + count*w))
        buf[:, :m] = acc.T
        for branch in (0, 1):
            dst = buf[branch, m:].reshape(count, w).T
            active = (k for k in keys if k[0] == branch)
            for group, width in sv._batches(active, left, width_limit):
                lhs = form(left, rows, h, group, width, False)
                rhs = form(right, cols, w, group, width, True)
                # Accumulate (L R^T)^T in-place, even across different
                # column batches. No norm is taken until all channels meet.
                result = dgemm(1., rhs.T, lhs[start:start+count].T, trans_a=1,
                               beta=1., c=dst, overwrite_c=1)
                if result is not dst:
                    dst[:] = result
                del lhs, rhs, result
            del dst
        factors, tau, work, info = dgeqrf(buf.T, overwrite_a=1)
        if info:
            raise RuntimeError(f"two-column dgeqrf failed with info={info}")
        # Strictly lower entries encode Householder vectors, not R.
        acc = np.triu(factors[:len(tau)])
        del buf, factors, tau, work
    return acc


def columns(states, target, mpo, *, skip_wide=True, append=packed_append, assemble=None,
            cut=None, timings=None):
    """Use the same single-root row groups as v4 and a J/T boundary.

    cut counts sites on the left. It only changes the contraction order.
    The input tensors, including the position of the MPS center, stay fixed.
    """
    if (len(states) != 1 or len(states[0]) != mpo.n_sites or mpo.n_sites % 2
            or target[0] != mpo.n_sites or target[1:] not in _SECTORS
            or _label(mpo.op.q_label) != sv.qr._ZERO or not skip_wide):
        raise ValueError("expected a single half-filled J or T state and a scalar MPO")
    opts = {} if assemble is None else {"assemble": assemble}
    if cut is not None:
        opts["cut"] = cut

    def side(reverse):
        if timings is None:
            return sv._side(states[0], target, mpo, reverse, **opts)
        start = perf_counter()
        result = sv._side(states[0], target, mpo, reverse, **opts)
        timings["side_R_s" if reverse else "side_L_s"] += perf_counter()-start
        return result

    left, right = side(False), side(True)
    acc = np.empty((0, 2))
    while left:
        q, lhs = left.popitem()
        if q in right:
            acc = append(acc, lhs, right.pop(q))
    x, y = acc[:, :1], acc[:, 1:]
    return x, y + float(mpo.const_e)*x
