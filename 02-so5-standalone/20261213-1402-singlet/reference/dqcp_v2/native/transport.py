"""Checked native QR histories and a provisional slice-pCN pass.

The caller owns the RNG streams and commits decisions only after inspecting
the near-threshold mask. These are local checks, not a long-product bound.
"""
import ctypes as ct
import operator

import numpy as np

from .runtime import get_library
from .. import stabilization as st


def _call(name, dimensions, params, buffers):
    # Hold the ndarray tuple (including any converted views) until C returns.
    if any(not 0 <= n <= np.iinfo(np.intc).max for n in dimensions):
        raise ValueError("dimensions exceed the C ABI")
    lib = get_library()
    fn = getattr(lib, name)
    fn.argtypes = [ct.c_int] * len(dimensions) + [ct.c_double] * 2 + [ct.c_void_p] * len(buffers)
    fn.restype = ct.c_int
    rc = fn(*dimensions, *params, *(None if x is None else x.ctypes.data for x in buffers))
    if not rc:
        return
    if rc == 1:
        raise ValueError(f"{name} received invalid arguments")
    if rc == 4:
        raise MemoryError(f"{name} could not allocate workspace")
    error = lib.dqcp_v2_transport_error
    error.argtypes, error.restype = [], ct.c_char_p
    raise st.UnresolvedNumerics(f"{name} failed ({rc}) {error().decode(errors='replace')}")


def _array(x, shape, dtype=np.complex128, *, log_uniform=False):
    a = np.asarray(x)
    if a.shape != shape or (dtype == np.float64 and np.iscomplexobj(a)):
        raise ValueError(f"expected {shape} compatible with {dtype}, got {a.shape} {a.dtype}")
    a = np.require(a, dtype=dtype, requirements=("C", "A"))
    if log_uniform:
        # A zero uniform is legal and has log -inf.
        if not np.all(a <= 0):
            raise ValueError("invalid log uniform")
    elif not np.isfinite(a).all():
        raise st.UnresolvedNumerics("nonfinite transport inputs")
    return a


def history(layers, frame, max_condition, max_residual, upper_factors=None, *, initial_log_volume=None):
    """Same QR, SVD and reconstruction checks as stabilization._qr_history."""
    b, q = np.asarray(layers), np.asarray(frame)
    if b.ndim != 4 or q.ndim != 3:
        raise ValueError("incompatible batched layers/frames")
    chains, d, n = q.shape
    slices = len(b)
    if not (chains and 1 <= n <= d):
        raise ValueError("empty chains or invalid occupied frame")
    b = _array(b, (slices, chains, d, d))
    q = _array(q, (chains, d, n))
    orth = np.max(np.abs(st.adjoint(q) @ q - np.eye(n)))
    if not np.isfinite(orth) or orth > max_residual:
        raise st.UnresolvedNumerics("initial frame is not orthonormal")
    if initial_log_volume is None:
        initial_log_volume = np.zeros(chains)
    initial = np.asarray(initial_log_volume)
    if (initial.shape != (chains,) or np.iscomplexobj(initial)
            or not np.isfinite(np.asarray(initial, dtype=np.float64)).all()):
        raise ValueError("invalid initial log volume")

    frames = np.empty((slices+1, chains, d, n), dtype=np.complex128)
    volumes = np.empty((slices+1, chains), dtype=np.float64)
    frames[0], volumes[0] = q, initial
    upper = np.empty((slices, chains, n, n), dtype=np.complex128) if upper_factors is not None else None
    diagnostics = np.empty(2, dtype=np.float64)
    _call("dqcp_v2_history", (d, n, slices, chains), (max_condition, max_residual),
          (b, frames, volumes, upper, diagnostics))
    if upper is not None:
        for r in upper:
            upper_factors.append(r)
    return frames, volumes, float(diagnostics[0]), float(diagnostics[1])


def local_pass(sampler, proposed_layers, back, log_uniform):
    """Return provisional (accepted, targets, weights, near), all (slice, chain)."""
    n = operator.index(sampler.propagator.n)
    slices, chains, d = operator.index(sampler.slices), len(sampler.ids), 2*n
    weight = sampler.bridge_weight
    branches = 1 if weight == 0 else 3
    if (n < 1 or slices < 2 or not chains or not np.isfinite(weight) or weight < 0
            or sampler.bridge_qr not in ("shared", "reference")
            or len(sampler.bridges) != branches-1 or len(back) != branches):
        raise ValueError("invalid slice-pCN dimensions or bridge configuration")

    shape = (slices, chains)
    old = _array(sampler.layers, (*shape, d, d))
    proposed = _array(proposed_layers, old.shape)
    trial = _array(sampler.trial, (chains, d, n))
    rotations = _array(sampler.bridges, (2, d, d)) if branches == 3 else None
    frames, volumes = [None]*3, [None]*3
    for k, (q, v) in enumerate(back):
        frames[k] = _array(q, (slices+1, chains, d, n))
        volumes[k] = _array(v, (slices+1, chains), np.float64)
    logu = _array(log_uniform, shape, np.float64, log_uniform=True)

    accepted = np.empty(shape, dtype=bool)
    near = np.empty_like(accepted)
    targets = np.empty(shape, dtype=np.float64)
    weights = np.empty_like(targets)
    delta = np.log(weight/2.) if branches == 3 else 0.
    if not np.isfinite(delta):
        raise st.UnresolvedNumerics("bridge weight underflow")
    _call("dqcp_v2_local_pass", (n, slices, chains, branches, int(sampler.bridge_qr == "shared")),
          (sampler.max_condition, delta),
          (old, proposed, trial, rotations, *frames, *volumes, logu, accepted, targets, weights, near))
    return accepted, targets, weights, near
