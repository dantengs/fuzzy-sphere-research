"""Prepare one logical chain's initial PCG64 state and deterministic bridges.

No random draws occur here. The backend owns the stream from initialization
of the auxiliary field through the final sweep.
"""
import hashlib

import numpy as np


def words(state):
    """Encode NumPy PCG64 using state_lo, state_hi, inc_lo, inc_hi."""
    if state["bit_generator"] != "PCG64" or state["has_uint32"]:
        raise ValueError("expected PCG64 without a pending 32-bit draw")
    s = state["state"]
    a, b = s["state"], s["inc"]
    mask = (1 << 64) - 1
    return np.array([a & mask, a >> 64, b & mask, b >> 64], dtype="<u8")


def initial_state(root_seed, task_id, chain_id):
    for name, value in (("root_seed", root_seed), ("chain_id", chain_id)):
        if type(value) is not int or value < 0:
            raise ValueError(f"{name} must be a nonnegative integer")
    if not isinstance(task_id, str) or not task_id:
        raise ValueError("task_id must be a nonempty string")
    data = f"dqcp-v2-pcn-v1\0{root_seed}\0{task_id}\0{chain_id}".encode("utf8")
    entropy = np.frombuffer(hashlib.sha256(data).digest(), dtype="<u4")
    return words(np.random.PCG64(np.random.SeedSequence(entropy.tolist())).state)


def bridges(n, theta0=.9, geometry="orbital_rotating"):
    """One spin block in interleaved orbital/valley order, as in v2."""
    if type(n) is not int or n < 2 or not np.isfinite(theta0) or theta0 <= 0:
        raise ValueError("invalid bridge parameters")
    if geometry not in ("orbital_rotating", "uniform_xy"):
        raise ValueError("unknown bridge geometry")
    x = np.array([[0, 1], [1, 0]], complex)
    y = np.array([[0, -1j], [1j, 0]], complex)
    z = np.diag([1., -1.])
    angle = theta0 / np.sqrt(n) if geometry == "orbital_rotating" else theta0
    result = np.zeros((2, 2*n, 2*n), dtype="<c16")
    for m in range(n):
        generators = (x, y)
        if geometry == "orbital_rotating":
            psi = 2*np.pi*(m + .5)/n
            cp, sp = np.cos(psi), np.sin(psi)
            generators = (cp*x + sp*y, (-sp*x + cp*y + z)/np.sqrt(2))
        for k, a in enumerate(generators):
            result[k, 2*m:2*m+2, 2*m:2*m+2] = np.cos(angle)*np.eye(2) + 1j*np.sin(angle)*a
    return result
