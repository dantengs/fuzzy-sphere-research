"""Expand one normalized AB state in a small Fock basis without a recoupling cut."""
from functools import partial
from types import SimpleNamespace

import numpy as np

from fsdmrg import verify_state


def expand_uncut(d, ket, tag, states, target):
    """Use verify_reduced's block2 0.5.4 center convention on a private copy.

    The J representation can require additional channels upon recoupling.
    Check the absolute norm *before* the caller rescales any coefficients.
    The input is an individual normalized state, not an arbitrary linear combination.
    """
    driver = SimpleNamespace(
        copy_mps=d.copy_mps, adjust_mps=d.adjust_mps, bw=d.bw,
        align_mps_center=partial(d.align_mps_center, max_bond_dim=0),
    )
    vec = verify_state._expand(driver, ket, tag, states, target)
    norm = float(np.linalg.norm(vec))
    if not np.isfinite(norm) or abs(norm-1.) >= 1.e-8:
        raise ValueError(f"invalid Fock norm before scaling: {norm!r}")
    return vec
