"""Scalar parts of L^2 and C2 on exact, fixed AB-spin and Lz sectors.

Only the explicit internal subgroup and orbital magnetization are fixed.
Mixing between different full SO(5) or total angular momenta remains visible.
"""
import numpy as np

from fsdmrg import model, verify_reduced as qr
from .jt_verify import _SECTORS


def transverse(n):
    """Lx^2 + Ly^2, with the original orbital phases and normal ordering."""
    lower = np.zeros((model.NF*n,)*2)
    for (a, b), v in qr._lower(n).one.items():
        lower[a, b] = v
    return model.square_sum(n, [(lower.T+lower)/2, (lower.T-lower)/(2j)])


def complement(n):
    """Four Sp(4) directions orthogonal to the two exact SU(2) subgroups."""
    gens = np.asarray(model.sp4_generators())
    parity = np.arange(model.NF) % 2
    # A=(0,2), B=(1,3). The off-diagonal block projection preserves sp(4).
    # Projecting all ten orthonormal generators produces a Parseval frame.
    fields = gens * (parity[:, None] != parity[None, :])
    gram = 2*np.einsum("aij,bji->ab", fields, fields)
    symp = model.PAIR_MATRIX-model.PAIR_MATRIX.T
    if (np.max(abs(fields.transpose(0, 2, 1) @ symp + symp @ fields)) > 1.e-12
            or abs(np.trace(gram)-4) > 1.e-12 or np.max(abs(gram @ gram-gram)) > 1.e-12):
        raise ArithmeticError("wrong internal complement or normalization")
    return model.square_sum(n, [model.lift_flavour(n, x) for x in fields])


def builders(n, target):
    """Augment only on checked single-root J and T quantum numbers."""
    if target[0] != 2*n or target[1:] not in _SECTORS:
        raise ValueError("requires a fixed half-filled J or T boundary")
    sa, sb, mz = (q/2 for q in target[1:])
    spin = sa*(sa+1) + sb*(sb+1)
    return {"L2": lambda: transverse(n) + model.Op(const=mz*mz),
            "C2": lambda: complement(n) + model.Op(const=spin)}
