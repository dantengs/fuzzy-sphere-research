"""Unnormalized midpoint contractions, including singular overlaps."""
import numpy as np
from model import H, interaction, boundaries


def pair(p):
    u, d = p[:, :, ::2], p[:, :, 1::2]
    return (u[..., 0, None]*d[:, :, None, :, 1]
            - u[..., 1, None]*d[:, :, None, :, 0])


def measure(left, right):
    l = left.conj().swapaxes(-1, -2)[:, :, None]
    m = l @ right[:, None]
    g = m[..., 0, 0]*m[..., 1, 1] - m[..., 0, 1]*m[..., 1, 0]
    h = -H * (l @ right[:, :, [1, 0, 3, 2], :][:, None])
    k = (h[..., 0, 0]*m[..., 1, 1] + m[..., 0, 0]*h[..., 1, 1]
         - h[..., 0, 1]*m[..., 1, 0] - m[..., 0, 1]*h[..., 1, 0])
    k += np.einsum('npab,abij,nqij->npq', pair(left).conj(),
                   interaction(), pair(right), optimize=True)
    q = boundaries()[1]
    return q.T @ np.stack((g, k), axis=1) @ q
