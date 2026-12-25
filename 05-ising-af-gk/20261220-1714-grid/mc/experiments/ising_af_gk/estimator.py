"""Polynomial insertions for three particles, including singular overlaps."""
import numpy as np


def spectator(d):
    # Cross product is bilinear, without conjugation. Flatten (up,down).
    rows = np.cross(d[..., ::2, None, :], d[..., None, 1::2, :])
    return rows.reshape(*d.shape[:-2], 9, 3) @ d.swapaxes(-1, -2)


def triple(a, b, c):
    return (np.cross(a, b)*c).sum(axis=-1)


def measure(left, right, field, interaction, q):
    bra = left.conj().swapaxes(-1, -2)[:, :, None]
    a, b, c = np.moveaxis(bra @ right[:, None], -1, 0)
    u, v, w = np.moveaxis(bra @ (field @ right)[:, None], -1, 0)
    g = triple(a, b, c)
    k = triple(u, b, c) + triple(a, v, c) + triple(a, b, w)
    l = spectator(left).reshape(*left.shape[:2], 54)
    r = (interaction.reshape(9, 9) @ spectator(right)).reshape(*right.shape[:2], 54)
    k += l.conj() @ r.swapaxes(-1, -2)
    return q.T @ np.stack((g, k), axis=1) @ q
