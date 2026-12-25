"""Polynomial insertions for two or three particles, including singular overlaps."""
import numpy as np


def spectator(d):
    # Cross product is bilinear, without conjugation. Flatten (up,down).
    rows = np.cross(d[..., ::2, None, :], d[..., None, 1::2, :])
    return rows.reshape(*d.shape[:-2], 9, 3) @ d.swapaxes(-1, -2)


def triple(a, b, c):
    return (np.cross(a, b)*c).sum(axis=-1)


def measure(left, right, field, interaction, q):
    bra = left.conj().swapaxes(-1, -2)[:, :, None]
    if left.shape[-1] == 2:
        def pair(x):
            up, down = x[..., ::2, :], x[..., 1::2, :]
            return (up[..., :, None, 0]*down[..., None, :, 1]
                    - up[..., :, None, 1]*down[..., None, :, 0])
        m = bra @ right[:, None]
        h = bra @ (field @ right)[:, None]
        g = m[..., 0, 0]*m[..., 1, 1] - m[..., 0, 1]*m[..., 1, 0]
        k = (h[..., 0, 0]*m[..., 1, 1] + m[..., 0, 0]*h[..., 1, 1]
             - h[..., 0, 1]*m[..., 1, 0] - m[..., 0, 1]*h[..., 1, 0])
        k += np.einsum('npab,abij,nqij->npq', pair(left).conj(),
                       interaction, pair(right), optimize=True)
        return q.T @ np.stack((g, k), axis=1) @ q
    a, b, c = np.moveaxis(bra @ right[:, None], -1, 0)
    u, v, w = np.moveaxis(bra @ (field @ right)[:, None], -1, 0)
    g = triple(a, b, c)
    k = triple(u, b, c) + triple(a, v, c) + triple(a, b, w)
    l = spectator(left).reshape(*left.shape[:2], 54)
    r = (interaction.reshape(9, 9) @ spectator(right)).reshape(*right.shape[:2], 54)
    k += l.conj() @ r.swapaxes(-1, -2)
    return q.T @ np.stack((g, k), axis=1) @ q
