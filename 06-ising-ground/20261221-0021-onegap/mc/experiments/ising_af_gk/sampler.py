"""IID complex HS histories. Two independent half intervals per draw."""
import numpy as np
from scipy.linalg import expm
from model import H, BATCH, channels, boundaries


def sample(rng, steps, dt):
    if steps <= 0 or steps % 2:
        raise ValueError
    t = H*dt/2
    f = np.kron(np.eye(2), [[np.cosh(t), np.sinh(t)],
                             [np.sinh(t), np.cosh(t)]])
    c = channels()
    p = np.broadcast_to(np.eye(4), (2*BATCH, 4, 4))
    for _ in range(steps//2):
        a, b = rng.standard_normal((2, 2*BATCH, 4))
        z = (a + 1j*b)*np.sqrt(dt/2)
        v = np.zeros_like(p, dtype=complex)
        for s, w in enumerate((z, -z.conj())):
            v[:, s::2, s::2] = expm(np.einsum('nc,cij->nij', w, c))
        p = f @ v @ f @ p
    return np.split(p[:, None] @ boundaries()[0], 2)
