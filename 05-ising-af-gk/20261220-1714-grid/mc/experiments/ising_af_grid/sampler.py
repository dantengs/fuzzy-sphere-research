"""One slab of two independent batches, all boundaries share each history."""
import numpy as np
from scipy.linalg import expm
from model import H, BATCH, N


def sample(rng, steps, dt, bare, up, down):
    if steps <= 0 or steps % 2:
        raise ValueError
    t = H*dt/2
    f = np.kron(np.eye(N), [[np.cosh(t), np.sinh(t)],
                            [np.sinh(t), np.cosh(t)]])
    p = np.broadcast_to(np.eye(2*N), (2*BATCH, 2*N, 2*N))
    v = np.zeros_like(p, dtype=complex)
    for _ in range(steps//2):
        a, b = rng.standard_normal((2, 2*BATCH, N*N))
        z = (a + 1j*b)*np.sqrt(dt/2)
        for s, (w, basis) in enumerate(((z, up), (-z.conj(), down))):
            v[:, s::2, s::2] = np.einsum('nr,rij->nij', w, basis)
        p = f @ expm(v) @ f @ p
    return np.split(p[:, None] @ bare, 2)
