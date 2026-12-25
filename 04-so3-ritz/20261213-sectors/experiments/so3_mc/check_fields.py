"""Independent response from replacing actual occupied orbitals on both ends."""
import numpy as np

from fields import QuadratureStrang2, response, weights
from dqcp_v2.operators import so5_fundamental_generators


def direct(u, x, s):
    n = len(u)//2
    c = np.sqrt((1+x)/2)
    evolution = np.kron(u.reshape(n, 2, n, 2)[:, None, :, :, None, :],
                        np.eye(2)[None, :, None, None, :, None]).reshape(4*n, 4*n)
    pole = np.kron(np.eye(n), np.eye(4)[:, [0, 3]])
    rotated = c*pole + s*np.kron(np.eye(n), np.eye(4)[:, [1, 2]])
    m = np.diag(np.arange(n) - (n-1)/2)

    def replacements(slater, op):
        excited = op@slater
        copies = np.repeat(slater[None].astype(complex), 2*n, axis=0)
        for i in range(2*n):
            copies[i, :, i] = excited[:, i]
        return copies
    total = 0j
    for generator in so5_fundamental_generators():
        op = np.kron(m, np.sqrt(8)*generator)
        a = replacements(pole, op)
        b = replacements(rotated, op)
        total += np.linalg.det(a[:, None].conj().swapaxes(-1, -2)@evolution@b[None]).sum()
    return np.array([np.linalg.det(pole.T@evolution@rotated), total/10])


def check(n):
    rng = np.random.default_rng([2026121370, n])
    p = QuadratureStrang2(n, 1., .04, backend="numpy")
    assert np.max(abs(weights(np.eye(2*n)[None])-1)) < 1.e-12
    u = np.eye(2*n, dtype=complex)
    worst = 0.
    for layer in p.layer(rng.normal(size=(3, p.n_fields))):
        u = layer@u
        for x, sign in [(-.57, 1), (.25, -1), (.8, 1)]:
            s = sign*np.sqrt((1-x)/2)
            ref = direct(u, x, s)
            fast = np.array(response(u[None], x, s))[:, 0]
            err = np.max(abs(ref-fast)/np.maximum(1, abs(ref)))
            worst = max(worst, err)
    assert worst < 1.e-11
    print(f"N={n} | max determinant replacement error {worst:.3g}")


if __name__ == "__main__":
    for count in (3, 4):
        check(count)
