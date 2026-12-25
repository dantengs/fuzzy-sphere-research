"""Two-flavor auxiliary fields and unnormalized Slater matrix elements."""
from math import comb
import numpy as np
from scipy.linalg import expm


def projectors(n, v0, v1):
    """Rows are sqrt(strength) times normalized ordered pair wavefunctions."""
    pairs = []
    for total in range(2*n-1):
        i = np.arange(max(0, total-n+1), min(n, total+1))
        j = total-i
        y = np.sqrt([comb(n-1, a)*comb(n-1, b) for a, b in zip(i, j)])
        for weight, vec in ((v0, y), (v1, (i-j)*y)):
            if np.any(vec):
                p = np.zeros((n, n))
                p[i, j] = np.sqrt(weight)*vec/np.linalg.norm(vec)
                pairs.append(p)
    return np.stack(pairs)


def boundaries(n):
    # Column 0 of the trial space is all plus. Remaining bare kets flip one spinor.
    bare = np.zeros((n+1, 2*n, n))
    for i in range(n):
        bare[:, 2*i:2*i+2, i] = 1
        bare[i+1, 2*i+1, i] = -1
    s = (n-1)/2
    m = np.arange(n)-s
    weights = np.column_stack([np.ones(n), m, 3*m*m-s*(s+1)])
    q = np.zeros((n+1, 4))
    q[0, 0] = 1
    q[1:, 1:] = weights/np.linalg.norm(weights, axis=0)
    np.testing.assert_allclose(q.T@q, np.eye(4), atol=1e-12, rtol=0)
    return bare/np.sqrt(2), q


def channels(pairs):
    """Factor ordered U in trace-orthonormal Hermitian coordinates."""
    n = pairs.shape[1]
    f = [np.eye(n)/np.sqrt(n)]
    for j in range(1, n):
        d = np.zeros(n)
        d[:j], d[j] = 1, -j
        f.append(np.diag(d/np.linalg.norm(d)))
        for i in range(j):
            a = np.zeros((n, n))
            a[i, j] = 1/np.sqrt(2)
            f.extend([a+a.T, -1j*(a-a.T)])
    f = np.array(f)
    u = np.einsum('rab,rij->abij', pairs, pairs)
    c = np.einsum('ria,sjb,abij->rs', f, f, u, optimize=True)
    # Isolate the identity direction. Only diagonalize the interaction tensor.
    lam, v = np.linalg.eigh(c[1:, 1:].real)
    lam = np.r_[c[0, 0].real, lam]
    basis = np.concatenate([f[:1], np.einsum('tr,tai->rai', v, f[1:])])
    a = np.sqrt(abs(lam))[:, None, None]*basis
    b = np.sign(lam)[:, None, None]*a
    np.testing.assert_allclose(np.einsum('rai,rbj->abij', a, b), u, atol=1e-10, rtol=0)
    return a, b, lam[0]


def histories(rng, size, bare, channel, h, steps, dt):
    """Independent halves in one batch. Integrate the imaginary identity analytically."""
    n = bare.shape[-1]
    a, b, scalar = channel
    t = h*dt/2
    f = np.kron(np.eye(n), [[np.cosh(t), np.sinh(t)], [np.sinh(t), np.cosh(t)]])
    p = np.broadcast_to(np.eye(2*n), (2*size, 2*n, 2*n))
    v = np.zeros_like(p, dtype=complex)
    for _ in range(steps//2):
        x, y = rng.standard_normal((2, 2*size, n*n))
        y[:, 0] = 0
        z = (x+1j*y)*np.sqrt(dt/2)
        v[:, ::2, ::2] = np.einsum('kr,rij->kij', z, a)
        v[:, 1::2, 1::2] = -np.einsum('kr,rij->kij', z.conj(), b)
        p = f@expm(v)@f@p
    left, right = np.split(p[:, None]@bare, 2)
    return left, right, np.exp(-steps*dt*scalar*n/4)


def measure(left, right, field, pairs, q):
    """Diagonalize only the overlap via SVD. No division by singular values."""
    l, r = left[:, :, None], right[:, None]
    u, s, vh = np.linalg.svd(l.conj().swapaxes(-1,-2)@r)
    phase = np.linalg.det(u)*np.linalg.det(vh)
    l, r = l@u, r@vh.conj().swapaxes(-1,-2)
    n = s.shape[-1]
    i, j = np.triu_indices(n, 1)
    col = np.arange(n)
    one = np.prod(np.where(np.eye(n, dtype=bool), 1, s[..., None, :]), axis=-1)
    two = np.prod(np.where((i[:, None] == col) | (j[:, None] == col),
                           1, s[..., None, :]), axis=-1)
    k = (one*(l.conj()*(field@r)).sum(axis=-2)).sum(axis=-1)

    def pair_amplitudes(x):
        a = x[..., ::2, :].swapaxes(-1, -2)[..., None, :, :] @ pairs @ x[..., None, 1::2, :]
        return a[..., i, j]-a[..., j, i]

    k += (two*(pair_amplitudes(l).conj()*pair_amplitudes(r)).sum(axis=-2)).sum(axis=-1)
    raw = np.stack([phase*s.prod(axis=-1), phase*k], axis=1)
    return q.T@raw@q
