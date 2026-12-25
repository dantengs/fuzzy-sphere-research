"""N3 orbital-major shell. No physical tensors constructed on import."""
from itertools import combinations
from math import comb
import numpy as np

VERSION = 'ising-af-gk-n3-r1'
GRID = ((4, .005), (8, .0025), (8, .005), (16, .0025))
CHAINS, BLOCKS, BATCH = 8, 64, 512
SEED = 2026122303
LABELS = ('L0+', 'L1+', 'L2+', 'L0-', 'L1-', 'L2-')
WIDTHS = (2, 1, 1, 2, 1, 1)
DIM = sum(WIDTHS)
ENTRIES = 2*DIM**2
H = 3.16


def interaction():
    u = np.zeros((3,)*4)
    for total in range(5):
        i = np.arange(max(0, total-2), min(2, total)+1)
        j = total-i
        y = np.sqrt([comb(2, int(a))*comb(2, int(b)) for a, b in zip(i, j)])
        w = (i-j)*y
        block = 9.5*np.outer(y, y)/(y@y)
        if w@w:
            block += 2*np.outer(w, w)/(w@w)
        u[i[:, None], j[:, None], i, j] = block
    return u


def orbital_basis():
    units = np.eye(9).reshape(3, 3, 3, 3)
    f = [units[i, i] for i in range(3)]
    for i, j in combinations(range(3), 2):
        a = units[i, j]/np.sqrt(2)
        f.extend([a+a.T, -1j*(a-a.T)])
    return np.array(f)


def check(error):
    norm = np.linalg.norm(error)
    if not norm <= 1e-10:
        raise ArithmeticError('channel reconstruction')


def channels(u):
    f = orbital_basis()
    plus = np.diag([np.sqrt(2.)]*2, -1)
    j = np.array([(plus+plus.T)/2, (plus-plus.T)/(2j), np.diag([-1, 0, 1])])
    generators = np.concatenate([np.eye(3)[None]/np.sqrt(3), j/np.sqrt(2)])
    coords = np.einsum('rij,kji->kr', f, generators)
    check(coords.imag)
    a, b = coords.real[:1], coords.real[1:]
    p0, p1 = a.T@a, b.T@b
    ranks = (p0, p1, np.eye(9)-p0-p1)
    c = np.einsum('ria,sjb,abij->rs', f, f, u)
    check(c.imag)
    check(c.real-c.real.T)
    for k, p in enumerate(ranks):
        check(p-p.T)
        check(np.trace(p)-(2*k+1))
        for l, q in enumerate(ranks):
            check(p@q-(p if k == l else 0))
    weights = [np.trace(p@c.real)/(2*k+1) for k, p in enumerate(ranks)]
    check(c-sum(x*p for x, p in zip(weights, ranks)))
    factors = [np.sqrt(abs(x))*p for x, p in zip(weights, ranks)]
    r = sum(factors)
    s = sum(np.sign(x)*a for x, a in zip(weights, factors))
    check(r@s.T-c)
    up, down = [np.einsum('tr,tai->rai', factor, f) for factor in (r, s)]
    check(np.einsum('rai,rbj->abij', up, down)-u)
    return up, down


def boundaries():
    bare = np.zeros((DIM, 6, 3), complex)
    signs = np.vstack([np.ones(3), 2*np.eye(3)-1])
    for i in range(3):
        bare[:, 2*i, i] = 1
        bare[:, 2*i+1, i] = np.r_[signs[:, i], -signs[:, i]]
    q = np.eye(4)
    q[1:, 1:] = np.array([[1, 1, 1], [1, 0, -1], [1, -2, 1]]).T/np.sqrt([3, 2, 6])
    return bare/np.sqrt(2), np.kron(np.eye(2), q)
