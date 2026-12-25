"""Small Fock spaces, with all up orbitals ordered before all down orbitals."""
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, sqrt

import numpy as np
from scipy import sparse
from scipy.special import lpmv, roots_legendre


I, X, Y, Z = np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])


def grid(n):
    """Return z, azimuth, normalized area w/(4 pi) and orbital projectors."""
    nodes, weights = roots_legendre(n)
    for z, w in zip(nodes, weights):
        for p in range(2*n-1):
            phi = 2*np.pi*p/(2*n-1)
            # The common exp(-i s phi) phase cancels in F.
            u = np.array([sqrt(comb(n-1, j)*((1+z)/2)**(n-1-j)*((1-z)/2)**j)
                          * np.exp(1j*j*phi) for j in range(n)])
            yield z, phi, w/(2*(2*n-1)), np.outer(u, u.conj())


def projected(n):
    """Project normalized Condon-Shortley harmonics, including the LLL phase."""
    z, phi, weight, F = map(np.array, zip(*grid(n)))
    for ell in range(min(3, n)):
        for m in range(-ell, ell+1):
            scale = sqrt((2*ell+1)*factorial(ell-m)/factorial(ell+m))
            y = scale*lpmv(m, ell, z)*np.exp(1j*m*phi)
            yield ell, m, (-1)**(ell+m)*n*np.einsum("q,qij->ij", weight*y.conj(), F)


def generators(n, g):
    for _, _, w, F in grid(n):
        for c, (sigma, lam) in enumerate(zip((I, X, Y, Z), (1-g/4, -g/4, -g/4, g/4))):
            if lam:
                yield c, (2*n-1)*w*lam, np.kron(F, sigma)


@lru_cache(None)
def occ(d, k):
    return tuple(combinations(range(d), k))


@lru_cache(None)
def remove(n, counts, spin, i):
    """Rectangular annihilator and target particle counts, with the full parity."""
    d = 2*n
    target = list(counts)
    target[spin] -= 1
    target = tuple(target)
    rows = {v: j for j, v in enumerate(product(*(occ(d, k) for k in target)))}
    r, c, signs = [], [], []
    for j, v in enumerate(product(*(occ(d, k) for k in counts))):
        if i in v[spin]:
            p = v[spin].index(i)
            out = list(v)
            out[spin] = v[spin][:p] + v[spin][p+1:]
            r.append(rows[tuple(out)])
            c.append(j)
            signs.append((-1.)**(p + spin*counts[0]))
    return target, sparse.csr_matrix((signs, (r, c)), shape=(len(rows), j+1))


def bilinear(n, counts, matrix, create, destroy):
    """Lift c_create^dagger matrix c_destroy to the specified source sector."""
    dest = list(counts)
    dest[destroy] -= 1
    dest[create] += 1
    return sum(matrix[i, j]*(remove(n, tuple(dest), create, i)[1].T
                             @ remove(n, counts, destroy, j)[1])
               for i, j in zip(*np.nonzero(matrix)))


def contact(n, counts, g, *, contact_only=False):
    """Normal-ordered pair Hamiltonian and O_k. N=4 supports k=0 only."""
    if n not in (2, 3) and not (n == 4 and contact_only):
        raise ValueError("small-system Fock check only")
    H = 0
    operators = []
    for k in range(0, 1 if contact_only else n, 2):
        O = 0
        for t in range(k, 2*n-1-k):
            P = 0
            for f, h in combinations(range(4), 2):
                A = 0
                if counts[f//2] < 1 + int(f//2 == h//2):
                    continue
                for i in range(max(0, t-n+1), min(t+1, n)):
                    w = (sqrt(comb(n-1, i)*comb(n-1, t-i)/comb(2*n-2, t)) if k == 0
                         else (1, -1, 1)[i]/sqrt(3))
                    mid, first = remove(n, counts, f//2, 2*i+f%2)
                    _, second = remove(n, mid, h//2, 2*(t-i)+h%2)
                    A += w*(second @ first)
                if k == 0:
                    H += 2*(A.T @ A)
                if f+h == 3:
                    P += A
            O += P.T @ P
        operators.append(O)
    return H-g*operators[0], operators


def trial(n):
    if n not in (2, 3):
        raise ValueError("small-system Fock check only")
    states = occ(2*n, n)
    v = np.zeros((len(states), len(states)))
    v[states.index(tuple(range(0, 2*n, 2))), states.index(tuple(range(1, 2*n, 2)))] = 1
    return v.ravel()


def longitudinal(n, y):
    a = np.kron(y, Z)
    return bilinear(n, (n, n), a, 0, 0) - bilinear(n, (n, n), a, 1, 1)
