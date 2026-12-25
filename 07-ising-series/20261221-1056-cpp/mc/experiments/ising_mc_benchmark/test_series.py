"""test_series.py — CLEAN. Independent validation only. Never executed here.

model(p,c) returns (H,t,q,R). Independently reconstruct a=max diag(H)
and verify q=max row sum(aI-H). Records contain reduced D,K.
Summary Z,K restore exp(beta*(q-a)).
Synthetic draws only. No reference inputs, diagonalization or physical runs.
"""
import json
import math
import unittest
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
import series as mc

sqrt = math.sqrt
basis = list(combinations(range(10), 5))
states = np.array(basis)
h = 3.160


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-9, rtol=2e-9, equal_nan=False)


def require(condition):
    if not condition:
        raise AssertionError("Validation failed")


def annihilation(n):
    src = list(combinations(range(10), n))
    dst = {s: i for i, s in enumerate(combinations(range(10), n-1))}
    c = np.zeros((10, len(dst), len(src)))
    for j, s in enumerate(src):
        for k, i in enumerate(s):
            c[i, dst[s[:k]+s[k+1:]], j] = (-1)**k
    return c


def physical():
    c, d = annihilation(5), annihilation(4)
    eye = np.eye(5)
    plus = np.diag(np.sqrt([4., 6., 6., 4.]), -1)
    z = np.diag(np.arange(5.)-2)
    P = np.kron(plus, eye)+np.kron(eye, plus)
    Z = np.kron(z, eye)+np.kron(eye, z)
    j2 = Z@Z+(P@P.T+P.T@P)/2
    u = np.zeros_like(j2)
    for j, strength in ((4, 9.5), (3, 2.)):
        proj = np.eye(25)
        for l in range(5):
            if l != j:
                proj = proj@(j2-l*(l+1)*np.eye(25))/(j*(j+1)-l*(l+1))
        close(proj@proj, proj)
        close(np.trace(proj), 2*j+1)
        u += strength*proj
    pair = np.stack([b@a for a in c[::2] for b in d[1::2]])
    U = pair.reshape(-1, len(basis)).T @ (
        u@pair.reshape(25, -1)).reshape(-1, len(basis))
    S = sum(b.T@a for a, b in zip(c[::2], c[1::2]))
    J = sum(plus[i+1, i]*c[2*i+2+s].T@c[2*i+s]
            for i in range(4) for s in range(2))
    k = (states % 2).sum(1)
    m = (states//2-2).sum(1)
    # Integer orbital irreps give multiplicity L=0 from weight 0 minus 1.
    close([sum((k == i)&(m == 0))-sum((k == i)&(m == 1))
           for i in range(6)], [1, 1, 2, 2, 1, 1])
    X = np.zeros_like(U)
    index = {s: i for i, s in enumerate(basis)}
    for col, s in enumerate(basis):
        r = [i ^ 1 for i in s]
        inversions = sum(a > b for a, b in combinations(r, 2))
        X[index[tuple(sorted(r))], col] = (-1)**inversions
    close(X@X, np.eye(len(basis)))
    A = [np.eye(len(basis))[index[(0, 2, 4, 6, 8)]]]
    for i in range(5):
        A.append(S@A[-1]/sqrt((5-i)*(i+1)))
    close(X@np.stack(A).T, np.stack(A[::-1]).T)
    # Residual fixes the negative-coupling gauge independently of hole tensors.
    b = (A[2]@U@A[2])*A[2]-U@A[2]
    b /= sqrt(b@b)
    close(k*b, 2*b)
    close(S.T@b, 0.)
    close(S@b, X@b)
    close(S.T@X@b, b)
    W = np.column_stack((*A, b, X@b))
    close(W.T@W, np.eye(8))
    close(m[:, None]*W, 0.)
    close(J@W, 0.)
    close(J.T@W, 0.)
    return U, -h*(S+S.T), X, np.column_stack((*A[:3], b))


def unpack(result):
    H, t, q, R = result
    a = float(max(H.diagonal()))
    G = a*np.eye(4)-H
    require(np.all(G >= 0))
    close(q, max(math.fsum(row) for row in G))
    close(R, R.T)
    close(max(R.sum(axis=1)), 1.)
    return H, t, q, a, R


def powers(H, t, q, a, R):
    require(np.isfinite([q, a]).all() and q > 0 and a >= max(H.diagonal()))
    require(np.isfinite(R).all() and np.all(R >= 0))
    G = a*np.eye(4)-H
    close(q*R, G)
    power = np.linalg.matrix_power
    beta = .5
    for L, M in ((0, 0), (1, 0), (0, 3), (2, 1), (3, 4)):
        n = L+M
        left, right = mc.propagate(R, t, L), mc.propagate(R, t, M)
        close(left, power(R, L)@t)
        close(right, power(R, M)@t)
        D, K = left@right, left@H@right
        require(D > 0 and np.isfinite([D, K]).all())
        close(D, t@power(R, n)@t)
        close(K, t@H@power(R, n)@t)
        close(K, a*D-q*(t@power(R, n+1)@t))
        # Compare individual Poisson coefficients without summing the series.
        prob = math.exp(-beta*q)*(beta*q)**n/math.factorial(n)
        factor = math.exp(beta*(q-a))
        w = math.exp(-beta*a)*beta**n/math.factorial(n)
        v = power(G, n)@t
        close(factor*prob*np.array([D, K]), w*np.array([t@v, t@H@v]))


def records(trial, coeff, H, t, q, a, R):
    draws = [[2, 0, 1, 1], [0, 0, 0, 0], [1, 2, 0, 1], [0, 1, 2, 0]]
    beta, dt = .5, .125
    seed = [20261221, 991, trial]
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"synthetic.jsonl"
        with patch.object(mc.np.random, "PCG64") as pcg, \
                patch.object(mc.np.random, "Generator") as generator:
            poisson = generator.return_value.poisson
            poisson.side_effect = [np.array(r) for r in draws]
            s = mc.sample(path, trial, (991, beta, dt, 1, 3), coeff)
            pcg.assert_called_once_with(seed)
            generator.assert_called_once_with(pcg.return_value)
            require(poisson.call_count == len(draws))
            for call in poisson.call_args_list:
                close(call.args, (q*dt,))
                require(call.kwargs == {"size": 4})
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        require(len(rows) == len(draws))
        retained = []
        for i, (row, orders) in enumerate(zip(rows, draws)):
            L, M = sum(orders[:2]), sum(orders[2:])
            require(row[:4] == [i-1, orders, L, M])
            v = t.copy()
            for order in orders:
                v = np.linalg.matrix_power(R, order)@v
            expected = [t@v, t@H@v]
            close(row[4:], expected)
            if i:
                retained.append(expected)
        f = math.exp(beta*(q-a))
        dbar, kbar = np.mean(retained, axis=0)
        require(s["seed"] == seed and s["parity"] == 1-2*trial and s["layers"] == 4)
        close([s["rate"], s["shift"], s["absolute_prefactor"]], [q, a, f])
        close([s["D_reduced"], s["K_reduced"]], [dbar, kbar])
        close([s["Z"], s["K"], s["E"]], [f*dbar, f*kbar, kbar/dbar])
        close(s["H"], H)
        close(s["trial"], t)


def main():
    close([mc.HFIELD, mc.V0, mc.V1], [h, 9.5, 2.])
    U, F, X, C = physical()
    coeff = mc.interaction()
    u1, ua, ub, v = coeff
    close([u1, ua, v], [14*2/5, 21*2/5, -sqrt(21)*2/5])
    interaction = np.diag([0., u1, ua, ub])
    interaction[2, 3] = interaction[3, 2] = v
    d = np.kron(np.eye(5), np.ones((2, 1)))/sqrt(2)
    odd = []
    for i in range(5):
        replacement = d.copy()
        replacement[2*i+1, i] *= -1
        odd.append(np.linalg.det(replacement[states]))
    close(np.stack(odd)@np.stack(odd).T, np.eye(5))
    for trial, T in enumerate((np.linalg.det(d[states]), sum(odd)/sqrt(5))):
        p = 1-2*trial
        B = (C+p*X@C)/sqrt(2)
        close(B.T@B, np.eye(4))
        close(X@B, p*B)
        close(U@B, B@interaction)
        field = -h*np.array([[0, sqrt(5), 0, 0], [sqrt(5), 0, sqrt(8), 0],
                             [0, sqrt(8), 3*p, 0], [0, 0, 0, p]])
        close(F@B, B@field)
        H, t, q, a, R = unpack(mc.model(p, coeff))
        close(H, interaction+field)
        close((U+F)@B, B@H)
        close(T@T, 1.)
        close(X@T, p*T)
        close(B@t, T)
        close(t@t, 1.)
        require(np.all(t >= 0))
        powers(H, t, q, a, R)
        for rate in (.875*a, 1.125*a):
            powers(H, t, rate, a, (a*np.eye(4)-H)/rate)
        records(trial, coeff, H, t, q, a, R)


class TestSeries(unittest.TestCase):
    def test_full_validation(self):
        main()


if __name__ == "__main__":
    unittest.main()
