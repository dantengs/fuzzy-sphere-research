"""test_vector.py — independent signed validation, synthetic RNG only.

Source-only draft. No execution, spectral solutions or reference inputs.
"""
import json
import math
import sys
import unittest
import warnings
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

import test_series as signed
import vector as mc
from test_series import close

sqrt = math.sqrt
h, V0, V1 = 3.160, 9.5, 2.0
STAGES = {
    "pilot": (401, .5, .025, 64, 512),
    "warm": (402, .5, .025, 128, 512),
    "middle": (403, 1., .025, 128, 512),
    "long": (404, 2., .025, 128, 512),
    "fine": (405, 2., .0125, 128, 512),
}


def physical():
    # Signed ordered-pair interaction via orbital Casimir projectors.
    # Do not call signed.main() or construct scalar measurements.
    U, field, X, _ = signed.physical()
    states = signed.states
    c = signed.annihilation(5)
    k = (states % 2).sum(1)
    M = (states // 2 - 2).sum(1)
    m = np.arange(5.) - 2
    S = sum(d.T @ u for u, d in zip(c[::2], c[1::2]))
    J = sum(sqrt((4-i)*(i+1)) * c[2*i+2+s].T @ c[2*i+s]
            for i in range(4) for s in range(2))
    close(field, -h*(S+S.T))

    # Weight multiplicity difference counts L=1 at fixed down count.
    multiplicities = [
        sum((k == i) & (M == 1)) - sum((k == i) & (M == 2))
        for i in range(6)
    ]
    close(multiplicities, [0, 1, 2, 2, 1, 0])

    # Expand the five in-place replacements as signed determinants.
    plus = np.kron(np.eye(5), np.ones((2, 1))) / sqrt(2)
    determinants = []
    for i in range(5):
        d = plus.copy()
        d[2*i+1, i] *= -1
        determinants.append(np.linalg.det(d[states]))
    determinants = np.stack(determinants)
    close(determinants @ determinants.T, np.eye(5))
    trial = m @ determinants / sqrt(10)

    # Independent occupation-string expansion, with no determinant signs
    # needed for singly occupied orbitals in ascending creation order.
    direct = np.zeros(len(states))
    for j, state in enumerate(states):
        if len(set(state // 2)) == 5:
            direct[j] = -2*sum(m[i//2] for i in state if i % 2)
    direct /= sqrt(10)*sqrt(32)
    close(trial, direct)
    close(trial @ trial, 1.)
    close(X @ trial, -trial)

    # Fix the first two axes from the coherent trial and signed ladder.
    A1 = 2*sqrt(2)*np.where(k == 1, trial, 0.)
    A2 = S @ A1 / sqrt(3)
    close(S.T @ A1, 0.)
    close(S @ A2, -2*X @ A2)
    close(A2, 2*sqrt(2/3)*np.where(k == 2, trial, 0.))

    # Determine the third axis from signed interaction leakage alone.
    # This determines the coupling sign without assuming either formula.
    u1 = A1 @ U @ A1
    ua = A2 @ U @ A2
    residual = U @ A2 - ua*A2
    magnitude = sqrt(residual @ residual)
    if not magnitude > 0:
        raise AssertionError("Missing interaction link")
    B2 = -residual / magnitude
    ub = B2 @ U @ B2
    v = B2 @ U @ A2
    close(v, -magnitude)
    close(k*B2, 2*B2)
    close(S.T @ B2, 0.)
    close(S @ B2, X @ B2)

    # Independent wedge gauge via the down-particle orbital Casimir.
    # On two down particles its allowed J(J+1) values are 12 and 2.
    Jd = sum(sqrt((4-i)*(i+1))*c[2*i+3].T @ c[2*i+1]
             for i in range(4))
    Md = np.sum((states//2-2)*(states % 2), axis=1)
    C2d = Md**2*A2 + (Jd.T @ (Jd @ A2) + Jd @ (Jd.T @ A2))/2
    P3A = (C2d-2*A2)/10
    P1A = A2-P3A
    close([P3A @ P3A, P1A @ P1A, P3A @ P1A],
          [14/15, 1/15, 0.])
    close(B2, P3A/sqrt(14)-sqrt(14)*P1A)

    # Resolve the disputed coefficient by signed assembly first.
    # For a singly occupied two-down string {r,s}, the diagonal-string
    # action on T_rs=m_r+m_s is
    # (u1+g-gX-2*(U_rsrs-U_rssr))*T_rs.
    # g-gX=14*V1/5 and the wedge expectation of P3 is 14/15.
    close(u1, (3*V0+7*V1)/5)
    close(U @ A2, (u1+14*V1/5)*A2-2*V1*P3A)
    close([ua-u1, v], [14*V1/15, -2*sqrt(14)*V1/15])

    C = np.column_stack((A1, A2, B2))
    W = np.column_stack((C, X @ C))
    close(W.T @ W, np.eye(6))
    close(M[:, None]*W, 0.)
    close(J.T @ (J @ W), 2*W)
    close(M*trial, 0.)
    close(J.T @ (J @ trial), 2*trial)

    B = (C-X @ C)/sqrt(2)
    close(B.T @ B, np.eye(3))
    close(X @ B, -B)
    t = np.array([1., sqrt(3), 0.])/2
    close(B @ t, trial)
    close(B.T @ trial, t)

    interaction = np.array([[u1, 0., 0.],
                            [0., ua, v],
                            [0., v, ub]])
    kinetic = -h*np.array([[0., sqrt(3), 0.],
                           [sqrt(3), 2., 0.],
                           [0., 0., -1.]])
    close(U @ B, B @ interaction)
    close(field @ B, B @ kinetic)
    close(B.T @ U @ B, interaction)
    close(B.T @ field @ B, kinetic)
    H = interaction+kinetic
    close((U+field) @ B, B @ H)
    return (u1, ua, ub, v), H, t, B, U+field, trial


def reduced():
    # Independent ordered-pair construction and explicit wedge generators.
    pairs = list(combinations(range(5), 2))
    m = np.arange(5.)-2
    p4, p3 = np.zeros((2, 25, 25))
    for total in range(9):
        y = np.array([
            sqrt(math.comb(4, i)*math.comb(4, j))
            if i+j == total else 0.
            for i in range(5) for j in range(5)
        ])
        z = y*np.array([i-j for i in range(5) for j in range(5)])
        for P, x in ((p4, y), (p3, z)):
            if x @ x:
                P += np.outer(x, x)/(x @ x)
    U = (V0*p4+V1*p3).reshape(5, 5, 5, 5)
    W = np.zeros((10, 25))
    F = np.zeros((5, 5, 10, 10))
    for col, pair in enumerate(pairs):
        r, s = pair
        W[col, 5*r+s], W[col, 5*s+r] = 1., -1.
        for pos, j in enumerate(pair):
            other = pair[1-pos]
            for i in range(5):
                if i != other:
                    row = pairs.index(tuple(sorted((i, other))))
                    F[i, j, row, col] = (-1)**(pos+int(i > other))
    P3 = W @ p3 @ W.T / 2
    close(P3 @ P3, P3)
    close(np.trace(P3), 7.)
    T = np.diag([m[r]+m[s] for r, s in pairs])
    A = -T/sqrt(30)
    B = A @ (P3/sqrt(14)-sqrt(14)*(np.eye(10)-P3))
    close([np.sum(A*A), np.sum(B*B), np.sum(A*B)], [1., 1., 0.])
    g = (9*V0+7*V1)/5

    def apply(C):
        out = 2*g*C
        for a, b, i, j in zip(*np.nonzero(U)):
            out -= U[a, b, i, j]*(F[b, j] @ C @ F[a, i])
        return out

    u1 = g-sum(m[i]*m[j]*U[i, j, j, i]
               for i in range(5) for j in range(5))/10
    UA, UB = apply(A), apply(B)
    ua, ub, v = np.sum(A*UA), np.sum(B*UB), np.sum(B*UA)
    close(UA, ua*A+v*B)
    close(UB, v*A+ub*B)
    Q = T @ (np.eye(10)-P3)/sqrt(2)
    close(np.sum(Q*Q), 1.)
    close(15*np.sum(Q*apply(Q)), ua+14*ub-2*sqrt(14)*v)
    return u1, ua, ub, v


def exact_norm(G, beta):
    rows = [[Fraction(float(x)) for x in row] for row in G]
    threshold = Fraction(beta)*max(map(sum, rows))
    b = 1
    while b < threshold:
        b *= 2
    w = [Fraction(1)]*3
    for _ in range(b):
        w = [sum(x*y for x, y in zip(row, w)) for row in rows]
    return b, max(w)


def pair(H, t, w, label):
    selected = np.zeros(3)
    if label == 0:
        selected[0] = w[0]
    else:
        selected[1:] = w[1:]
    return 2*np.array([t @ selected, t @ H @ selected])


def scripted(index, layers):
    orders = np.zeros(layers, dtype=np.int64)
    if index % 5:
        orders[0] = index % 3
        orders[layers//2-1] = 1
        orders[layers//2] = (index+1) % 4
        orders[-1] = 2
    return orders, index % 2


class Scripted:
    def __init__(self, case, config, q):
        self.case = case
        _, beta, dt, discard, keep = config
        self.layers, self.lam = int(beta/dt), q*dt
        self.index, self.stop, self.pending = -discard, keep, None

    def poisson(self, lam, *, size):
        self.case.assertIsNone(self.pending)
        self.case.assertLess(self.index, self.stop)
        self.case.assertEqual((lam, size), (self.lam, self.layers))
        orders, self.pending = scripted(self.index, size)
        return orders

    def integers(self, high):
        self.case.assertEqual(high, 2)
        self.case.assertIsNotNone(self.pending)
        label, self.pending = self.pending, None
        self.index += 1
        return np.int64(label)


class TestVector(unittest.TestCase):
    def test_signed_physics(self):
        expected, H0, t0, B, full, trial = physical()
        close(reduced(), expected)
        coeff = mc.interaction()
        close(coeff, expected)
        self.assertEqual(list(mc.STAGES.items()), list(STAGES.items()))
        for beta in (.5, 1., 2.):
            H, t, _, _, _ = mc.model(coeff, beta)
            self.assertEqual(H.shape, (3, 3))
            self.assertEqual(t.shape, (3,))
            np.testing.assert_array_equal(H, H.T)
            close(H, H0)
            close(t, t0)
            close(B @ t, trial)
            close(full @ B, B @ H)
            close(B.T @ full @ B, H)
            self.assertTrue(H[0, 1] < 0 and H[1, 2] < 0)
            self.assertEqual(H[0, 2], 0.)
            self.assertTrue(np.all(t[:2] > 0) and t[2] == 0.)

    def test_rate_and_moments(self):
        coeff = mc.interaction()
        power = np.linalg.matrix_power
        for beta in (.5, 1., 2.):
            H, t, q, R, b = mc.model(coeff, beta)
            a = float(max(H.diagonal()))
            G = a*np.eye(3)-H
            self.assertTrue(np.all(G >= 0))
            expected_b, norm = exact_norm(G, beta)
            self.assertIs(type(b), int)
            self.assertEqual(b, expected_b)
            self.assertEqual(mc.block_rate(G, beta), (q, b))
            self.assertTrue(math.isfinite(q) and q >= sys.float_info.min)
            self.assertGreaterEqual(Fraction(float(q))**b, norm)
            self.assertLess(Fraction(math.nextafter(q, 0.))**b, norm)
            np.testing.assert_array_equal(R, G/q)
            np.testing.assert_array_equal(R > 0, G > 0)
            self.assertTrue(np.all(R[:, :2].sum(axis=1) > 0))
            c = H @ t
            self.assertLess(c[2], 0.)
            for left, right in ((0, 0), (1, 0), (0, 2),
                                (3, 4), (b, 1)):
                n = left+right
                x, y = power(R, left) @ t, power(R, right) @ t
                w = power(R, n) @ t
                self.assertTrue(np.all(w[:2] > 0))
                self.assertEqual(bool(w[2] > 0), bool(n))
                observed = []
                for label in range(2):
                    D, K = mc.moments(R, t, c, n, label)
                    self.assertTrue(D > 0 and math.isfinite(K))
                    close([D, K], pair(H, t, w, label))
                    observed.append((D, K))
                if n:
                    self.assertLess(c[2]*w[2], 0.)
                    close(observed[1][1]-2*c[1]*w[1], 2*c[2]*w[2])
                else:
                    close([row[0] for row in observed], [.5, 1.5])
                    close(observed[1][1], 2*c[1]*t[1])
                D, K = np.mean(observed, axis=0)
                close([D, K], [t @ w, t @ H @ w])
                close([D, K], [x @ y, x @ H @ y])
                next_D = np.mean([
                    mc.moments(R, t, c, n+1, j)[0] for j in range(2)
                ])
                close(K, a*D-q*next_D)

                # Individual coefficients only, no complete-order sum.
                if n <= 7:
                    prob = math.exp(-beta*q)*(beta*q)**n/math.factorial(n)
                    factor = math.exp(beta*(q-a))
                    z = power(G, n) @ t
                    weight = math.exp(-beta*a)*beta**n/math.factorial(n)
                    close(factor*prob*np.array([D, K]),
                          weight*np.array([t @ z, t @ H @ z]))

        for x in (1., 2., math.nextafter(2., math.inf)):
            G = x*np.eye(3)
            self.assertEqual(mc.block_rate(G, 1.),
                             (x, exact_norm(G, 1.)[0]))
        # Exact row sum exceeds 2 even though binary64 addition rounds to 2.
        G = np.diag([2., 1., 1.])
        G[0, 1] = G[1, 0] = 2.**-54
        q, b = mc.block_rate(G, 1.)
        expected_b, norm = exact_norm(G, 1.)
        self.assertEqual(b, expected_b)
        self.assertGreaterEqual(Fraction(float(q))**b, norm)
        self.assertLess(Fraction(math.nextafter(q, 0.))**b, norm)

    def test_scripted_records(self):
        coeff = mc.interaction()
        for stage, config in STAGES.items():
            stream, beta, dt, discard, keep = config
            H, t, q, R, b = mc.model(coeff, beta)
            a = float(max(H.diagonal()))
            rng = Scripted(self, config, q)
            layers = rng.layers
            token = object()
            seed = [20261221, stream, 2]
            with self.subTest(stage=stage), TemporaryDirectory() as tmp:
                root = Path(tmp)/"synthetic"
                with patch.object(np.random, "PCG64",
                                  return_value=token) as pcg, \
                        patch.object(np.random, "Generator",
                                     return_value=rng) as generator, \
                        warnings.catch_warnings(), np.errstate(all="raise"):
                    mc.main(stage, root)
                pcg.assert_called_once_with(seed)
                generator.assert_called_once_with(token)
                self.assertEqual(rng.index, keep)
                self.assertIsNone(rng.pending)
                self.assertEqual({p.name for p in root.iterdir()},
                                 {"vector.jsonl", "summary.json"})
                summary = json.loads((root/"summary.json").read_text())
                metadata = dict(
                    method="vector-v1", stage=stage, stream=stream,
                    N=5, Ne=5, h=h, V0=V0, V1=V1, beta=beta,
                    dt=dt, discard=discard, keep=keep, rng="PCG64",
                    python=sys.version, numpy=np.__version__,
                    raw_moments="reduced", summary_Z_K="absolute",
                    columns=["index", "orders", "left", "right",
                             "label", "D", "K"])
                self.assertEqual(set(summary), set(metadata) | {"vector"})
                for key, value in metadata.items():
                    self.assertEqual(summary[key], value)
                    self.assertIs(type(summary[key]), type(value))

                rows = (root/"vector.jsonl").read_text().splitlines()
                self.assertEqual(len(rows), discard+keep)
                retained = []
                for index, line in enumerate(rows, -discard):
                    row = json.loads(line)
                    orders, label = scripted(index, layers)
                    orders = orders.tolist()
                    half = layers//2
                    L, M = sum(orders[:half]), sum(orders[half:])
                    self.assertEqual(len(row), 7)
                    self.assertEqual(row[:5], [index, orders, L, M, label])
                    self.assertTrue(all(type(row[j]) is int
                                        for j in (0, 2, 3, 4)))
                    self.assertTrue(all(type(x) is int for x in row[1]))
                    self.assertTrue(all(type(x) is float for x in row[5:]))
                    w = t.copy()
                    for order in orders:
                        for _ in range(order):
                            w = R @ w
                    expected = pair(H, t, w, label)
                    close(row[5:], expected)
                    if index >= 0:
                        retained.append(expected)

                self.assertEqual(len(retained), keep)
                d, k = np.mean(retained, axis=0)
                factor = math.exp(beta*(q-a))
                s = summary["vector"]
                exact = dict(seed=seed, parity=-1, L=1, M=0,
                             layers=layers, block_power=b,
                             rate=float(q), shift=a,
                             absolute_prefactor=factor)
                self.assertEqual(set(s), set(exact) | {
                    "H", "trial", "D_reduced", "K_reduced", "Z", "K", "E"
                })
                for key, value in exact.items():
                    self.assertEqual(s[key], value)
                    self.assertIs(type(s[key]), type(value))
                self.assertTrue(all(type(x) is int for x in s["seed"]))
                self.assertIs(type(s["H"]), list)
                self.assertIs(type(s["trial"]), list)
                self.assertEqual(len(s["H"]), 3)
                self.assertEqual(len(s["trial"]), 3)
                for row in s["H"]:
                    self.assertIs(type(row), list)
                    self.assertEqual(len(row), 3)
                    self.assertTrue(all(type(x) is float for x in row))
                self.assertTrue(all(type(x) is float for x in s["trial"]))
                close(s["H"], H)
                close(s["trial"], t)
                for key in ("D_reduced", "K_reduced", "Z", "K", "E"):
                    self.assertIs(type(s[key]), float)
                close([s["D_reduced"], s["K_reduced"]], [d, k])
                close([s["Z"], s["K"], s["E"]],
                      [factor*d, factor*k, k/d])

    def test_fail_closed(self):
        coeff = mc.interaction()
        H, t, q, R, _ = mc.model(coeff, .5)
        c = H @ t
        for G in (-np.eye(3), np.full((3, 3), math.nan), np.eye(4),
                  np.eye(3, dtype=np.float32), np.eye(3, dtype=np.int64),
                  np.triu(np.ones((3, 3)))):
            with self.assertRaises(ValueError):
                mc.block_rate(G, .5)
        with self.assertRaises(ValueError):
            mc.block_rate(np.eye(3), .25)
        with self.assertRaises(ArithmeticError):
            mc.block_rate(np.zeros((3, 3)), .5)
        # Rate certification permits zero rows and disconnected support.
        # The physical model separately requires propagated trial support.
        sparse = np.diag([1., 0., 0.])
        self.assertEqual(mc.block_rate(sparse, .5), (1., 1))
        for n, j in ((-1, 0), (True, 0), (1, -1), (1, 2), (1, False)):
            with self.assertRaises(ValueError):
                mc.moments(R, t, c, n, j)
        for bad in (np.zeros_like(R), np.diag([1., 1., 0.])):
            with self.assertRaises(ArithmeticError):
                mc.moments(bad, t, c, 1, 0)
        with self.assertRaises(ArithmeticError):
            mc.moments(R, t, np.full(3, math.nan), 0, 0)
        self.assertEqual(mc.moments(R, t, np.zeros(3), 0, 0)[1], 0.)

        config = STAGES["pilot"]
        for malformed in (False, True):
            rng = Scripted(self, config, q)
            original = rng.poisson

            def draw(lam, *, size):
                orders = original(lam, size=size)
                if malformed:
                    orders[0] = -1
                return orders

            with self.subTest(malformed=malformed), TemporaryDirectory() as tmp:
                path = Path(tmp)/"failure.jsonl"
                with patch.object(np.random, "PCG64", return_value=object()), \
                        patch.object(np.random, "Generator", return_value=rng), \
                        patch.object(rng, "poisson", side_effect=draw), \
                        patch.object(mc, "moments",
                                     side_effect=ArithmeticError) as moments:
                    with self.assertRaises(ArithmeticError):
                        mc.sample(path, config, coeff)
                    if malformed:
                        moments.assert_not_called()
                    else:
                        moments.assert_called_once()
                    with self.assertRaises(ValueError):
                        mc.sample(path, (401, .5, .025, 0, 1), coeff)

                index = -config[3]
                orders, label = scripted(index, rng.layers)
                if malformed:
                    orders[0] = -1
                orders = orders.tolist()
                half = rng.layers//2
                self.assertEqual(rng.index, index+1)
                self.assertIsNone(rng.pending)
                left = None if malformed else sum(orders[:half])
                right = None if malformed else sum(orders[half:])
                self.assertEqual(json.loads(path.read_text()),
                                 [index, orders, left, right,
                                  label, None, None])


if __name__ == "__main__":
    unittest.main()
