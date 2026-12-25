"""Validation only. No eigensolver or reference input."""
from itertools import combinations
import unittest

import numpy as np
import onegap as mc
from physics import channels, projectors


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-9, rtol=2e-9)


BASIS = np.array(list(combinations(range(10), 5)))


def annihilation(n):
    source = list(combinations(range(10), n))
    dest = {s: i for i, s in enumerate(combinations(range(10), n-1))}
    c = np.zeros((10, len(dest), len(source)))
    for j, s in enumerate(source):
        for k, a in enumerate(s):
            c[a, dest[s[:k]+s[k+1:]], j] = (-1)**k
    return c


def assembled():
    # Independent pair projectors as polynomials of total angular momentum.
    eye = np.eye(5)
    plus = np.diag(np.sqrt([4., 6., 6., 4.]), -1)
    p = np.kron(plus, eye)+np.kron(eye, plus)
    m = np.diag(np.arange(5.)-2)
    z = np.kron(m, eye)+np.kron(eye, m)
    j2 = z@z+(p@p.T+p.T@p)/2
    u = np.zeros_like(j2)
    for target, strength in [(20, 9.5), (12, 2.)]:
        proj = np.eye(25)
        for other in (0, 2, 6, 12, 20):
            if other != target:
                proj = proj@(j2-other*np.eye(25))/(target-other)
        u += strength*proj
    c = annihilation(5)
    d = annihilation(4)
    pair = np.stack([b@a for a in c[::2] for b in d[1::2]])
    x = sum(a.T@b for a, b in zip(c[::2], c[1::2]))
    interaction = pair.reshape(25, -1)
    h = pair.reshape(-1, len(BASIS)).T@(u@interaction).reshape(-1, len(BASIS))
    # Gaussian generator, restoring the integrated identity constant.
    a, b, scalar = channels(projectors(5, 9.5, 2.))
    def lift(mats, ops):
        return np.einsum('rai,akp,ikq->rpq', mats, ops, ops, optimize=True)
    up, down = lift(a, c[::2]), lift(b, c[1::2])
    gen = (up-down)@(up-down)
    gen[1:] -= (up+down)[1:]@(up+down)[1:]
    close(-gen.sum(0)/4+5*scalar*np.eye(len(h))/4, h)
    return h-3.160*(x+x.T)


def ket(q):
    return np.linalg.det(q[BASIS])


def direct_trial(d, odd):
    if not odd:
        return [d]
    spin = np.diag([1., -1.])
    terms = []
    for i in range(5):
        a = d.copy()
        a[2*i:2*i+2] = spin@a[2*i:2*i+2]
        terms.append(a)
    return terms


class Physical(unittest.TestCase):
    def test_paths(self):
        h = assembled()
        model = mc.ground.model(2., 3.160, .025)
        d, layer = model[:2]
        for odd in (False, True):
            trial = direct_trial(d, odd)
            def state(m):
                return sum(ket(m@a) for a in trial)/np.sqrt(len(trial))
            t = state(np.eye(10))
            close(t@t, 1.)
            close(state(np.kron(np.eye(5), [[0, 1], [1, 0]])), (-1)**odd*t)
            # Orthogonal components give singular cross overlaps at identity.
            if odd:
                start = mc.odd_trial(d)
                close(mc.insertion(start, start), [1., t@h@t, 0.])
            for reverse in (False, True):
                seed = 8100
                while (np.random.default_rng(seed).random() < .5) != reverse:
                    seed += 1
                rng = np.random.default_rng(seed)
                rng.random()
                path = np.random.default_rng(8102).normal(size=(20, 2, 25))
                expected = path.copy()
                layers = list(map(layer, path))
                replay = layers.copy()

                def product(seq):
                    m = np.eye(10)
                    for b in seq:
                        m = b@m
                    return m

                def modulus():
                    return abs(t@state(product(replay)))

                accepted = 0
                for i in (range(19, -1, -1) if reverse else range(20)):
                    old = modulus()
                    x = .6*expected[i]+.8*rng.standard_normal((2, 25))
                    replay[i] = layer(x)
                    if rng.random()*old < modulus():
                        accepted += 1
                        expected[i] = x
                    else:
                        replay[i] = layers[i]
                rate, obs = mc.sweep(odd, np.random.default_rng(seed), path,
                                     layers, model, True)
                close(path, expected)
                close(rate, accepted/20)
                r = state(product(replay[:10]))
                l = state(product(replay[10:]).conj().T)
                w = np.vdot(l, r)
                close(obs, [w/abs(w), np.vdot(l, h@r)/abs(w), np.log(abs(w))])


if __name__ == '__main__':
    unittest.main()
