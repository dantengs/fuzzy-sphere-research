"""Synthetic algebra only. Run on allocated epyc9755 after review."""
import unittest
import numpy as np
from ground import sweep, local, summary


class Algebra(unittest.TestCase):
    def test_cuts(self):
        rng = np.random.default_rng(915)
        trial = np.linalg.qr(rng.normal(size=(6, 3)))[0]
        def layer(x):
            return np.eye(6)+.06*(x[0]+1j*x[1])
        for reverse in (False, True):
            # Replay decisions with direct products for short random matrices.
            seed = 10
            while (np.random.default_rng(seed).random()<.5) != reverse:
                seed += 1
            path = rng.normal(size=(8, 2, 6, 6))
            expected = path.copy()
            layers = list(map(layer, path))
            def product(seq):
                m = np.eye(6)
                for x in seq:
                    m = layer(x)@m
                return m
            def weight():
                return abs(np.linalg.det(trial.T@product(expected)@trial))
            replay = np.random.default_rng(seed)
            replay.random()
            for i in (range(7, -1, -1) if reverse else range(8)):
                old = expected[i].copy()
                w = weight()
                expected[i] = .6*old+.8*replay.standard_normal(old.shape)
                if replay.random()*w >= weight():
                    expected[i] = old
            _, (phase, logw, rho, _) = sweep(np.random.default_rng(seed), path,
                                             layers, layer, trial, .8, True)
            np.testing.assert_allclose(path, expected, atol=1e-13)
            r = product(expected[:4])@trial
            l = trial.T@product(expected[4:])
            np.testing.assert_allclose(phase*np.exp(logw), np.linalg.det(l@r))
            np.testing.assert_allclose(rho, r@np.linalg.inv(l@r)@l, atol=1e-12)

    def test_random_pair_insertion(self):
        rng = np.random.default_rng(917)
        l, r = rng.normal(size=(2, 6, 2))+1j*rng.normal(size=(2, 6, 2))
        s = l.conj().T@r
        u = rng.normal(size=(3, 3, 3, 3))
        rho = r@np.linalg.solve(s, l.conj().T)
        def pair(a):
            return (np.outer(a[::2, 0], a[1::2, 1])
                    -np.outer(a[::2, 1], a[1::2, 0]))
        exact = np.vdot(pair(l), np.einsum('abij,ij->ab', u, pair(r)))
        np.testing.assert_allclose(local(rho, u, 0)[0]*np.linalg.det(s), exact)

    def test_phase_ratio(self):
        rng = np.random.default_rng(919)
        z = rng.normal(size=(4096, 4))+1j*rng.normal(size=(4096, 4))
        z[:, 0] = np.exp(.6j*z[:, 0].real)
        m = z[:, :3].real.mean(0)
        r = summary(z, 256)
        np.testing.assert_allclose(r['value'][1:], m[1:]/m[0])
        blocks = z[:, :3].real.reshape(16, 256, 3).mean(1)
        loo = 16*m-blocks
        np.testing.assert_allclose(r['se'][1], np.sqrt(15)*np.std(loo[:, 1]/loo[:, 0]))


if __name__ == '__main__':
    unittest.main()
