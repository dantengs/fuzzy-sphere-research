"""Nonphysical exterior-algebra oracle. No shell Hamiltonian or propagation."""
from itertools import combinations
from unittest import TestCase, main
import numpy as np
from estimator import measure


def exterior(d):
    return {idx: np.linalg.det(d[list(idx)]) for idx in combinations(range(6), 3)}


def remove(state, mode):
    return {tuple(k for k in idx if k != mode): (-1)**idx.index(mode)*v
            for idx, v in state.items() if mode in idx}


def inner(x, y):
    return sum(v.conjugate()*y.get(k, 0) for k, v in x.items())


def oracle(d, e, t, u):
    l, r = exterior(d), exterior(e)
    left, right = [[remove(state, i) for i in range(6)] for state in (l, r)]
    k = sum(t[i,j]*inner(left[i], right[j]) for i,j in np.ndindex(t.shape))
    for a,b,i,j in np.ndindex(u.shape):
        k += u[a,b,i,j]*inner(remove(left[2*a], 2*b+1), remove(right[2*i], 2*j+1))
    return inner(l, r), k


class PolynomialTests(TestCase):
    def test_slab_order_without_propagation(self):
        from unittest.mock import Mock, patch
        import sampler
        bare = np.arange(8*6*3).reshape(8, 6, 3)
        up = np.eye(9).reshape(9, 3, 3)
        down = up[::-1]
        draws = np.arange(72).reshape(2, 4, 9)
        stub = Mock()
        stub.standard_normal.return_value = draws
        markers = np.arange(1, 5)[:, None, None]*np.eye(6)
        with patch.multiple(sampler, H=0., BATCH=2), patch.object(
                sampler, 'expm', return_value=markers) as exponential:
            left, right = sampler.sample(stub, 2, 2., bare, up, down)
        stub.standard_normal.assert_called_once_with((2, 4, 9))
        slab = exponential.call_args.args[0]
        z = draws[0]+1j*draws[1]
        np.testing.assert_array_equal(slab[:, ::2, ::2], z.reshape(4, 3, 3))
        np.testing.assert_array_equal(slab[:, 1::2, 1::2], -z.conj()[:, ::-1].reshape(4, 3, 3))
        np.testing.assert_array_equal(np.concatenate([left, right]), markers[:, None]@bare)

    def test_complex_and_singular(self):
        rng = np.random.default_rng(7301)

        def noise(shape):
            return rng.normal(size=shape)+1j*rng.normal(size=shape)

        t, u = noise((6, 6)), noise((3,)*4)
        d, e = noise((2, 3, 6, 3)), noise((2, 3, 6, 3))
        # Rank two and one overlaps with nonzero insertions.
        d[0] = np.eye(6)[:, [0, 1, 4]]
        e[0, 0] = np.eye(6)[:, [0, 3, 4]]
        e[0, 1] = np.eye(6)[:, [2, 3, 4]]
        e[0, 2] = np.eye(6)[:, [2, 3, 5]]
        q = rng.normal(size=(3, 3))
        expected = np.empty((2, 2, 3, 3), complex)
        for b, i, j in np.ndindex(2, 3, 3):
            expected[b, :, i, j] = oracle(d[b, i], e[b, j], t, u)
        self.assertTrue(np.all(expected[0, 0] == 0))
        self.assertTrue(np.all(abs(expected[0, 1, :, :2]) > 0))
        np.testing.assert_allclose(measure(d, e, t, u, q), q.T@expected@q,
                                   rtol=1e-12, atol=1e-10)


if __name__ == '__main__':
    main()
