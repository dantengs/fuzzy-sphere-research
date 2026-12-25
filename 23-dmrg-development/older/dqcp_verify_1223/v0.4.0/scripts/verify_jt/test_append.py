"""Small independent checks of structural zeros, tube splitting and cancellation."""
from collections import defaultdict

import numpy as np

from spin_dmrg.jt_verify import packed_append


def test_append():
    rng = np.random.default_rng(6543)
    h, w = 5, 7
    left, right = defaultdict(list), defaultdict(list)
    # Two row groups on the left, one on the right. Key 1 and key 2
    # interfere strongly, even with a width limit of one. Include an
    # unmatched key that cannot reach the opposite tensor.
    a = rng.normal(size=(h, 2))
    b = rng.normal(size=(w, 2))
    u = rng.normal(size=(h, 1))
    v = rng.normal(size=(w, 1))
    for branch, key, l, r, scale in ((0, 0, a, b, 1.), (1, 1, a, b, 9.),
                                      (1, 2, a, b, -8.), (1, 3, u, v, 1.e-6)):
        k = (branch, key)
        left[k] = [(0, l[:2], np.eye(l.shape[1]), 1.),
                   (1, l[2:], np.eye(l.shape[1]), 1.)]
        right[k] = [(0, r, np.eye(r.shape[1]), scale)]
    left[(0, 10)] = left[(0, 0)]
    dense = a @ b.T
    expected = np.column_stack((dense.ravel(), (dense + 1.e-6*u @ v.T).ravel()))
    for words in (1, 12, 88, 2048):
        empty = np.empty((0, 2))
        acc = packed_append(empty, left, right, words=words)
        np.testing.assert_allclose(acc.T @ acc, expected.T @ expected, atol=1e-12, rtol=1e-13)
        np.testing.assert_allclose(np.linalg.norm(acc[:, 1]-acc[:, 0]),
                                   1.e-6*np.linalg.norm(u @ v.T), atol=3e-13, rtol=0.)
        # Include both single-branch cases, the one-row QR, and multiple sectors.
        for branch in (0, 1):
            key = (branch, 0)
            single = {key: [(0, np.ones((1, 1)), np.ones((1, 1)), 2.)]}
            first = packed_append(empty, single, single, words=words)
            both = packed_append(first, left, right, words=words)
            gram = expected.T @ expected
            gram[branch, branch] += 16.
            np.testing.assert_allclose(both.T @ both, gram, atol=1e-12, rtol=1e-13)
        assert packed_append(acc, left, {}) is acc


if __name__ == "__main__":
    test_append()
    print("append, single branch and near-cancellation checks passed")
