"""Check complete sector assembly against the original weighted products."""
from collections import Counter

import numpy as np

from verify_join import native_advance


def test_advance():
    stats = Counter()
    form = native_advance(stats)
    rng = np.random.default_rng(122323)
    # Different column slices of the same base must remain distinct.
    r = rng.normal(size=(13, 16))
    a, b = r[:, :8], r[:, 8:]
    mat = rng.normal(size=(8, 7))
    for reverse in (False, True):
        m = mat.T if reverse else mat
        block = form({0: [(0, a, m, .5), (1, a, m, .75), (0, b, m, -.25),
                          (0, a, m, .125)]},
                     {0: slice(0, 7), 1: slice(7, 14)}, 13, 14, reverse)
        expected = np.hstack((.625*(a @ mat)-.25*(b @ mat), .75*(a @ mat)))
        np.testing.assert_allclose(block, expected, atol=1e-13, rtol=0.)
    assert stats["half_L_products"] == stats["half_R_products"] == 4
    assert stats["half_L_distinct"] == stats["half_R_distinct"] == 2
    # Single products wider than the per-thread scratch must fall back.
    w = (1 << 18)+1
    assert form({0: [(0, np.ones((1, 1)), np.ones((1, w)), 1.)]},
                {0: slice(0, w)}, 1, w, False) is None
    assert stats["half_fallback"] == 1


if __name__ == "__main__":
    test_advance()
    print("native sector assembly, views and fallback checks passed")
