"""Cold small-N check. No archived fields, energies or boundary files are read."""
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "sector_abs_20261213"))
import kernels as k
import sample
from audit import minors


def main():
    assert k.REF.resolve() == (HERE.parent / "reference").resolve()
    with TemporaryDirectory() as tmp:
        # Keep generated ED fixtures away from the archived runs.
        k.OUT = Path(tmp)
        n = 3
        k.make(n)
        rep = k.representation(n)
        step = k.QuadratureStrang2(n, k.G, 0.04, backend="numba")
        rng = np.random.default_rng(2026121366)
        u = np.tile(np.eye(2 * n, dtype=complex), (4, 1, 1))
        np.testing.assert_allclose(k.weights(u, rep), 1, atol=1e-11, rtol=0)
        for _ in range(16):
            u = step.layer(rng.normal(size=(len(u), step.n_fields))) @ u
        with np.load(k.OUT / "boundary_3.npz") as boundary:
            mat = minors([int(x) for x in boundary["basis"]], n, u)
            ref = []
            for key in k.KEYS:
                v = boundary[key]
                ref.append(np.einsum("bi,abc,ci->a", v, mat, v) / v.shape[1])
        ref = np.stack(ref, axis=1)
        err = np.max(abs(k.weights(u, rep) - ref) / np.maximum(1., abs(ref)))
        assert err < 1.e-8, err
        sample.TIMES = (.16, .32, .64)
        spec = (n, .04, 16, 0)
        _, est, diag = sample.runjob(spec)
        _, again, diag2 = sample.runjob(spec)
        assert np.isfinite(est).all() and np.isfinite(diag).all()
        np.testing.assert_array_equal(est, again)
        np.testing.assert_array_equal(diag, diag2)
        assert np.all(est[..., 2] > 0)
        np.testing.assert_allclose(est[..., 0], est[..., 2] - 2 * est[..., 5],
                                   atol=1.e-9, rtol=1.e-9)
        print(f"N=3 | normalized overlap error {err:.3g} | identical SMC replay")


if __name__ == "__main__":
    main()
