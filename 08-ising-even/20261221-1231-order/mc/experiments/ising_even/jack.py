"""C++ delete-group jackknife binding and nonphysical comparison fixtures."""
import ctypes as ct
from functools import lru_cache
from pathlib import Path

import numpy as np


@lru_cache(maxsize=1)
def kernel():
    fn = ct.CDLL(str(Path(__file__).with_name("libjack.so").resolve())).jackknife
    f64 = np.ctypeslib.ndpointer(np.float64, flags=("C_CONTIGUOUS", "ALIGNED"))
    out = np.ctypeslib.ndpointer(np.float64, flags=("C_CONTIGUOUS", "ALIGNED", "WRITEABLE"))
    fn.argtypes = [ct.c_int64]*2+[f64]*4+[out]*7
    fn.restype = ct.c_int
    return fn


def summarize(beta, restore, g, k, gb, kb):
    """Inputs are weighted moments [group,stratum,row,column], one fixed beta."""
    data = (g, k, gb, kb)
    if (g.ndim != 4 or g.shape[2:] != (2, 2) or g.shape[0] < 3 or not g.shape[1]
            or any(x.shape != g.shape or x.dtype != np.float64 for x in data)
            or not np.isfinite([beta, restore]).all() or restore <= 0):
        raise ValueError("invalid jackknife dimensions, precision or scale")
    data = [np.require(x, requirements=["C", "A"]) for x in data]
    count, strata = g.shape[:2]
    raw = np.full((2, 2, 2), np.nan)
    cond = np.full((2, 2), np.nan)
    estimates = np.full((count+1, 9), np.nan)
    corrected = np.full_like(estimates, np.nan)
    bias, se = np.full((2, 9), np.nan)
    cov = np.full((9, 9), np.nan)
    rc = kernel()(count, strata, *data, raw, cond, estimates, corrected, bias, cov, se)
    if rc not in (0, 1):
        raise ArithmeticError("jackknife kernel failed")
    raw *= restore
    if not np.isfinite(raw).all() or (rc == 0 and not all(
            np.isfinite(x).all() for x in (cond, estimates, corrected, bias, cov, se))):
        raise ArithmeticError("invalid jackknife output")
    r, rm, b, bm = (None if np.isnan(c) else float(c) for c in cond.flat)
    rows = [None if np.isnan(x).all() else x.tolist() for x in estimates]
    result = dict(beta=float(beta), restore=float(restore), condition=b, raw_condition=r,
                  max_condition=bm, max_raw_condition=rm, G_abs=raw[0].tolist(),
                  K_abs=raw[1].tolist(), estimate=rows[0], leave_one=rows[1:],
                  se=None, bias=None, corrected=None, corrected_leave_one=None,
                  covariance=None, status="failed")
    if rc == 0:
        result.update(covariance=cov.tolist(), se=se.tolist(), bias=bias.tolist(),
                      corrected=corrected[0].tolist(), corrected_leave_one=corrected[1:].tolist(),
                      status="ok")
    return result


def check(reference):
    """Cross-check against direct deletions, math.fsum and SciPy/Decimal."""
    def compare(g, k, gb, kb, status="ok"):
        args = 0.5, 2., g, k, gb, kb
        actual, expected = summarize(*args), reference(*args)
        if actual.keys() != expected.keys() or actual["status"] != status:
            raise AssertionError("unexpected jackknife schema or status")
        for key, value in expected.items():
            if key == "status" or value is None:
                if actual[key] != value:
                    raise AssertionError("unexpected jackknife failure semantics")
            else:
                # The independent binary64 raw condition can lose O(eps*kappa).
                rtol = 2e-6 if "condition" in key else 2e-12
                np.testing.assert_allclose(actual[key], value, atol=2e-12, rtol=rtol)
        return actual

    # Unequal axes, variable off-diagonal entries and a nonorthogonal basis.
    i, j = np.indices((7, 5))
    g = np.empty((7, 5, 2, 2))
    g[..., 0, 0], g[..., 1, 1] = 2+i/8, 3-j/16
    g[..., 0, 1] = g[..., 1, 0] = (i-j)/8
    k = np.empty_like(g)
    k[..., 0, 0], k[..., 1, 1] = -2+i*j/8, 1-j/4
    k[..., 0, 1] = k[..., 1, 0] = (2*i+j)/16
    b = np.array([[1., -0.5], [0., 2.]])
    # Deliberate offset in the synthetic balanced pencil tests energy routing.
    compare(g, k, b.T@g@b, b.T@k@b+0.125*(b.T@g@b))
    # Ill-conditioned raw metric with known generalized roots.
    a = np.array([[1., 1.], [0., 2.**-12]])
    e = np.diag([-3., 2.])
    shape = (3, 1, 2, 2)
    eye = np.broadcast_to(np.eye(2), shape)
    test = compare(np.broadcast_to(a.T@a, shape), np.broadcast_to(a.T@e@a, shape),
                   eye, np.broadcast_to(e, shape))
    np.testing.assert_allclose(test["estimate"][6:], [-3., 2., 5.], rtol=1e-14)
    compare(eye, -eye, eye, -eye)
    z = -eye.copy()
    z[..., 0, 1] = z[..., 1, 0] = 2.**-38
    compare(eye, z, eye, z)
    # A naive binary64 or long-double stratum sum would lose the middle term.
    x = np.broadcast_to(np.eye(2), (4, 3, 2, 2))
    y = x*np.array([2.**80, 1., -2.**80])[None, :, None, None]
    compare(x, y, x, y)
    # Singular only when *both* contributing groups are deleted. No rescue
    # from the other basis, and full and leave-one rows must be retained.
    singular = x.copy()
    singular[2:, :, 1, 1] = 0
    compare(singular, x, x, x, "failed")
    compare(x, x, singular, x, "failed")
    for small in (0., -1., 1e-10):
        bad = x.copy()
        bad[..., 1, 1] = small
        failed = summarize(0., 1., bad, x, x, x)
        if failed["status"] != "failed" or failed["estimate"] is not None:
            raise AssertionError("invalid raw metric accepted")
    for value in (np.nan, np.inf, 1.):
        bad = x.copy()
        bad[0, 0, 1, 0] = value
        try:
            summarize(0., 1., x, x, x, bad)
        except ArithmeticError:
            continue
        raise AssertionError("invalid moment accepted")
    for bad in (x[:2], x[:, :0], x.astype(np.float32), x[..., :1]):
        try:
            summarize(0., 1., bad, bad, bad, bad)
        except ValueError:
            continue
        raise AssertionError("invalid ABI input accepted")
