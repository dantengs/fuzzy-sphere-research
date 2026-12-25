"""Numerical checks only. No spectrum or physical reference files required."""
import contextlib
import io
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import svd_retry as sr


def call(a):
    return sr.checked_svd(a, full_matrices=False, overwrite_a=True)


class Retry(unittest.TestCase):
    def test_success(self):
        a = np.arange(48.).reshape(6,8)
        with patch.object(sr,"svd",wraps=sr.svd) as driver:
            result = call(a)
            self.assertEqual(driver.call_count,1)
            self.assertFalse(driver.call_args.kwargs["overwrite_a"])
        for x,y in zip(result,sr.svd(a,full_matrices=False)):
            np.testing.assert_array_equal(x,y)

    def test_recovery(self):
        driver = sr.svd
        def fail_once(a, **kw):
            self.assertFalse(kw["overwrite_a"])
            if kw["lapack_driver"] == "gesdd":
                raise np.linalg.LinAlgError("no convergence")
            self.assertEqual(kw["lapack_driver"], "gesvd")
            return driver(a, **kw)
        with patch.object(sr,"svd",side_effect=fail_once):
            for a in (np.zeros((7,4)),np.asfortranarray(np.arange(63.).reshape(7,9)),
                      np.diag([1.,1.,1e-10,1e-18,0.])):
                unchanged = a.copy()
                with contextlib.redirect_stdout(io.StringIO()) as log:
                    u,s,v = call(a)
                self.assertIn("SVD_RECOVERED",log.getvalue())
                np.testing.assert_array_equal(a,unchanged)
                np.testing.assert_allclose((u*s)@v,a,atol=1e-12)
                np.testing.assert_allclose(s,driver(a,compute_uv=False),atol=1e-12)

    def test_loud_failure(self):
        bad = np.eye(2)
        with self.assertRaises(ValueError):
            call(np.array([[np.nan]]))
        with contextlib.redirect_stdout(io.StringIO()):
            for fallback in (np.linalg.LinAlgError(),(bad,np.zeros(2),bad),
                             (bad,np.array([1.,np.nan]),bad)):
                with patch.object(sr,"svd",side_effect=[np.linalg.LinAlgError(),fallback]):
                    with self.assertRaises(np.linalg.LinAlgError):
                        call(bad)


if __name__=="__main__":
    unittest.main()
