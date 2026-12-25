"""Discovery entrypoint for the original deterministic Python checks."""
import os
import sys
import unittest
import warnings
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

import numpy as np


ROOT = Path(__file__).resolve().parents[1]


def reject_real_stream(*args, **kwargs):
    raise AssertionError("Legacy checks require scripted generators")


@contextmanager
def reference_only():
    with patch.object(sys, "path", [str(ROOT), *sys.path]), \
            patch.dict(os.environ, ISING_MC_BACKEND="python"), \
            patch.object(np.random, "PCG64", reject_real_stream), \
            warnings.catch_warnings(), np.errstate(all="raise"):
        yield


class ReferenceSuite(unittest.TestSuite):
    def run(self, result, debug=False):
        with reference_only():
            return super().run(result, debug)


def load_tests(loader, standard_tests, pattern):
    with reference_only():
        import test_series
        import test_boundary
        import test_vector
        for module in (test_series, test_boundary, test_vector,
                       test_series.mc, test_boundary.mc, test_vector.mc):
            if Path(module.__file__).resolve() != ROOT / (module.__name__ + ".py"):
                raise ImportError("Unexpected legacy module location")

    class PilotVector(test_vector.TestVector):
        def test_scripted_records(self):
            with patch.object(test_vector, "STAGES", {"pilot": test_vector.STAGES["pilot"]}):
                super().test_scripted_records()

    # Explicit list prevents a later test from adding an unreviewed workload.
    return ReferenceSuite([
        test_series.TestSeries("test_full_validation"),
        test_boundary.TestBoundary("test_physics_and_kernel"),
        test_boundary.TestBoundary("test_scripted_path"),
        test_boundary.TestBoundary("test_fail_closed"),
        test_vector.TestVector("test_signed_physics"),
        test_vector.TestVector("test_rate_and_moments"),
        PilotVector("test_scripted_records"),
        test_vector.TestVector("test_fail_closed"),
    ])
