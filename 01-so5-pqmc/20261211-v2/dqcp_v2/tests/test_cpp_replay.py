"""The reference replay must be indistinguishable from a single Python sweep."""
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from dqcp_v2 import correlators, sampler, stabilization
from dqcp_v2.native import runtime, transport
from dqcp_v2.propagator import QuadratureStrang2


class BackendSelectionTests(unittest.TestCase):
    def test_invalid_library_and_explicit_reference(self):
        with tempfile.TemporaryDirectory() as tmp:
            with patch.dict(os.environ, DQCP_V2_COMPUTE_LIB=str(Path(tmp)/"missing.so")):
                for resolve in (runtime.resolve_sampler, runtime.resolve_measurement):
                    for name in ("auto", "cpp"):
                        with self.assertRaisesRegex(RuntimeError, "missing.so"):
                            resolve(name)
                    self.assertEqual(resolve("python"), "python")
                    with self.assertRaises(ValueError):
                        resolve("unknown")

    def test_unsupported_cases_keep_reference(self):
        prop = QuadratureStrang2(2, 1., .03, field_dist="discrete3", backend="numpy")
        args = (prop, 4, 9, "discrete", (1, 2))
        auto = sampler.SlicePCNSampler(*args, sampler_backend="auto")
        ref = sampler.SlicePCNSampler(*args, sampler_backend="python")
        self.assertEqual(auto.sampler_backend, "python")
        np.testing.assert_array_equal(auto.sweep(), ref.sweep())
        with self.assertRaisesRegex(ValueError, "Gaussian"):
            sampler.SlicePCNSampler(*args, sampler_backend="cpp")
        blocks = [np.eye(2, dtype=complex)[None]]*4
        row = correlators.spin_channels_multiplet(1, *blocks, measurement_backend="auto")
        self.assertEqual(set(row["components"]), {"phi_perp", "phi_para", "tensor_T"})
        with self.assertRaisesRegex(ValueError, "N >= 2"):
            correlators.spin_channels_multiplet(1, *blocks, measurement_backend="cpp")

    def test_collective_gate_brackets_threshold(self):
        logu = np.array([-1., -1.-1e-13, -1.+1e-13, -1.+1e-7, -np.inf])
        near = sampler._collective_near(logu, np.full(5, 19.), np.full(5, 20.), 7)
        np.testing.assert_array_equal(near, [True, True, True, False, False])


@unittest.skipUnless(runtime.resolve_sampler("auto") == "cpp", "requires native compute library")
class SweepReplayTests(unittest.TestCase):
    def engines(self, strength=.25, collective=.35, bridge="shared"):
        p = QuadratureStrang2(3, 1., .035, backend="numpy")
        return tuple(sampler.SlicePCNSampler(
            p, 7, 32104, "undo", (5, 1, 7), sampler_backend=name, warmup=2,
            collective_step=collective, bridge_weight=strength, bridge_qr=bridge)
            for name in ("python", "cpp"))

    def same(self, ref, native, strict):
        self.assertEqual(ref.sweeps, native.sweeps)
        for a,b in zip(ref.rng,native.rng):
            self.assertEqual(a.bit_generator.state, b.bit_generator.state)
        for key in ("steps", "collective_steps", "last_collective_accepted", "fields", "layers",
                    "log_target", "reweight"):
            a,b = getattr(ref,key), getattr(native,key)
            if strict or key not in ("log_target", "reweight"):
                np.testing.assert_array_equal(a,b,err_msg=key)
            else:
                np.testing.assert_allclose(a,b,atol=2e-12,rtol=2e-12,err_msg=key)

    def test_replay_ambiguous_local_collective_and_numeric_failure(self):
        ref, native = self.engines()
        original = transport.local_pass

        def distorted(*args):
            mask, targets, weights, near = original(*args)
            mask[:] = ~mask
            weights[:] = targets[:] = -111.
            near[-1, 1] = True
            return mask, targets, weights, near

        local = patch.object(transport, "local_pass", distorted)
        jump = patch.object(sampler, "_collective_near", return_value=np.array([False,True,False]))
        failure = patch.object(transport, "local_pass", side_effect=stabilization.UnresolvedNumerics)
        for i,hook in enumerate((local, jump, failure)):
            expected = ref.sweep()
            with hook:
                np.testing.assert_array_equal(native.sweep(), expected)
            self.same(ref, native, True)
            self.assertEqual((native.reference_replays, native.near_replays), (i+1, min(i+1,2)))
        np.testing.assert_array_equal(native.sweep(), ref.sweep())
        self.same(ref, native, False)

    def test_failed_reference_cannot_commit_partial_state(self):
        ref, native = self.engines()
        original = native._local_python
        def fail_after_local():
            original()
            raise stabilization.UnresolvedNumerics("reference unresolved")
        with patch.object(native, "_local_python", fail_after_local), \
                patch.object(sampler, "_collective_near", return_value=np.ones(3,bool)), \
                self.assertRaisesRegex(stabilization.UnresolvedNumerics, "reference unresolved"):
            native.sweep()
        self.same(ref, native, True)
        self.assertEqual(native.reference_replays, 0)
        np.testing.assert_array_equal(native.sweep(), ref.sweep())
        self.same(ref, native, False)

    def test_no_collective_or_no_bridge_and_separate_streams(self):
        for args in ((0., .25, "shared"), (.25, 0., "reference"), (.25, .35, "shared")):
            ref, native = self.engines(*args)
            for _ in range(4):
                np.testing.assert_array_equal(native.sweep(), ref.sweep())
                self.same(ref, native, False)
            self.assertEqual(native.reference_replays, 0)
