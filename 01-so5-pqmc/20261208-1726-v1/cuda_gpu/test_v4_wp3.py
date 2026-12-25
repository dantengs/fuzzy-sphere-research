"""WP3: run this file directly for dependency-free host checks on Windows.

If h is a branch's full-path log weight (including the bridge coefficient),
its local log weight is h - 2*(L[k+1]+R[k]). All branches lose the same
constant, so logsumexp translates by it too. Moving backward reverses the
shift; backward_frames rebuilds suffixes and is NOT a reverse MH sweep.
Only old mixture enters pCN acceptance. Bare minus mixture enters the last
slice's weight on rejection; it is evaluated fresh, not by subtracting two
transported approximations. cross_kernel tests only the final bare path.

A determinant fixes a product, not its least singular factor. Even a strict
Weyl pass alone gives no uniform 1e-12 bound on the difference of logdets.
DQCUDA_OLD_TRANSPORT=1 audits the prediction against fresh 2C at every cut;
it never substitutes an uncertified old log in an acceptance decision.
"""
import math
import os
import random
from fractions import Fraction
from pathlib import Path
import unittest
from unittest.mock import patch


class Host(unittest.TestCase):
    def test_adjoint_tile_edges_and_replication(self):
        for rows, cols in ((32, 16), (34, 17), (66, 66), (96, 48)):
            entries, base, cut = rows*cols, 2, 1
            for batch_lane in range(2*base):
                origin = (cut*base+batch_lane%base)*entries
                got = [None]*entries
                for row0 in range(0, rows, 16):
                    for col0 in range(0, cols, 16):
                        tile = {(col, row): origin+row0+row+(col0+col)*rows
                                for col in range(min(16, cols-col0))
                                for row in range(min(16, rows-row0))}
                        for lane in range(256):
                            row, col = lane%16, lane//16
                            if col0+row < cols and row0+col < rows:
                                got[col0+row+(row0+col)*cols] = tile[row, col]
                self.assertEqual(got, [origin+row+col*rows for row in range(rows) for col in range(cols)])

    def test_panel_solve_exact_with_ragged_tiles(self):
        rng = random.Random(781)
        for n in (16, 17, 33, 48):
            upper = [[0j if row > col else 2 if row == col else
                      complex(rng.randrange(-2, 3), rng.randrange(-2, 3))
                      for col in range(n)] for row in range(n)]
            expected = [[complex(rng.randrange(5), rng.randrange(5)) for _ in range(n)]
                        for _ in range(2*n)]
            rhs = [[sum(upper[row][col]*x[col] for col in range(row, n)) for row in range(n)]
                   for x in expected]
            for first in range(0, len(rhs), 32):
                tile = rhs[first:first+32]
                for start in reversed(range(0, n, 8)):
                    end = min(start+8, n)
                    for x in tile:
                        for row in reversed(range(start, end)):
                            x[row] = (x[row]-sum(upper[row][col]*x[col] for col in range(row+1, end)))/upper[row][row]
                        for row in range(start):
                            x[row] -= sum(upper[row][col]*x[col] for col in range(start, end))
            self.assertEqual(rhs, expected)

    def test_forward_reverse_bare_and_mixture(self):
        for length in (6, 260, 328):
            left = [Fraction(j*j, 256) for j in range(length+1)]
            right = [Fraction((length-j)**2, 128) for j in range(length+1)]
            volumes = [left[j+1]+right[j] for j in range(length)]
            full = (0.5, -1., 2.)
            mixture = math.log(sum(math.exp(branch) for branch in full))
            for cut in range(1, length):
                shift = 2*(volumes[cut-1]-volumes[cut])
                for weight in (*full, mixture):
                    before = Fraction(weight)-2*volumes[cut-1]
                    after = Fraction(weight)-2*volumes[cut]
                    self.assertEqual(before+shift, after)
                    self.assertEqual(after-shift, before)
                self.assertEqual((Fraction(full[0])-2*volumes[cut])-
                                 (Fraction(mixture)-2*volumes[cut]), Fraction(full[0])-Fraction(mixture))

    def test_equal_products_do_not_transport_a_weyl_margin(self):
        for n in (5, 16, 24, 32, 48):
            first = [Fraction(1, 2**15)]*2 + [1]*(n-2)
            second = [Fraction(1, 2**30)] + [1]*(n-1)
            self.assertEqual(math.prod(first), math.prod(second))
            self.assertGreater(min(first), 2**-26)
            self.assertLess(min(second), 2**-26)

    def test_certificate_separation_is_not_log_accuracy(self):
        sigma, radius = 2**-24, 2**-50
        self.assertGreater(sigma-radius, 2**-26)
        self.assertGreater(2*math.log1p(radius/sigma), 1e-12)

    def test_one_ulp_can_flip_a_replay_decision(self):
        old, proposed = 1., 0.5
        threshold = math.log(math.exp(proposed-old))
        self.assertFalse(threshold < proposed-old)
        self.assertTrue(threshold < proposed-math.nextafter(old, 0.))


@unittest.skipUnless(Path(__file__).with_name('libdqcp_cuda.so').is_file(), 'native CUDA library not built')
class Device(unittest.TestCase):
    def run_tape(self, n, length, graphs, audit, fault=False):
        import numpy as np
        from cuda_gpu import CudaEngine
        engine = CudaEngine(n, 1., .02)
        rng = np.random.default_rng(8137)
        shape = (length, 2, engine.ch.n_fields)
        initial = .003*rng.normal(size=shape)
        noise = .01*rng.normal(size=(2,)+shape)
        uniforms = rng.uniform(.05, .95, size=noise.shape[:-1])
        uniforms[:, ::3] = np.nextafter(1., 0.)
        env = dict(DQCUDA_GRAPHS=str(graphs), DQCUDA_OLD_TRANSPORT=str(audit), DQCUDA_PCN_CACHE='1',
                   DQCUDA_TEST_OLD_CHECKPOINT_FAULT=str(int(fault)))
        with patch.dict(os.environ, env):
            return engine.run(initial, noise, uniforms, step=.25, bridge_weight=.25)

    def test_long_replay(self):
        import numpy as np
        for n, length in ((5, 260), (16, 328), (24, 260), (32, 8), (48, 8)):
            with self.subTest(n=n, length=length):
                fresh = self.run_tape(n, length, 0, 0)
                for graphs in (0, 1):
                    result = self.run_tape(n, length, graphs, 1)
                    for key in ('decisions', 'final_fields', 'weights', 'samples', 'angular_samples'):
                        self.assertEqual(np.asarray(result[key]).tobytes(),
                                         np.asarray(fresh[key]).tobytes(), key)

    def test_checkpoint_mismatch(self):
        if self.run_tape(5, 8, 1, 1).get('certificate_counts') is None:
            self.skipTest('fault hook requires DQCUDA_PROFILE_CERTS')
        with self.assertRaisesRegex(FloatingPointError, r'code 408, batch lane .*slice 4'):
            self.run_tape(5, 8, 1, 1, fault=True)

    def test_angular_chunk_invariance(self):
        from cuda_gpu import CudaEngine
        engine = CudaEngine(3, .8, .04)
        args = (6, 6, 20, 4, .3, 'pcn', .25, True, [0, 2], 1, 0, 2, 0)
        full, single = [engine._run(*args, chunk, 4242, None) for chunk in (6, 1)]
        self.assertEqual(full['angular_samples'].tobytes(), single['angular_samples'].tobytes())
        self.assertEqual(full['idem'].tobytes(), single['idem'].tobytes())
        for key in ('means_1pt_by_time', 'means_1pt_t1', 'means_1pt_t2', 'means_2pt'):
            for channel, values in full['correlator_data'][key].items():
                with self.subTest(key=key, channel=channel):
                    self.assertEqual(values.tobytes(), single['correlator_data'][key][channel].tobytes())

    def test_displaced_panel_against_scalar(self):
        import numpy as np
        from cuda_gpu import CudaEngine
        for n in (16, 17, 48):
            with self.subTest(n=n):
                engine = CudaEngine(n, 1., .02)
                rng = np.random.default_rng(745+n)
                fields = .2*rng.normal(size=(16, 2, engine.ch.n_fields))
                noise = rng.normal(size=(1,)+fields.shape)
                uniforms = rng.uniform(size=noise.shape[:-1])
                def measure(panel):
                    with patch.dict(os.environ, {'DQCUDA_CORR_PANEL_SOLVE': panel}):
                        return engine.run(fields.copy(), noise, uniforms, step=.15,
                                          tau_steps=[0, 13], bridge_weight=.25)['raw_pairs']
                scalar, blocked = measure('0'), measure('1')
                self.assertTrue(np.isfinite(blocked).all() and np.isfinite(scalar).all())
                np.testing.assert_allclose(blocked, scalar, rtol=1e-12, atol=1e-12)

    def test_fused_sizes_raw_replay_chunk_invariance(self):
        import numpy as np
        from cuda_gpu import CudaEngine
        for n in range(1, 12):
            with self.subTest(n=n):
                engine = CudaEngine(n, 1., .025)
                rng = np.random.default_rng(932+n)
                shape = (6, 3, engine.ch.n_fields)
                fields = .2*rng.normal(size=shape)
                noise = rng.normal(size=(1,)+shape)
                uniforms = rng.uniform(size=noise.shape[:-1])
                def run(chunk):
                    return engine.run(fields.copy(), noise, uniforms, step=.15, chunk_chains=chunk,
                                      tau_steps=[0, 3], bridge_weight=.25, higher_order=True)
                batched, single = run(3), run(1)
                for key in ('decisions', 'final_fields', 'weights', 'samples', 'multipole_samples',
                            'angular_samples', 'cross', 'idem', 'raw_pairs', 'higher_raw_pairs'):
                    self.assertEqual(batched[key].tobytes(), single[key].tobytes(), key)


if __name__ == '__main__':
    unittest.main()
