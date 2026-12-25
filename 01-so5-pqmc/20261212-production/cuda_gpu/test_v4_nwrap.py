"""Experimental two-layer transport: exact host oracles and paired device gates.

Run directly for dependency-free host checks; run as a module for CUDA.
The GEMM guard encloses every real/imaginary dot by directed FMAs, including
subnormal absolute rounding errors. Subtracting the returned FP64 entry from
both endpoints certifies that particular GEMM, independent of cuBLAS ordering.
The second target GEMM acts on the *formed* first product, so only the first
residual is multiplied by the left frame norm. No inverse of P is assumed.
"""
import contextlib
from fractions import Fraction as Q
import math
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch


def transpose(matrix):
    return list(zip(*matrix))


def product(left, right):
    return [[sum(a*b for a, b in zip(row, col)) for col in transpose(right)] for row in left]


def det(matrix):
    return matrix[0][0]*matrix[1][1]-matrix[0][1]*matrix[1][0]


def gram(columns):
    return det(product(transpose(columns), columns))


def directed(exact, upper=True):
    rounded = float(exact)
    if (upper and Q(rounded) < exact) or (not upper and Q(rounded) > exact):
        rounded = math.nextafter(rounded, math.inf if upper else -math.inf)
    return rounded


def add_up(left, right):
    return directed(Q(left)+Q(right))


def mul_up(left, right):
    return directed(Q(left)*Q(right))


def interval_dot(left, right):
    lo = hi = 0.
    for a, b in zip(left, right):
        term = Q(a)*Q(b)
        lo = directed(term+Q(lo), False)
        hi = directed(term+Q(hi))
    return lo, hi


class Host(unittest.TestCase):
    def test_two_raw_cuts_and_branch_volumes(self):
        basis = [[1, 0], [0, 1], [0, 0], [0, 0]]
        first = [[2, 1, 0, 1], [0, 3, 1, 0], [1, 0, 2, 0], [1, 2, 0, 2]]
        second = transpose([[1, 1, 0, 1], [0, 2, 1, 0], [0, 0, 3, 1], [1, 2, 1, 4]])
        proposed = [[3, 1, 0, 1], [1, 4, 1, 0], [2, 0, 2, 0], [1, 2, 0, 2]]
        frames = [basis, [basis[key] for key in (2, 0, 1, 3)],
                  [[Q(3, 5), 0], [0, Q(4, 5)], [Q(4, 5), 0], [0, Q(3, 5)]]]
        self.assertNotEqual(product(first, second), product(second, first))
        for before in (False, True):
            for step in (0, 1):
                ratios = []
                for candidate in ((first, second)[step], proposed):
                    bare_gram = None
                    physical, local = [], []
                    for term, frame in enumerate(frames):
                        left, right = (frame, basis) if before else (basis, frame)
                        raw_left = left if step else product(transpose(second), left)
                        raw_right = product(first, right) if step else right
                        overlap = det(product(transpose(raw_left), product(candidate, raw_right)))
                        ordered = product(second, candidate) if not step else product(candidate, first)
                        self.assertEqual(overlap, det(product(transpose(left), product(ordered, right))))
                        volume = gram(raw_left)*gram(raw_right)
                        bare_gram = volume if term == 0 else bare_gram
                        coefficient = (1, Q(3, 7), Q(2, 11))[term]
                        physical.append(coefficient*overlap**2)
                        normalized_det2 = Q(overlap**2, volume)
                        local.append(coefficient*normalized_det2*Q(volume, bare_gram))
                    self.assertEqual(Q(physical[0], sum(physical)), Q(local[0], sum(local)))
                    ratios.append((sum(physical), sum(local)))
                self.assertEqual(Q(ratios[1][0], ratios[0][0]), Q(ratios[1][1], ratios[0][1]))

    def test_dot_enclosure_and_absolute_underflow(self):
        tiny = math.ulp(0.)
        for left, right in (([tiny], [.25]), ([1e100, 1., -1e100], [1., 1., 1.]),
                            ([.1, .3, .7, -.5], [.7, -.5, .25, .125])):
            lo, hi = interval_dot(left, right)
            exact = sum(Q(a)*Q(b) for a, b in zip(left, right))
            formed = sum(a*b for a, b in zip(reversed(left), reversed(right)))
            error = max(directed(Q(formed)-Q(lo)), directed(Q(hi)-Q(formed)))
            self.assertLessEqual(abs(exact-Q(formed)), Q(error))
        self.assertEqual(interval_dot([tiny], [.25]), (0., tiny))

    def test_raw_weyl_with_both_product_residuals(self):
        left, right, layer = 16., 32., 1.375
        radius = math.nextafter(1.e-8, math.inf)
        formation = math.ulp(.875)
        le = add_up(mul_up(left, radius), formation)
        re = add_up(mul_up(right, radius), formation)
        self.assertGreaterEqual(Q(le), Q(left)*Q(radius)+Q(formation))
        self.assertGreaterEqual(Q(re), Q(right)*Q(radius)+Q(formation))
        first = second = formation
        true_error = Q(layer)*((Q(left)+Q(le))*(Q(right)+Q(re))-Q(left)*Q(right))
        true_error += Q(left)*Q(first)+Q(second)
        frame = add_up(add_up(mul_up(le, right), mul_up(left, re)), mul_up(le, re))
        bound = add_up(mul_up(layer, frame), add_up(mul_up(left, first), second))
        self.assertGreaterEqual(Q(bound), true_error)
        self.assertLess(layer*(le+re+le*re)+first+second, true_error)
        self.assertGreaterEqual(Q(mul_up(left, mul_up(layer, right))), Q(left)*Q(layer)*Q(right))
        self.assertLess(2**-26*layer, 2**-26*left*layer*right)

    def test_complex_product_frobenius_and_metric(self):
        tiny = math.ulp(0.)
        left = [[complex(.3, -.25), complex(tiny, .2)], [.7j, complex(-.4, .5)]]
        right = [[complex(-.2, .7), .3j], [complex(.4, -.6), tiny]]
        for a, b in ((left, right), (right, left)):
            squared, exact_squared = 0., Q(0)
            for row in a:
                for col in transpose(b):
                    ax, ay = zip(*[(v.real, v.imag) for v in row])
                    bx, by = zip(*[(v.real, v.imag) for v in col])
                    value = sum(x*y for x, y in zip(row, col))
                    for operands, component in (
                        ((ax+tuple(-v for v in ay), bx+by), value.real),
                        ((ax+ay, by+bx), value.imag),
                    ):
                        low, high = interval_dot(*operands)
                        ref = sum(Q(x)*Q(y) for x, y in zip(*operands))
                        err = max(directed(Q(component)-Q(low)), directed(Q(high)-Q(component)))
                        squared = add_up(squared, mul_up(err, err))
                        exact_squared += (Q(component)-ref)**2
            self.assertGreaterEqual(Q(squared), exact_squared)
        boost = [[Q(5, 3), Q(4, 3)], [Q(4, 3), Q(5, 3)]]
        metric = [[1, 0], [0, -1]]
        for layers in ((metric, boost), (boost, metric)):
            formed = product(*layers)
            self.assertEqual(product(transpose(formed), product(metric, formed)), metric)
        self.assertNotEqual(product(metric, boost), product(boost, metric))


@contextlib.contextmanager
def native_trace():
    with tempfile.TemporaryFile(mode='w+b') as captured:
        original = os.dup(2)
        try:
            os.dup2(captured.fileno(), 2)
            yield captured
        finally:
            os.dup2(original, 2)
            os.close(original)


@unittest.skipUnless(Path(__file__).with_name('libdqcp_cuda.so').is_file(), 'native CUDA library not built')
class Device(unittest.TestCase):
    def compare(self, baseline, actual):
        import numpy as np
        if 'decisions' in baseline:
            np.testing.assert_array_equal(baseline['decisions'], actual['decisions'])
        for key in ('final_fields', 'steps', 'tuned_step_by_chain', 'weights', 'samples',
                    'multipole_samples', 'angular_samples', 'raw_pairs', 'accepts'):
            if key in baseline:
                self.assertTrue(np.isfinite(actual[key]).all() and np.isfinite(baseline[key]).all(), key)
                self.assertLess(np.max(abs(actual[key]-baseline[key]), initial=0.), 1e-12, key)
        if baseline.get('correlator_data') is not None:
            for group in ('means_2pt', 'means_1pt_t1', 'means_1pt_t2', 'means_1pt_by_time'):
                for name, reference in baseline['correlator_data'][group].items():
                    difference = actual['correlator_data'][group][name]-reference
                    self.assertLess(np.max(abs(difference), initial=0.), 1e-12, (group, name))

    def test_paired_bare_bridge_and_measurements(self):
        import numpy as np
        from cuda_gpu import CudaEngine
        for n in (5, 16, 48):
            for dt in (.02, .04):
                engine = CudaEngine(n, 1., dt)
                for bw in (0., .25):
                    with self.subTest(n=n, dt=dt, bw=bw):
                        length = 10 if not bw else 14
                        rng = np.random.default_rng(701+n)
                        shape = (length, 2, engine.ch.n_fields)
                        fields = .2*rng.normal(size=shape)
                        noise = rng.normal(size=(3,)+shape)
                        uniforms = rng.uniform(size=noise.shape[:-1])
                        uniforms[:, ::3] = np.nextafter(1., 0.)
                        def run(wrap):
                            with patch.dict(os.environ, {'DQCUDA_NWRAP': wrap, 'DQCUDA_GRAPHS': '0'}):
                                return engine.run(fields.copy(), noise, uniforms, warmup=1,
                                                  bridge_weight=bw, tau_steps=[0, 2], measure_every=2)
                        self.compare(run('1'), run('2'))

    def test_unresolved_second_proposal_replays_whole_block(self):
        import numpy as np
        from cuda_gpu import CudaEngine
        n, length = 5, 10
        engine = CudaEngine(n, 1., .04)
        rotation = engine._tables_storage[-1][0]
        rotation[:] = np.eye(2*n)
        rotation[:2, :2] = [[2**-52, 1.], [1., -2**-52]]
        rng = np.random.default_rng(891)
        shape = (length, 2, engine.ch.n_fields)
        fields = np.zeros(shape)
        fields[1] = rng.normal(size=shape[1:])
        noise = np.zeros((1,)+shape)
        uniforms = rng.uniform(size=noise.shape[:-1])
        def run(wrap):
            with patch.dict(os.environ, {'DQCUDA_NWRAP': wrap, 'DQCUDA_NWRAP_TRACE': '1'}):
                return engine.run(fields.copy(), noise, uniforms, step=1., bridge_weight=.25)
        baseline = run('1')
        with native_trace() as captured:
            actual = run('2')
            captured.seek(0)
            self.assertIn(b'nwrap retry=410 sweep=0 block=0 slice=1', captured.read())
        self.compare(baseline, actual)

    def test_production_draws_and_invalid_setting(self):
        import numpy as np
        from cuda_gpu import CudaEngine
        engine = CudaEngine(5, 1., .04)
        def run(wrap):
            with patch.dict(os.environ, {'DQCUDA_NWRAP': wrap}):
                return engine._run(10, 3, 1, 2, .15, 'pcn', .25, False, [0, 2],
                                   1, 0, 2, 0, None, 1017, None)
        self.compare(run('1'), run('2'))
        engine._tables_storage[0][:, :, 0] = 0.
        rotation = engine._tables_storage[-1][0]
        rotation[:] = np.eye(2*engine.n)
        rotation[:2, :2] = [[2**-52, 1.], [1., -2**-52]]
        baseline = run('1')
        with native_trace() as captured, patch.dict(os.environ, {'DQCUDA_NWRAP_TRACE': '1'}):
            actual = run('2')
            captured.seek(0)
            self.assertIn(b'nwrap retry=410', captured.read())
        self.compare(baseline, actual)
        with self.assertRaisesRegex(FloatingPointError, 'DQCUDA_NWRAP'):
            run('3')


if __name__ == '__main__':
    unittest.main()
