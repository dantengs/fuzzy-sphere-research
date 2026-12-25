"""Standard-library checks for v2 gather indices and benchmark reporting.

These semantic checks do not execute CUDA. Device parity remains covered by
test_measurement_parity and must be run on a machine with the built library.
"""
import ast
import random
from pathlib import Path
from types import SimpleNamespace
import unittest

if __package__:
    from .benchmark_cuda_vs_torch import backend_configuration, make_cases, speedup_metrics
else:
    from benchmark_cuda_vs_torch import backend_configuration, make_cases, speedup_metrics


class B7HostChecks(unittest.TestCase):
    def test_contiguous_group_ranges(self):
        for counts in ((1, 0, 0), (3, 0, 0), (5, 1, 0), (9, 5, 1)):
            groups = [group for group, count in enumerate(counts) for _ in range(count)]

            def lower_bound(group):
                begin, end = 0, len(groups)
                while begin < end:
                    middle = begin+(end-begin)//2
                    if groups[middle] < group:
                        begin = middle+1
                    else:
                        end = middle
                return begin

            for operator in range(4):
                group = 0 if operator == 3 else operator
                found = list(range(lower_bound(group), lower_bound(group+1)))
                self.assertEqual(found, [i for i, value in enumerate(groups) if value == group])
                for other in range(4):
                    other_group = 0 if other == 3 else other
                    first, second = lower_bound(other_group), lower_bound(other_group+1)
                    packed = [(found[k % len(found)], first+k//len(found))
                              for k in range(len(found)*(second-first))]
                    expected = [(a, b) for b in range(len(groups)) for a in range(len(groups))
                                if groups[a] == group and groups[b] == other_group]
                    self.assertEqual(packed, expected)

    def test_bilinear_thread_partition(self):
        rng = random.Random(271828)

        def reduced(values):
            def warp(vals):
                for shift in (16, 8, 4, 2, 1):
                    vals = [value + vals[lane+shift if lane+shift < 32 else lane]
                            for lane, value in enumerate(vals)]
                return vals[0]
            partial = [warp(values[i:i+32]) for i in range(0, 128, 32)]
            return warp(partial + [0j]*28)

        for n in (1, 2, 3, 5):
            d = 2*n
            matrices = [[complex(rng.uniform(-.2, .2), rng.uniform(-.2, .2))
                         for _ in range(d*d)] for _ in range(8)]
            u1, d1, u2, d2, hu, hd, gu, gd = matrices
            harmonic = [rng.uniform(-1., 1.) for _ in range(9*n)]
            sign = lambda row: -1 if row % 2 else 1
            at = lambda matrix, row, col: matrix[row+d*col]

            def reference_band(matrix, ell, off, trans, metric):
                result = [0j]*(d*d)
                for orbital in range(n-off):
                    for spin in range(2):
                        row = 2*(orbital+(0 if trans else off))+spin
                        src = 2*(orbital+(off if trans else 0))+spin
                        for col in range(d):
                            result[row+d*col] = harmonic[(3*ell+off)*n+orbital]*at(matrix, src, col)*(
                                sign(src)*sign(col) if metric else 1)
                return result

            def gathered(matrix, row, col, ell, off, trans, metric):
                orbital = row//2
                src = orbital+(off if trans else -off)
                base = orbital if trans else orbital-off
                if not (0 <= src < n and 0 <= base < n-off):
                    return 0j
                rr = 2*src+row % 2
                return at(matrix, rr, col)*harmonic[(3*ell+off)*n+base]*(
                    sign(rr)*sign(col) if metric else 1)

            for avg in (False, True):
                for ell in range(3 if n >= 3 else 2):
                    # The reference assembles band matrices before contracting.
                    expected = [0j]*5
                    lanes = [[0j]*5 for _ in range(128)]
                    for off in range((min(n-1, ell) if avg else 0)+1):
                        for trans in range(2 if off else 1):
                            for green, hole in ((gu, hd), (gd, hu)):
                                yg = reference_band(green, ell, off, not trans, True)
                                gg = reference_band(green, ell, off, not trans, False)
                                yh = reference_band(hole, ell, off, trans, False)
                                expected[0] += sum(at(yg, r, c)*at(yh, c, r) for r in range(d) for c in range(d))
                                if ell:
                                    expected[1] += sum(at(gg, r, c)*at(yh, c, r) for r in range(d) for c in range(d))
                            for tid in range(128):
                                for k in range(tid, d*d, 128):
                                    row, col = k % d, k//d
                                    for green, hole in ((gu, hd), (gd, hu)):
                                        hole_value = gathered(hole, col, row, ell, off, trans, False)
                                        lanes[tid][0] += gathered(green, row, col, ell, off, not trans, True)*hole_value
                                        if ell:
                                            lanes[tid][1] += gathered(green, row, col, ell, off, not trans, False)*hole_value
                    for row in range(d):
                        wr = harmonic[3*ell*n+row//2]*(1 if ell == 2 else sign(row))
                        ds = 1 if ell == 2 else -1
                        for index, up, down in ((2, u1, d1), (3, u2, d2)):
                            value = wr*(at(up, row, row)+ds*at(down, row, row))
                            expected[index] += value
                            lanes[row % 128][index] += value
                        for col in range(d):
                            value = wr*harmonic[3*ell*n+col//2]*(1 if ell == 2 else sign(col))*(
                                at(gu, row, col)*at(hu, col, row)+at(gd, row, col)*at(hd, col, row))
                            expected[4] += value
                            lanes[(row+d*col) % 128][4] += value
                    actual = [reduced([lane[i] for lane in lanes]) for i in range(5)]
                    expected[4] += expected[2]*expected[3]
                    actual[4] += actual[2]*actual[3]
                    for index, (value, target) in enumerate(zip(actual, expected)):
                        self.assertLessEqual(abs(value-target), 1e-12, (n, avg, ell, index))

    def test_coalesced_bubble_staging(self):
        rng = random.Random(20261202)
        for n, modes, chains in ((1, 1, 2), (3, 7, 2), (5, 12, 3)):
            d, n2 = 2*n, n*n
            per = modes*n2
            matrices = [[complex(rng.uniform(-.5, .5), rng.uniform(-.5, .5))
                         for _ in range(chains*d*d)] for _ in range(2)]
            up, down = matrices
            coefficients = [rng.choice((0., rng.uniform(-1., 1.))) for _ in range(modes*n)]
            partners = [rng.randrange(n) for _ in range(modes*n)]
            reference_bubble = [0j]*(chains*modes*modes)
            accumulated_bubble = [0j]*(chains*modes*modes)
            for vr in range(2):
                for vc in range(2):
                    lhs, rhs = ([0j]*(chains*per) for _ in range(2))
                    expected_lhs, expected_rhs = ([0j]*(chains*per) for _ in range(2))
                    # Reference: logical [mode, aa*n+bb] and [aa*n+bb, mode].
                    for chain in range(chains):
                        for mode in range(modes):
                            for aa in range(n):
                                for bb in range(n):
                                    ab = aa*n+bb
                                    expected_lhs[chain*per+mode+modes*ab] = (
                                        coefficients[mode*n+aa]*down[chain*d*d+2*partners[mode*n+aa]+1-vr+d*(2*bb+1-vc)])
                                    expected_rhs[chain*per+ab+n2*mode] = (
                                        coefficients[mode*n+bb]*up[chain*d*d+2*aa+vr+d*(2*partners[mode*n+bb]+vc)])
                    # New kernel: independently decode each contiguous output.
                    for i in range(chains*per):
                        chain, local = divmod(i, per)
                        ab_l, mode_l = divmod(local, modes)
                        aa_l, bb_l = divmod(ab_l, n)
                        mode_r, ab_r = divmod(local, n2)
                        aa_r, bb_r = divmod(ab_r, n)
                        lhs[i] = coefficients[mode_l*n+aa_l]*down[
                            chain*d*d+2*partners[mode_l*n+aa_l]+1-vr+d*(2*bb_l+1-vc)]
                        rhs[i] = coefficients[mode_r*n+bb_r]*up[
                            chain*d*d+2*aa_r+vr+d*(2*partners[mode_r*n+bb_r]+vc)]
                    self.assertEqual(lhs, expected_lhs)
                    self.assertEqual(rhs, expected_rhs)
                    for chain in range(chains):
                        for col in range(modes):
                            for row in range(modes):
                                idx = chain*modes*modes+row+modes*col
                                ref = sum(expected_lhs[chain*per+row+modes*k]*
                                          expected_rhs[chain*per+k+n2*col] for k in range(n2))
                                value = sum(lhs[chain*per+row+modes*k]*rhs[chain*per+k+n2*col]
                                            for k in range(n2))
                                reference_bubble[idx] += ref
                                beta = 0 if (vr, vc) == (0, 0) else 1
                                accumulated_bubble[idx] = value + beta*accumulated_bubble[idx]
            self.assertEqual(accumulated_bubble, reference_bubble)

    def test_benchmark_workloads_and_labels(self):
        args = SimpleNamespace(chains=256, saturated=True, suite="all", slices=32,
                               g=1., dt=.02, warmup=5, sweeps=10, seed=12, step=.2,
                               method="pcn", device="cuda:0", chunk_chains=64,
                               bridge_weight=.25, torch_large_chains=16)
        cases = list(make_cases(args))
        self.assertEqual(len(cases), (8+5)*3)
        for case in cases:
            cuda = backend_configuration(case, args, "cuda")
            torch = backend_configuration(case, args, "torch")
            self.assertEqual(cuda["n_anchors"], 1)
            self.assertEqual(torch["n_anchors"], 1)
            if cuda["n"] > 32:
                self.assertEqual(torch["chains"], 16)
                self.assertEqual(torch["chunk_chains"], 16)
            else:
                self.assertEqual(cuda, torch)
        cuda = dict(status="ok", wall_seconds=8., configuration={"chains": 256})
        torch = dict(status="ok", wall_seconds=4., configuration={"chains": 16})
        metrics = speedup_metrics(cuda, torch)
        self.assertIsNone(metrics["direct_equal_workload_wall_speedup_torch_over_cuda"])
        self.assertEqual(metrics["observed_wall_time_ratio_torch_over_cuda"], .5)
        self.assertEqual(metrics["per_chain_normalized_wall_speedup_torch_over_cuda"], 8.)
        torch["configuration"]["chains"] = 256
        self.assertEqual(speedup_metrics(cuda, torch)["direct_equal_workload_wall_speedup_torch_over_cuda"], .5)

    def test_source_syntax_and_line_endings(self):
        root = Path(__file__).resolve().parent
        for name in ("benchmark_cuda_vs_torch.py", "corr_output.py", "test_measurement_parity.py",
                     "test_b7_host_checks.py", "measure_kernel.cuh", "correlators_kernel.cuh"):
            source = (root/name).read_bytes()
            self.assertNotIn(b"\r", source, name)
            if name.endswith(".py"):
                ast.parse(source, filename=name)


if __name__ == "__main__":
    unittest.main()
