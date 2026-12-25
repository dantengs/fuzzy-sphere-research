"""WP4 tests: multi-process / multi-GPU chain parallelism (bitwise equivalence, fail-closed)."""
import multiprocessing as mp
import os
import unittest

import numpy as np

from cuda_gpu.multi_gpu import (
    WorkerError, _ordinal, _visible, partition_chains, run_cuda_gpu_multi, run_raw_multi,
)

# Keys whose values are timing / placement metadata and legitimately differ.
META = {"wall_seconds", "slice_update_ms_per_chain", "correlator_ms_per_pair_per_chain",
        "chunk_chains", "peak_cuda_mem_mib", "device", "device_name", "multi_gpu",
        "times", "allocated_bytes"}


def assert_bitwise(test, a, b, path="result"):
    """Exact structural equality; floats compared bit-for-bit (NaN == NaN at same position)."""
    if isinstance(a, dict):
        test.assertIsInstance(b, dict, path)
        ka, kb = set(a) - META, set(b) - META
        test.assertEqual(ka, kb, path)
        for k in sorted(ka, key=str):
            assert_bitwise(test, a[k], b[k], f"{path}[{k!r}]")
    elif isinstance(a, (list, tuple)) and not (a and isinstance(a[0], (float, int, np.number)) and
                                               not isinstance(a[0], bool)):
        test.assertEqual(len(a), len(b), path)
        for i, (x, y) in enumerate(zip(a, b)):
            assert_bitwise(test, x, y, f"{path}[{i}]")
    elif isinstance(a, (np.ndarray, list, tuple, float, np.floating, int, np.integer)) and \
            not isinstance(a, bool):
        x, y = np.asarray(a), np.asarray(b)
        test.assertEqual(x.shape, y.shape, path)
        test.assertEqual(x.dtype.kind, y.dtype.kind, path)
        if x.dtype.kind in "fc":
            xv = x.astype(np.complex128 if x.dtype.kind == "c" else np.float64)
            yv = y.astype(xv.dtype)
            same = (xv.view(np.uint64) == yv.view(np.uint64))
            test.assertTrue(bool(np.all(same)), f"{path}: not bitwise identical "
                                                f"(max |diff| {np.nanmax(np.abs(xv - yv)) if xv.size else 0})")
        else:
            test.assertTrue(np.array_equal(x, y), path)
    else:
        test.assertEqual(a, b, path)


class Host(unittest.TestCase):
    def test_partition(self):
        self.assertEqual(partition_chains(7, 2), [(0, 4), (4, 7)])
        self.assertEqual(partition_chains(6, 3), [(0, 2), (2, 4), (4, 6)])
        self.assertEqual(partition_chains(5, 1), [(0, 5)])
        for chains in range(1, 40):
            for k in range(1, min(chains, 6) + 1):
                r = partition_chains(chains, k)
                self.assertEqual(r[0][0], 0)
                self.assertEqual(r[-1][1], chains)
                self.assertTrue(all(a[1] == b[0] for a, b in zip(r, r[1:])))
                self.assertLessEqual(max(b - a for a, b in r) - min(b - a for a, b in r), 1)
        with self.assertRaises(ValueError):
            partition_chains(2, 3)

    def test_cpp_comparison(self):
        from .bench_v4 import cpp_comparison, production_settings
        settings = dict(production_settings(16), chains=192, warmup=10, sweeps=40)
        cpu = dict(settings, workers=192, wall_outer_s=15., ch_sw_per_s_retained=512.,
                   ch_sw_per_s_incl_warmup=640.)
        row = dict(settings=settings, ch_sw_per_s_retained=1024., ch_sw_per_s_incl_warmup=1280.)
        comparison = cpp_comparison(row, [cpu])
        self.assertEqual(comparison['status'], 'equal work')
        self.assertEqual(comparison['gpu_over_cpu'], dict(incl_warmup=2., retained=2.))
        settings['chains'] = 512
        self.assertIn('throughput only', cpp_comparison(row, [cpu])['status'])
        with self.assertRaises(ValueError):
            cpp_comparison(row, [dict(cpu, wall_outer_s=16.)])
        settings['warmup'] = 9
        self.assertNotIn('gpu_over_cpu', cpp_comparison(row, [cpu]))

    def test_spawn_fault_cleanup_without_cuda(self):
        from .multi_gpu import _launch
        previous = os.environ.get('CUDA_VISIBLE_DEVICES')
        for mode, error in [('raise', FloatingPointError), ('exit', WorkerError)]:
            job = dict(device=0, visible='0', chain_range=(0, 1), fault=dict(rank=0, mode=mode))
            with self.assertRaisesRegex(error, 'rank 0'):
                _launch([job], timeout=20.)
            self.assertEqual(os.environ.get('CUDA_VISIBLE_DEVICES'), previous)
            self.assertEqual(mp.active_children(), [])

    def test_assembly_global_order(self):
        from .wrapper import _assemble
        def part(lo, hi):
            ids = np.arange(lo, hi, dtype=float)
            angular = np.broadcast_to(ids[None, :, None], (3, hi-lo, 2)).copy()
            angular[1] = np.nextafter(angular[1], np.inf)
            chunk = dict(steps=ids+.25, accepts=ids, obs=np.repeat(angular, 4, axis=2),
                         weights=angular[..., 0], angular=angular, diagnostics=np.zeros(5))
            return dict(chain_range=(lo, hi), chunks=[chunk], chunk=hi-lo, pairs=[], mapping={},
                        records=0, profile=True, counts=np.full(5, hi-lo, np.uint64))
        def merge(parts):
            return _assemble(3, .04, 6, 1, 0, False, False, parts)
        full = merge([part(0, 6)])
        split = merge([part(idx, idx+1) for idx in reversed(range(6))])
        assert_bitwise(self, full, split)
        with self.assertRaises(ValueError):
            merge([part(0, 2), part(3, 6)])

    def test_device_parsing(self):
        self.assertEqual([_ordinal(d) for d in (0, 3, "cuda", "cuda:2", "1", np.int64(4))], [0, 3, 0, 2, 1, 4])
        for bad in ("cpu", -1, True, "cuda:x"):
            with self.assertRaises(ValueError):
                _ordinal(bad)
        self.assertEqual(_visible(1, None), "1")
        with self.assertRaises(ValueError):
            _visible(1, '')
        self.assertEqual(_visible(1, "4,6"), "6")
        self.assertEqual(_visible(0, "GPU-abc, GPU-def"), "GPU-abc")
        with self.assertRaises(ValueError):
            _visible(2, "4,6")


def _cuda_available():
    try:
        from cuda_gpu import CudaEngine
        CudaEngine(1, 0., .1, device=0)
        return True
    except Exception:
        return False


@unittest.skipUnless(_cuda_available(), "CUDA engine/library unavailable")
class MultiProcess(unittest.TestCase):
    @staticmethod
    def single_raw(n, g, dt, args, **kw):
        from cuda_gpu import CudaEngine
        e = CudaEngine(n, g, dt, device=0)
        return e._run(*args, **kw)

    def check_raw(self, n, g, slices, chains, warmup, sweeps, devices, *, tune=False, chunk=None,
                  taus=(0, 2), bw=.25, every=1, seed=4242, step=.3, higher=False):
        dt = .04
        base = (slices, chains, warmup, sweeps, step, "pcn", bw, tune, list(taus), 1, 0, every, 0)
        ref = self.single_raw(n, g, dt, base + (None, seed, None), higher_order=higher)
        got, workers = run_raw_multi(n, g, dt, base + (chunk, seed, None), devices=devices,
                                     higher_order=higher, timeout=900)
        self.assertEqual(len(workers), len(devices))
        self.assertEqual([(w["chain_start"], w["chain_stop"]) for w in workers],
                         partition_chains(chains, len(devices)))
        assert_bitwise(self, ref, got)
        self.assertEqual(mp.active_children(), [])
        return ref, got

    def test_raw_bitwise_two_workers_uneven(self):
        # N=5: fused small kernels + CUDA graphs; 7 chains -> ranges 0:4, 4:7.
        self.check_raw(5, 1., 8, 7, 2, 3, [0, 0])

    def test_raw_bitwise_three_workers_tuned_chunked(self):
        # Step adaptation (warmup >= 20) and per-worker chunk of one chain, i.e.
        # batch sizes 1 versus 6 in the reference: batch-size invariance.
        self.check_raw(3, .8, 6, 6, 20, 4, [0, "cuda:0", "cuda"], tune=True, chunk=1, every=2)

    def test_tuned_singleton_isolation(self):
        from .wrapper import CudaEngine
        engine = CudaEngine(3, .8, .04, device=0)
        args = (6, 6, 20, 4, .3, 'pcn', .25, True, [0, 2], 1, 0, 2, 0)
        singleton = engine._run(*args, 1, 4242, None)
        batched = engine._run(*args, 6, 4242, None)
        spawned, _ = run_raw_multi(3, .8, .04, args + (1, 4242, None), devices=[0, 0, 0])
        for stage, other in [('spawn at fixed batch', spawned), ('batch in same process', batched)]:
            for key in sorted(set(singleton) - META):
                with self.subTest(stage=stage, key=key):
                    assert_bitwise(self, singleton[key], other[key], key)

    def test_higher_order_chunked(self):
        self.check_raw(5, 1., 8, 4, 1, 2, [0, 0], higher=True)

    def test_raw_bitwise_large_n_cublas_path(self):
        # N=17 uses the cuBLAS / compact-WY transport path.
        self.check_raw(17, 1., 8, 4, 1, 2, [0, 0], taus=(0, 2, 4))

    def test_summary_bitwise_and_routing(self):
        from cuda_gpu import run_cuda_gpu
        kw = dict(n=4, g=1., theta=.32, slices=8, warmup=2, sweeps=4, chains=6, seed=99, step=.3,
                  angular=True, multipoles=True, correlator_tau_steps=[0, 2, 4], measure_every=2,
                  bridge_weight=.25, auto_tune_step=False)
        ref = run_cuda_gpu(device=0, **kw)
        routed = run_cuda_gpu(devices=[0, 0], **kw)
        assert_bitwise(self, ref, routed)
        meta = routed["multi_gpu"]
        self.assertEqual(meta["devices"], [0, 0])
        self.assertEqual(sum(w["chains"] for w in meta["workers"]), 6)
        self.assertTrue(all(w["run_seconds"] > 0 and w["gpu_slice_seconds"] > 0 for w in meta["workers"]))
        self.assertGreater(meta["aggregate_ch_sw_per_s_incl_warmup"], 0)
        direct = run_cuda_gpu_multi(devices=[0], **kw)
        assert_bitwise(self, ref, direct)
        with self.assertRaises(ValueError):
            run_cuda_gpu(device=0, devices=[0], **kw)

    def _fault_kw(self):
        return dict(n=3, g=1., theta=.24, slices=6, warmup=1, sweeps=2, chains=4, seed=5,
                    step=.3, bridge_weight=.25, auto_tune_step=False, timeout=600)

    def test_worker_exception_propagates(self):
        with self.assertRaisesRegex(FloatingPointError, r"rank 1 .*injected worker fault"):
            run_cuda_gpu_multi(devices=[0, 0], _fault=dict(rank=1, mode="raise"), **self._fault_kw())
        self.assertEqual(mp.active_children(), [])
        with self.assertRaisesRegex(FloatingPointError, r"rank 0 .*after run"):
            run_cuda_gpu_multi(devices=[0, 0], _fault=dict(rank=0, mode="raise", when="after"),
                               **self._fault_kw())
        self.assertEqual(mp.active_children(), [])

    def test_worker_crash_fails_closed(self):
        with self.assertRaisesRegex(WorkerError, r"rank 1 .*(exit|closed)"):
            run_cuda_gpu_multi(devices=[0, 0], _fault=dict(rank=1, mode="exit", code=23), **self._fault_kw())
        self.assertEqual(mp.active_children(), [])

    def test_native_error_propagates(self):
        # Errors raised inside a worker abort the run with the worker's exception
        # type: an invalid pCN step (rejected by CudaEngine._run in the worker) and,
        # when CUDA_VISIBLE_DEVICES is unset, an unknown device (CUDA runtime error).
        kw = self._fault_kw()
        with self.assertRaises(ValueError):
            run_cuda_gpu_multi(devices=[0, 0], **dict(kw, step=1.5))
        if not os.environ.get("CUDA_VISIBLE_DEVICES"):
            with self.assertRaisesRegex(Exception, r"rank 1"):
                run_cuda_gpu_multi(devices=[0, 63], **kw)
        self.assertEqual(mp.active_children(), [])

    def test_parent_side_validation(self):
        with self.assertRaises(ValueError):
            run_cuda_gpu_multi(devices=[0, 0, 0], **dict(self._fault_kw(), chains=2))
        with self.assertRaises(ValueError):
            run_cuda_gpu_multi(devices=[], **self._fault_kw())
        with self.assertRaises(ValueError):
            run_cuda_gpu_multi(devices=["cpu"], **self._fault_kw())


if __name__ == "__main__":
    unittest.main()
