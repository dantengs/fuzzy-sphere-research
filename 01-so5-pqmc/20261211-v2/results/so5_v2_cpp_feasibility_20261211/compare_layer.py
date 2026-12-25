"""Compare a C++ quadrature layer to the production Numba layer in one process.

From the repo root, compile layer_probe.cpp as described in REVIEW.md, then run
python -B results/so5_v2_cpp_feasibility_20261211/compare_layer.py LIBRARY OUTPUT
"""
import argparse
import ctypes
import hashlib
import json
import os
from pathlib import Path
import platform
from statistics import median
import subprocess
import sys
from time import perf_counter
from unittest.mock import patch

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[key] = "1"
root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root))
import numba
import numpy as np
import scipy
from threadpoolctl import threadpool_info, threadpool_limits
from dqcp_v2 import cluster_stage1_campaign as campaign
from dqcp_v2.parallel import run_singlet_chains
from dqcp_v2.propagator import QuadratureStrang2
from dqcp_v2.sampler import SlicePCNSampler


def native_layer(library):
    dll = ctypes.CDLL(str(library.resolve()))
    call = dll.dqcp_v2_layer
    pointer = ctypes.c_void_p
    call.argtypes = [ctypes.c_int, ctypes.c_int, pointer, pointer, pointer,
                     ctypes.c_double, ctypes.c_double, pointer]
    call.restype = ctypes.c_int

    def layer(prop, fields):
        x = np.ascontiguousarray(fields, dtype=np.float64)
        if x.ndim != 2 or x.shape[1] != prop.n_fields:
            raise ValueError("incorrect auxiliary-field shape")
        assert prop.u_hat.flags.c_contiguous and prop.rho.flags.c_contiguous
        result = np.empty((len(x), 2 * prop.n, 2 * prop.n), dtype=np.complex128)
        rc = call(prop.n, len(x), x.ctypes.data, prop.u_hat.ctypes.data,
                  prop.rho.ctypes.data, prop.g, prop.dt, result.ctypes.data)
        if rc:
            raise ArithmeticError(f"C++ propagation layer returned {rc}")
        return result
    return layer


def maximum_error(value, reference):
    return float(np.max(np.abs(value - reference)))


def layer_checks(native, ns):
    rng = np.random.default_rng(20261211)
    rows = []
    for n in ns:
        metric = np.diag(np.tile([1., -1.], n))
        for g in (0., 1., 4.):
            prop = QuadratureStrang2(n, g, .04)
            assert prop.use_numba
            fields = rng.normal(size=(8, prop.n_fields))
            fields[0] = 0.
            cpp = native(prop, fields)
            ref = prop.layer(fields)
            dense = prop._layer_numpy(fields)
            defect = cpp.conj().transpose(0, 2, 1) @ metric @ cpp - metric
            residual = np.linalg.norm(defect, axis=(-2, -1)) / np.maximum(
                1., np.linalg.norm(cpp, axis=(-2, -1)) ** 2)
            row = dict(n=n, g=g, chains=len(fields), max_abs_numba=maximum_error(cpp, ref),
                       max_abs_numpy=maximum_error(cpp, dense),
                       max_scaled_J_residual=float(max(residual)))
            if max(row[k] for k in ("max_abs_numba", "max_abs_numpy", "max_scaled_J_residual")) > 1e-11:
                raise AssertionError(row)
            rows.append(row)
    return rows


def layer_times(native, ns):
    rng = np.random.default_rng(117)
    rows = []
    for n in ns:
        prop = QuadratureStrang2(n, 1., .04)
        for batch in (1, 2):
            fields = rng.normal(size=(24, batch, prop.n_fields))
            methods = dict(numba=prop.layer, cpp=lambda x: native(prop, x))
            elapsed = {k: [] for k in methods}
            for method in methods.values():
                method(fields[0])
            for r in range(6):
                order = tuple(methods) if r % 2 == 0 else tuple(reversed(methods))
                for key in order:
                    start = perf_counter()
                    for x in fields:
                        methods[key](x)
                    elapsed[key].append((perf_counter() - start) / len(fields))
            rows.append(dict(n=n, batch=batch, seconds_per_batch=elapsed,
                             ratio=median(elapsed["numba"]) / median(elapsed["cpp"])))
    return rows


def short_chain(n, batch, layer):
    point = f"N{n}_g1.0"
    spec = campaign.STAGE1_SPECS[point]
    plan = campaign.build_point_plans(spec)["main"]
    masks = []
    sweep = SlicePCNSampler.sweep

    def recorded(sampler):
        mask = sweep(sampler)
        masks.append(mask.copy())
        return mask

    with patch.object(QuadratureStrang2, "layer", layer), patch.object(SlicePCNSampler, "sweep", recorded):
        start = perf_counter()
        run = run_singlet_chains(n=n, g=1., dt=plan["dt"], slices=plan["slices"],
            chain_ids=tuple(range(batch)), root_seed=spec["seed_base"] + 1,
            task_id=f"stage1_{point}_main", pairs=plan["pairs"], block_length=1,
            warmup=1, step=.30, processes=1, all_channels=True, sampler="slice_pcn",
            bridge_weight=.25, measure_every=2, propagator_kind="quadrature_strang2",
            relatives=tuple(plan["relatives"]), collective_step=.25, chains_per_worker=batch)
        elapsed = perf_counter() - start
    return elapsed, run["chains"], np.stack(masks)


def compare_runs(ref, test):
    absolute = {}
    scaled = {}
    exact_fields = []
    for a, b in zip(ref[1], test[1], strict=True):
        exact_fields.append(np.array_equal(a["final_fields"], b["final_fields"]))
        arrays = [("series/" + k, v, b["series"][k]) for k, v in a["series"].items()]
        for group in ("blocks", "channel_raw_sums"):
            for block, data in a[group].items():
                for key, v in data.items():
                    if isinstance(v, np.ndarray):
                        arrays.append((group + "/" + key, v, b[group][block][key]))
        for key, v, w in arrays:
            if v.shape != w.shape or not (np.isfinite(v).all() and np.isfinite(w).all()):
                raise ValueError(f"invalid array: {key}")
            err = np.abs(w - v)
            absolute[key] = max(absolute.get(key, 0.), float(np.max(err)))
            scaled[key] = max(scaled.get(key, 0.), float(np.max(err / np.maximum(1., np.abs(v)))))
    return dict(slice_decisions=int(ref[2].size), differing_decisions=int(np.count_nonzero(ref[2] != test[2])),
                final_fields_exact=all(exact_fields), absolute_errors=absolute, scaled_errors=scaled)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    native = native_layer(args.library)
    ns = (8, 12)
    source_paths = [Path(__file__), Path(__file__).with_name("layer_probe.cpp")]
    source_paths += [root / "dqcp_v2" / (name + ".py") for name in
                     ("cluster_stage1_campaign", "so5_pqmc", "propagator", "sampler", "parallel",
                      "stabilization", "_dd_linalg", "correlators")]
    def dump():
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf8")
    with threadpool_limits(limits=1):
        campaign.warmup_numba_jit()
        result = dict(platform=platform.platform(), python=platform.python_version(), numpy=np.__version__,
                      scipy=scipy.__version__, numba=numba.__version__, blas=threadpool_info(),
                      compiler=subprocess.check_output(["g++", "-dumpfullversion"], text=True).strip(),
                      cpu=next(line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                               if line.startswith("model name")),
                      hashes={str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest() for p in source_paths},
                      scope="warmed 1-worker, 1 warmup + 6 production sweeps, 3 all-channel measurements; run_singlet_chains wall time, including initialization and mask copies",
                      layer_checks=layer_checks(native, ns), layer_times=layer_times(native, ns), workers=[])
        dump()
        for n, batch in ((8, 2), (12, 1)):
            funcs = dict(numba=QuadratureStrang2.layer, cpp=native)
            short_chain(n, batch, funcs["numba"])  # warm geometry-dependent caches
            short_chain(n, batch, funcs["cpp"])
            timings = {k: [] for k in funcs}
            comparisons = []
            for r in range(args.repeats):
                runs = {}
                order = tuple(funcs) if r % 2 == 0 else tuple(reversed(funcs))
                for key in order:
                    runs[key] = short_chain(n, batch, funcs[key])
                    timings[key].append(runs[key][0])
                comparisons.append(compare_runs(runs["numba"], runs["cpp"]))
            ratio = median(timings["numba"]) / median(timings["cpp"])
            result["workers"].append(dict(n=n, batch=batch, seconds=timings, ratio=ratio,
                                          comparisons=comparisons))
            dump()
            print(f"N={n}, batch={batch}: worker wall-time ratio {ratio:.3f}", flush=True)


if __name__ == "__main__":
    main()
