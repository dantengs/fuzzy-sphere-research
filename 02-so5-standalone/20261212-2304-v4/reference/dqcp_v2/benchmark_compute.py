"""Run the Stage-1 full-chain driver with additional per-component regression data.

Run as python -m dqcp_v2.benchmark_compute --help. The same driver can run
against a separately frozen pre-integration package using PYTHONPATH.
"""
import argparse
from collections import defaultdict
from contextlib import ExitStack
from hashlib import sha256
import json
import os
from pathlib import Path
from unittest.mock import patch

import numpy as np
from threadpoolctl import threadpool_limits

from dqcp_v2 import benchmark_native_chain as driver
from dqcp_v2 import parallel, sampler

# Sampling, Green history, spin, tensor mode. Green-only is isolated by
# selecting the Python spin kernel in the benchmark, not in production.
STEPS = {
    "frozen": ("python", "python", "guarded"),
    "python": ("python", "python", "guarded"),
    "sampler": ("cpp", "python", "guarded"),
    "green": ("cpp", "cpp", "guarded"),
    "spin": ("cpp", "cpp", "plain"),
    "guarded": ("cpp", "cpp", "guarded"),
    "replay": ("cpp", "cpp", "guarded"),
}


def run(args):
    sampling, measurement, tensor = STEPS[args.stage]
    os.environ.update(DQCP_V2_SAMPLER_BACKEND=sampling, DQCP_V2_MEASUREMENT_BACKEND=measurement,
                      DQCP_V2_TENSOR_MODE=tensor)
    driver.STAGES[args.stage] = ("cpp", "shared", "cached")
    dst = args.out / f"N{args.n}_r{args.replica}" / args.stage
    if (dst/"timing.json").exists():
        raise FileExistsError(dst)
    orig_sweep = sampler.SlicePCNSampler.sweep
    orig_measure = parallel.measure_spin_all
    orig_bridge = sampler.bridge_log_weights
    orig_warmup = driver.campaign.warmup_numba_jit
    extra = defaultdict(list)
    events = dict(reference_replays=0, near_replays=0, tensor_refinements=0)
    proposed = []
    hooks = ExitStack()

    def capture_bridge(layers, trial, **kw):
        if kw.get("bridge_qr") == "shared":
            proposed[:] = [layers[0].copy()]
        return orig_bridge(layers, trial, **kw)

    def capture_sweep(s):
        proposed.clear()
        if getattr(s, "sampler_backend", "python") != sampling:
            raise ValueError("wrong sampler backend")
        mask = orig_sweep(s)
        decision = (s.layers[0] == proposed[-1]).all(axis=(1, 2))
        if hasattr(s, "last_collective_accepted"):
            np.testing.assert_array_equal(decision, s.last_collective_accepted)
        extra["collective_accept"].append(decision)
        extra["slice_steps"].append(s.steps.copy())
        extra["reweight"].append(s.reweight.copy())
        state = json.dumps([r.bit_generator.state for r in s.rng], sort_keys=True).encode()
        extra["rng_sha256"].append(np.frombuffer(sha256(state).digest(), dtype=np.uint8))
        for key in ("reference_replays", "near_replays"):
            events[key] = int(getattr(s, key, 0))
        return mask

    def capture_measure(*a, **kw):
        result = orig_measure(*a, **kw)
        rows = result["spin_channels"]
        for key in rows[0]["components"]:
            extra["M_" + key].append(np.stack([row["components"][key] for row in rows], axis=1))
        events["tensor_refinements"] += int(result.get("tensor_refinements", 0))
        return result

    def install():
        orig_warmup()
        hooks.enter_context(patch.object(sampler, "bridge_log_weights", capture_bridge))
        hooks.enter_context(patch.object(sampler.SlicePCNSampler, "sweep", capture_sweep))
        hooks.enter_context(patch.object(parallel, "measure_spin_all", capture_measure))
        if args.stage == "green":
            from dqcp_v2 import correlators
            from dqcp_v2.native import spin

            def python_spin(n, pairs):
                keys = ("density_t2","density_t1","G_t2_t1","H_t1_t2")
                rows = [correlators.spin_channels_multiplet(
                    n, *(entry[k] for k in keys), measurement_backend="python") for entry in pairs]
                return rows, dict(refined=0, mode="python")

            hooks.enter_context(patch.object(spin, "multiplets", python_spin))
        if args.stage == "replay":
            from dqcp_v2.native import transport
            original = transport.local_pass
            original_gate = sampler._collective_near

            def inject(obj, *a, **kw):
                mask, targets, weights, near = original(obj, *a, **kw)
                if obj.sweeps in (0, obj.warmup):
                    near[0, 0] = True
                    mask[0, 0] = not mask[0, 0]  # Must be discarded with the tentative sweep.
                return mask, targets, weights, near

            def force_collective(*a, **kw):
                near = original_gate(*a, **kw)
                if len(extra["rng_sha256"]) in (1, (1 if args.short else
                        driver.campaign.STAGE1_SPECS[f"N{args.n}_g1.0"]["warmup_main"])+1):
                    near[0] = True
                return near

            hooks.enter_context(patch.object(transport, "local_pass", inject))
            hooks.enter_context(patch.object(sampler, "_collective_near", force_collective))

    with threadpool_limits(limits=1), hooks, patch.object(driver.campaign, "warmup_numba_jit", install):
        driver.run_stage(args)
    np.savez(dst/"extra.npz", **{k: np.stack(v) for k,v in extra.items()})
    data = dict(events=events, sampling=sampling, measurement=measurement, tensor=tensor,
                extra_sha256=driver.digest(dst/"extra.npz"), driver_sha256=driver.digest(Path(__file__)))
    if args.stage != "frozen":
        from dqcp_v2.native.runtime import compute_provenance
        data["compute"] = compute_provenance(sampling, measurement)
    data["spin"] = "python" if args.stage == "green" else measurement
    driver.write_json(dst/"execution.json", data)
    print(json.dumps(data), flush=True)
    if args.stage == "replay" and events["near_replays"] < (3 if args.short else 4):
        raise AssertionError("threshold replay was not exercised")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--stage", choices=STEPS, required=True)
    cli.add_argument("--n", type=int, choices=(8,12), required=True)
    cli.add_argument("--replica", type=int, choices=(0,1), required=True)
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--short", action="store_true")
    run(cli.parse_args())
