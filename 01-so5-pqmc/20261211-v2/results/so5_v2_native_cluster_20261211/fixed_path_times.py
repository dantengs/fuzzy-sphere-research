"""Paired, single-core diagnostics of QR cost at the end of the full chains."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_limits
from dqcp_v2 import cluster_stage1_campaign as campaign, model, sampler, stabilization
from dqcp_v2.propagator import QuadratureStrang2


def measure(root, n, replica):
    group = root / "release" / "full" / f"N{n}_r{replica}"
    meta = json.loads((group / "baseline" / "timing.json").read_text())
    checkpoint = group / "baseline" / "checkpoint.npz"
    if sha256(checkpoint.read_bytes()).hexdigest() != meta["checkpoint_sha256"]:
        raise ValueError("raw checkpoint hash differs from baseline")
    with np.load(checkpoint) as stored:
        fields = stored["final_fields"]
    spec = campaign.STAGE1_SPECS[f"N{n}_g1.0"]
    pairs = campaign.build_point_plans(spec)["main"]["pairs"]
    prop = QuadratureStrang2(n, 1., spec["dt"], backend="cpp")
    layers = np.stack([prop.layer(fields[:,i]) for i in range(fields.shape[1])])
    trial = np.stack([model.trial_frames(n)[0]] * len(fields))
    report = dict(n=n, replica=replica, host=os.uname().nodename, job=os.environ["SLURM_JOB_ID"],
                  chain_ids=meta["chain_ids"], cpus=sorted(os.sched_getaffinity(0)),
                  checkpoint_sha256=meta["checkpoint_sha256"])
    old = QuadratureStrang2(n, 1., spec["dt"], backend="numba")
    selected = np.linspace(0, fields.shape[1]-1, 32, dtype=int)
    engines = {"numba": old, "cpp": prop}
    layer_times = {k: [] for k in engines}
    max_layer_error = max(float(np.max(np.abs(old.layer(fields[:,i]) - layers[i]))) for i in selected)
    for repeat in range(6):
        for key in (engines if repeat % 2 == 0 else reversed(engines)):
            start = perf_counter()
            for i in selected:
                engines[key].layer(fields[:,i])
            layer_times[key].append((perf_counter() - start) / len(selected))
    report["layer"] = dict(seconds_per_slice_batch=layer_times, max_abs=max_layer_error,
                           ratio=median(layer_times["numba"])/median(layer_times["cpp"]))
    for name, modes, compute in (
        ("bridge", ("reference","shared"),
         lambda mode: sampler.bridge_log_weights(layers, trial, bridge_qr=mode)),
        ("green", ("reference","cached"),
         lambda mode: stabilization.unequal_time_greens_qr_many(layers, trial, pairs, interval_qr=mode)),
    ):
        times = {mode: [] for mode in modes}
        # Warm both modes (also covers any adaptive DD compilation).
        for mode in modes:
            result = compute(mode)
            if name == "green":
                report["dd_" + mode] = list(result["dd_promoted_chains"])
        for r in range(6):
            for mode in (modes if r % 2 == 0 else reversed(modes)):
                start = perf_counter()
                result = compute(mode)
                times[mode].append(perf_counter()-start)
        report[name] = dict(seconds=times, ratio=median(times[modes[0]])/median(times[modes[1]]))
    (group/"fixed_path_times.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(n, "fixed-path bridge and Green ratios", report["bridge"]["ratio"], report["green"]["ratio"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("index", type=int, choices=range(4))
    args = p.parse_args()
    with threadpool_limits(limits=1):
        measure(args.root, (8,12)[args.index % 2], args.index // 2)
