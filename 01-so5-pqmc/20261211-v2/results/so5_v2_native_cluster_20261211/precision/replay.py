"""Extract and replay the archived N=4 maximum-condition field on all 64 measured pairs."""
import argparse
from contextlib import nullcontext
import hashlib
import json
import os
from pathlib import Path
import socket
from unittest.mock import patch

import numpy as np


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def save_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf8")


def extract(root, output):
    manifest = root / "dqcp_v2/targeted_v2_runs/N4_g1_main.json"
    audit = root / "results/so5_v2_review_20261211/audit_values.json"
    old = root / "results/so5_v2_cpp_feasibility_20261211/replay_dd.json"
    prior = json.loads(old.read_text(encoding="utf8"))
    doc = json.loads(manifest.read_text(encoding="utf8"))
    case = json.loads(audit.read_text(encoding="utf8"))["precision_replay_N4"]
    cid, sweep, pair = case["chain"], case["sweep"], case["pair"]
    if (cid, sweep, pair) != (24, 43, [65, 80]) or pair not in doc["plan"]["pairs"]:
        raise ValueError("wrong worst field or audit pair")
    entry, = (x for x in doc["checkpoint_files"] if cid in x["chain_ids"])
    ck = root / entry["path"].replace("\\", "/")
    digest = sha(ck)
    if digest != entry["sha256"] or digest != prior["checkpoint_sha256"] or sha(manifest) != prior["manifest_sha256"]:
        raise ValueError("archived source checksum mismatch")
    with np.load(ck, allow_pickle=False) as z:
        i, = np.flatnonzero(z["chain_ids"] == cid)
        if z["worst_max_condition_sweeps"][i] != sweep:
            raise ValueError("wrong sweep in storage")
        field = z["worst_max_condition_fields"][i]
        score = float(z["worst_max_condition_scores"][i])
    out = output / "field.npy"
    np.save(out, field, allow_pickle=False)
    save_json(output / "input.json", {
        **{k: doc[k] for k in ("N", "g", "dt", "slices", "seed", "task_id", "propagator_kind",
                              "propagator_kwargs", "bridge_weight", "bridge_theta0", "bridge_geometry")},
        "field_shape": list(field.shape), "field_sha256": sha(out),
        "chain": cid, "sweep": sweep, "hard_pair": pair, "pairs": doc["plan"]["pairs"],
        "manifest_sha256": sha(manifest), "checkpoint": ck.relative_to(root).as_posix(),
        "checkpoint_sha256": digest, "audit_sha256": sha(audit), "stored_condition": score,
        "source_array": "worst_max_condition_fields",
    })


def run(output, stage):
    from dqcp_v2 import correlators, model, propagator, sampler, stabilization

    spec = json.loads((output / "input.json").read_text())
    path = output / "field.npy"
    if sha(path) != spec["field_sha256"]:
        raise ValueError("transported input SHA-256 mismatch")
    fields = np.load(path, allow_pickle=False)
    p = propagator.make_propagator(spec["propagator_kind"], spec["N"], spec["g"], spec["dt"], **spec["propagator_kwargs"])
    backend = getattr(p, "backend", "numba" if p.use_numba else "numpy")
    if backend != ("numba" if stage == "baseline" else "cpp") or list(fields.shape) != spec["field_shape"]:
        raise ValueError("wrong backend or field shape")
    layers = np.stack([p.layer(x[None]) for x in fields])
    trial = model.trial_frames(p.n)[0][None]
    at_cut = getattr(sampler, "_bridge_weights_at_cut", None)
    capture = patch.object(sampler, "_bridge_weights_at_cut", wraps=at_cut) if at_cut else nullcontext()
    with capture as traced:
        weights = sampler.bridge_log_weights(layers, trial, bridge_weight=spec["bridge_weight"],
                                             theta0=spec["bridge_theta0"], geometry=spec["bridge_geometry"])
    midpoint_calls = [call.kwargs["midpoint"] for call in traced.call_args_list] if traced else None
    pairs = [tuple(p) for p in spec["pairs"]]
    result = stabilization.unequal_time_greens_qr_many(layers, trial, pairs)
    rows = result["pairs"]
    if len(rows) != len(pairs) or tuple(result["dd_promoted_chains"]) != (0,):
        raise ValueError("expected actual DD refinement")
    matrices = {k: np.stack([r[k] for r in rows]) for k in ("density_t1", "density_t2", "H_t1_t2", "G_t2_t1")}
    components = [
        correlators.spin_channels_multiplet(p.n, r["density_t2"], r["density_t1"], r["G_t2_t1"], r["H_t1_t2"])["components"]
        for r in rows
    ]
    arrays = dict(layers=layers, **matrices, **{k: weights[k] for k in ("log_target", "reweight", "log_components")})
    arrays.update({"M_" + k: np.stack([v[k] for v in components]) for k in components[0]})
    if not all(np.isfinite(v).all() for v in arrays.values()):
        raise ValueError("nonfinite replay")
    raw = output / (stage + ".npz")
    np.savez_compressed(raw, **arrays)
    diagnostics = result["diagnostics"]
    green_condition = float(result["chain_max_condition"][0])
    if round(green_condition, 2) != round(spec["stored_condition"], 2):
        raise ValueError("archived condition was not reproduced")
    save_json(output / (stage + ".json"), {
        "stage": stage, "host": socket.gethostname(), "job": os.environ["SLURM_JOB_ID"], "backend": backend,
        "bridge_midpoint_calls": midpoint_calls,
        "bridge_qr": os.environ["DQCP_V2_BRIDGE_QR"], "green_qr": os.environ["DQCP_V2_GREEN_QR"],
        "source_sha256": {m.__name__: sha(Path(m.__file__)) for m in (propagator, sampler, stabilization, correlators)},
        "layer_lib_sha256": sha(Path(os.environ["DQCP_V2_LAYER_LIB"])) if backend == "cpp" else None,
        "actual_dd": list(result["dd_promoted_chains"]), "method": rows[0]["method"], "condition": green_condition,
        "cut_spread": float(result["chain_max_cut_logdet_spread"][0]), "max_qr_residual": float(diagnostics.max_qr_residual),
        "field_sha256": sha(path), "raw_sha256": sha(raw), "pairs": len(rows),
        "component_counts": {k: v.shape[-1] for k,v in components[0].items()},
    })


def compare(output):
    spec = json.loads((output / "input.json").read_text())
    stages = ("baseline", "layer", "bridge", "greens")
    hard = spec["pairs"].index(spec["hard_pair"])
    meta = {stage: json.loads((output / (stage + ".json")).read_text()) for stage in stages}
    changes = {}
    for left, right in (*zip(stages, stages[1:]), ("baseline", "greens")):
        raw_l, raw_r = (output / (s + ".npz") for s in (left, right))
        if sha(raw_l) != meta[left]["raw_sha256"] or sha(raw_r) != meta[right]["raw_sha256"]:
            raise ValueError("output SHA-256 mismatch")
        diffs = {}
        with np.load(raw_l, allow_pickle=False) as a, np.load(raw_r, allow_pickle=False) as b:
            if set(a.files) != set(b.files):
                raise ValueError("different array keys")
            for k in a.files:
                x, y = a[k], b[k]
                if x.shape != y.shape:
                    raise ValueError("different output shape for " + k)
                d = np.abs(x-y)
                summary = {"max_abs": float(d.max()), "max_scaled": float(np.max(d / np.maximum(1., np.abs(x))))}
                if k.startswith("M_") or k in ("density_t1", "density_t2", "H_t1_t2", "G_t2_t1"):
                    summary["hard_pair_abs"] = float(np.max(d[hard]))
                if k.startswith("M_"):
                    summary["max_abs_by_M_index"] = d.max(axis=(0,1)).tolist()
                diffs[k] = summary
        changes[left + "_to_" + right] = {"arrays": diffs, "diagnostic_differences": {
            k: meta[right][k] - meta[left][k] for k in ("condition", "cut_spread", "max_qr_residual")}}
    passed = all(c["max_scaled"] <= 1e-10 for change in changes.values() for c in change["arrays"].values())
    save_json(output / "comparison.json", {
        "input_field_sha256": spec["field_sha256"], "stages": meta, "changes": changes, "passed": passed,
        "tolerance": 1e-10, "pairs": len(spec["pairs"]), "hard_pair": spec["hard_pair"],
        "scope": "backend agreement on one configuration; no new arbitrary-precision certification",
    })
    if not passed:
        raise ValueError("paired raw-array replay exceeded tolerance")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("extract", "baseline", "layer", "bridge", "greens", "compare"))
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    if args.mode == "extract":
        extract(args.root, args.output)
    elif args.mode == "compare":
        compare(args.output)
    else:
        run(args.output, args.mode)
