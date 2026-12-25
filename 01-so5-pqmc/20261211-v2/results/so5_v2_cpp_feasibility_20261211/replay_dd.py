"""Compare two binary64 layer builders on the archived N4 chain 24, sweep 43."""
import argparse
import hashlib
import json
from pathlib import Path

from compare_layer import native_layer, root
import numpy as np
from threadpoolctl import threadpool_limits

from dqcp_v2.model import trial_frames
from dqcp_v2.propagator import make_propagator
from dqcp_v2.stabilization import unequal_time_greens_qr_many


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def replay(library):
    manifest = root / "dqcp_v2/targeted_v2_runs/N4_g1_main.json"
    doc = json.loads(manifest.read_text(encoding="utf-8"))
    audit_file = root / "results/so5_v2_review_20261211/audit_values.json"
    audit = json.loads(audit_file.read_text(encoding="utf-8"))["precision_replay_N4"]
    cid, sweep, pair = 24, 43, (65, 80)
    if (audit["chain"], audit["sweep"], tuple(audit["pair"])) != (cid, sweep, pair):
        raise ValueError("audit entry does not describe the requested replay")
    entry, = [item for item in doc["checkpoint_files"] if cid in item["chain_ids"]]
    checkpoint = root / entry["path"].replace("\\", "/")
    digest = sha256(checkpoint)
    if digest != entry["sha256"]:
        raise ValueError("checkpoint SHA-256 differs from manifest")
    with np.load(checkpoint, allow_pickle=False) as data:
        index, = np.flatnonzero(data["chain_ids"] == cid)
        if int(data["worst_max_condition_sweeps"][index]) != sweep:
            raise ValueError("saved maximum-condition field belongs to a different sweep")
        stored_condition = float(data["worst_max_condition_scores"][index])
        fields = data["worst_max_condition_fields"][index]
    prop = make_propagator(doc["propagator_kind"], doc["N"], doc["g"], doc["dt"],
                           **doc["propagator_kwargs"])
    if not prop.use_numba or fields.shape != (doc["slices"], prop.n_fields):
        raise ValueError("Numba backend or saved field shape does not match the manifest")
    trial = trial_frames(doc["N"])[0][None]
    native = native_layer(library)
    builders = {"numba": prop.layer, "cpp": lambda x: native(prop, x)}
    layers, greens, diagnostics = {}, {}, {}
    for name, build in builders.items():
        layers[name] = np.stack([build(x[None]) for x in fields])
        result = unequal_time_greens_qr_many(layers[name], trial, (pair,))
        row = result["pairs"][0]
        greens[name] = row
        condition = float(result["chain_max_condition"][0])
        diagnostics[name] = {
            "method": row["method"],
            "dd_promoted": 0 in result["dd_promoted_chains"],
            "condition": condition,
            "condition_minus_checkpoint": condition - stored_condition,
            "matches_audit_condition_to_two_decimals": round(condition, 2) == audit["condition"],
            "cut_logdet_spread_after_refinement": float(result["chain_max_cut_logdet_spread"][0]),
        }
    layer_error = np.max(np.abs(layers["cpp"] - layers["numba"]), axis=(1, 2, 3))
    green_errors = {k: float(np.max(np.abs(greens["cpp"][k] - greens["numba"][k])))
                    for k in ("H_t1_t2", "G_t2_t1", "density_t1", "density_t2")}
    return {
        "manifest": manifest.relative_to(root).as_posix(), "manifest_sha256": sha256(manifest),
        "checkpoint": checkpoint.relative_to(root).as_posix(), "checkpoint_sha256": digest,
        "field_key": "worst_max_condition_fields", "chain_id": cid, "sweep": sweep,
        "root_seed": doc["seed"], "task_id": doc["task_id"], "pair": list(pair),
        "slices": doc["slices"], "n": doc["N"], "g": doc["g"], "dt": doc["dt"],
        "field_shape": list(fields.shape), "cpp_library_sha256": sha256(library),
        "checkpoint_condition_all_pairs": stored_condition, "audit_condition_rounded": audit["condition"],
        "per_backend": diagnostics, "layer_max_abs": float(layer_error.max()),
        "layer_max_abs_by_slice": layer_error.tolist(), "green_max_abs_cpp_minus_numba": green_errors,
        "reference": "Same production Green transport and DD policy, two binary64 layer builders.",
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("library", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with threadpool_limits(limits=1):
        report = replay(args.library)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({k: report[k] for k in ("per_backend", "layer_max_abs",
                                              "green_max_abs_cpp_minus_numba")}, indent=2))
