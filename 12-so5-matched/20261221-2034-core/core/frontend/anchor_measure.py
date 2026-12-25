"""Exploratory same-field anchor diagnostics on complete variational-probe/1 packages."""
import argparse
from hashlib import sha256
import math
from pathlib import Path
import re

import numpy as np

from . import analysis, archive, config, protocol, remeasure
from .statistics import covariance_factor


def _check_report(folder, pin):
    """Check v4 provenance and recorded replay gates beyond the matrix reader."""
    path = folder/"report.json"
    info = protocol.load(path)
    if archive.digest(path) != pin:
        raise ValueError("measurement report changed")
    spec, chain = info["spec"], info["chain"]
    tables, tools = spec.get("tables"), spec.get("tools")
    runtime = spec.get("runtime")
    if (not isinstance(runtime, dict) or not isinstance(runtime.get("frontend"), dict)
            or not {"remeasure.py", "vertices.py"} <= runtime["frontend"].keys()
            or any(not isinstance(runtime.get(k), str) or not runtime[k]
                   for k in ("python", "numpy", "scipy"))
            or not isinstance(tables, dict) or set(tables) != {
                "u_hat", "rho", "bridges", "w_anti", "w0", "op_row", "op_value"}
            or not isinstance(tools, dict) or (tools and set(tools) != {"fields", "spot", "blas"})
            or type(spec.get("promote")) is not bool
            or (not tools and (spec["shift"] or spec["promote"] or spec["config"]["trace"] != 2))
            or (tools and spec["config"]["bridge_weight"] <= 0)):
        raise ValueError("incomplete probe provenance")
    pins = [chain.get(k) for k in ("binary_sha256", "blas_sha256", "input_sha256",
                                   "run_id", "checkpoint_sha256")]
    if (spec.get("solver") != pins[0] or spec.get("library") != pins[1]
            or any(not isinstance(x, str) or not re.fullmatch("[0-9a-f]{64}", x)
                   for x in (*pins, *tables.values(), *tools.values(), *runtime["frontend"].values()))):
        raise ValueError("invalid probe identity")
    errors = info.get("errors")
    required = {*remeasure.CHANNELS, "energy", "m2"} | {"block_" + k for k in remeasure.OBS}
    if tools:
        required.update(("weight", "target"))
    if (not isinstance(errors, dict) or not required <= errors.keys()
            or any(type(x) not in (float, int) or not 0 <= x <= 1e-9 for x in errors.values())):
        raise ValueError("incomplete or failed probe checks")


def _inputs(folders):
    """Apply the existing probe checks, then guard against partial field reuse."""
    if len(folders) < 6:
        raise ValueError("need at least three independent chains per fold")
    rows, fields, plan = [], set(), None
    for folder in map(Path, folders):
        spec, row = remeasure._read(folder)
        _check_report(folder, row["sha256"])
        if spec.get("versions") != config.VERSIONS or spec["config"]["n"] < 3:
            raise ValueError("expected current N >= 3 probes")
        if plan is not None and spec != plan:
            raise ValueError("mixed probe specifications")
        plan = spec
        for key in ("streams", "run", "checkpoint", "trajectory"):
            if any(r[key] == row[key] for r in rows):
                raise ValueError("duplicate " + key)
        # Rejections may repeat a field inside a chain. Never count a replay
        # of part of a trajectory in a different package as new information.
        with np.load(folder/"matrices.npz", allow_pickle=False) as raw:
            hashes = raw["field_sha256"]
        if sha256(hashes.tobytes()).hexdigest() != row["trajectory"]:
            raise ValueError("measurement hashes changed")
        seen = {x.tobytes() for x in hashes}
        if fields.intersection(seen):
            raise ValueError("shared field across chains")
        fields.update(seen)
        rows.append(row)
    rows.sort(key=lambda r: sha256(("archive-split-v1/" + r["streams"]).encode()).digest())
    return plan, rows


def _crossfit(y, z, weight, fold):
    """Correct weighted numerators. No held-out row enters its coefficient fit."""
    beta = []
    for held in (0, 1):
        train = fold != held
        x = np.column_stack((y[train], z[train]))
        w = weight[train]
        influence = x - w[:, None] * (x.sum(0) / w.sum())
        influence /= np.max(np.abs(influence)) or 1.
        a, b = influence[:, 0], influence[:, 1:]
        # Fixed trace ridge in code units. Do not solve a null system.
        ridge = np.sum(influence**2)
        beta.append(np.linalg.solve(b.T @ b + ridge*np.eye(b.shape[1]), b.T @ a)
                    if ridge else np.zeros(b.shape[1]))
    beta = np.array(beta)
    return float((y - np.sum(z * beta[fold], axis=1)).sum() / weight.sum()), beta


def _ratios(x, weight):
    denom = analysis._without_each(weight)
    dims = (len(weight),) + (1,) * (x.ndim - 1)
    return x.sum(0)/weight.sum(), analysis._without_each(x)/denom.reshape(dims)


def _matrix(x, weight):
    value, deletes = _ratios(x, weight)
    return dict(value=analysis._complex(value), se=analysis._error(deletes))


def _scalar(value, deletes):
    return dict(value=float(value), se=float(np.linalg.norm(covariance_factor(deletes))),
                delete_one=deletes.tolist())


def _variance_ratio(base, cv):
    # Use the existing plateau binary64 floor only to flag undefined gains.
    for row in (base, cv):
        if row["se"] <= 64*np.finfo(float).eps*abs(row["value"]):
            return None
    ratio = base["se"]/cv["se"]
    result = ratio*ratio
    return result if result > 0 and math.isfinite(result) else None


def _lag(x, pairs, weight, fold):
    """x[chain,anchor,late,early] includes one bridge weight and the M average."""
    # At a fixed lag, increasing early slice puts reflections at opposite ends.
    avg = x.mean(axis=1)
    residual = x - x[:, ::-1].conj().swapaxes(-2, -1)
    y = avg[:, 0, 0].real
    controls = [(avg[:, 0, 1] - avg[:, 1, 0]).real / 2]
    half = len(pairs)//2
    if half:
        controls.append(residual[:, :half, 0, 0].real.mean(axis=1) / 2)
    z = np.column_stack(controls)
    raw, loo = _ratios(y, weight)
    corrected, beta = _crossfit(y, z, weight, fold)
    deleted = []
    for i in range(len(y)):
        keep = np.arange(len(y)) != i
        estimate, _ = _crossfit(y[keep], z[keep], weight[keep], fold[keep])
        deleted.append(estimate)
    deleted = np.array(deleted)
    base, cv = _scalar(raw, loo), _scalar(corrected, deleted)
    result = dict(pairs=pairs, anchors=_matrix(x, weight),
                  reflection_residual=_matrix(residual, weight),
                  all_anchors=_matrix(avg, weight), raw_00=base,
                  controls=_matrix(z, weight), beta_by_held_fold=beta.tolist(),
                  corrected_00=cv, correction=_scalar(corrected - raw, deleted - loo),
                  variance_ratio_raw_over_corrected=_variance_ratio(base, cv))
    if len(pairs) % 2:
        center, center_loo = _ratios(x[:, half, 0, 0].real, weight)
        result.update(center_00=_scalar(center, center_loo),
                      all_minus_center_00=_scalar(raw - center, loo - center_loo))
    return result


def analyze(folders):
    """Report every channel and lag, including equal time when present. No gap fit."""
    plan, rows = _inputs(folders)
    weight = np.array([r["weight"] for r in rows])
    fold = (np.arange(len(rows)) >= len(rows)//2).astype(int)
    chains = [dict(fold=int(k), **{key: row[key] for key in
                    ("streams", "sha256", "run", "checkpoint", "trajectory", "weight")})
              for row, k in zip(rows, fold)]
    by_gap = {}
    for i, (a, b) in enumerate(plan["pairs"]):
        by_gap.setdefault(b-a, []).append(i)
    channels = {}
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        for name in remeasure.CHANNELS:
            x = np.stack([r[name].mean(axis=1) for r in rows])
            channels[name] = []
            for gap, ids in sorted(by_gap.items()):
                ordered = sorted(ids, key=plan["pairs"].__getitem__)
                pairs = [plan["pairs"][i] for i in ordered]
                entry = _lag(x[:, ordered], pairs, weight, fold)
                entry.update(lag_slices=gap, tau=gap*plan["config"]["dt"])
                channels[name].append(entry)
    return dict(schema="anchor-measure/1", status="EXPLORATORY_SAME_FIELDS",
                runtime=protocol.runtime(), spec=plan, chains=chains, channels=channels)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probes", type=Path, nargs="+")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    output = args.output.parent.resolve(strict=True)/args.output.name
    if (protocol.SOURCE in output.parents or
            any(p.resolve() in output.parents for p in args.probes)):
        parser.error("choose a new report outside the source and input packages")
    payload = archive.canon(analyze(args.probes))
    with output.open("xb") as f:
        f.write(payload + b"\n")


if __name__ == "__main__":
    main()
