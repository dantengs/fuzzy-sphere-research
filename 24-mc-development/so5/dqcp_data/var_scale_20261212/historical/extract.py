"""Reproduce the Stage 1 main estimates without importing a DQCP solver.

Run with python -B extract.py after reducing the pinned checkpoints to chain_sums.json.
Original and delayed are equal-weight log slopes on all times in each inclusive
window. Endpoints are separate diagnostics. No ED energies are inputs.
"""
import hashlib
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ARCHIVE = ROOT / "results" / "so5_ed_audit_20261212"
KEYS = ("phi_perp", "dJ", "tensor_T", "dT")
SHA = {}


def read(path):
    raw = path.read_bytes()
    SHA[path.relative_to(ROOT).as_posix()] = hashlib.sha256(raw).hexdigest()
    return raw.decode("utf-8-sig")


def rows(name):
    return [json.loads(row) for row in read(ARCHIVE / name).splitlines() if row.strip()]


def require(condition, label):
    if not condition:
        raise ValueError(label)


def estimates(x):
    """First row is full data. All remaining rows delete one whole chain."""
    offset = x[1:] - x[1:].mean(axis=0)
    n = len(offset)
    return x[0], np.sqrt((n-1)/n * (offset**2).sum(axis=0))


def scalar(x):
    v, s = estimates(x)
    u = (x[1:] - x[1:].mean())**2
    return {"value": float(v), "se": float(s),
            "max_chain_variance_share": float(u.max()/u.sum())}


def describe(t, curve):
    v, s = estimates(curve)
    return {"taus": t.tolist(), "values": v.tolist(), "se": s.tolist()}


def energies(t, y, window):
    mask = (t >= window[0] - 1e-9) & (t <= window[1] + 1e-9)
    xx = t[mask]
    np.testing.assert_allclose(xx[[0, -1]], window, rtol=0, atol=1e-12)
    u = xx - xx.mean()
    f = np.log(y[:, mask])
    return {"ols": -(f @ u)/(u @ u), "endpoint": (f[:, 0]-f[:, -1])/(xx[-1]-xx[0])}


def analyze(n, sums, historical, binned, previous):
    path = ARCHIVE / "source" / f"stage1_N{n}_g1.0_main.json"
    doc = json.loads(read(path))
    digest = SHA[path.relative_to(ROOT).as_posix()]
    plan = doc["plan"]
    t = np.array(plan["taus"])
    ids = doc["completed_chain_ids"]
    count = len(ids)
    archived = [r for r in historical if r["N"] == n and r["arm"] == "main"]
    jk_rows = [r for r in previous if r["N"] == n and r["arm"] == "main"]
    require(len(archived) == len(jk_rows) == 1, "One archive per main arm required")
    audit, jk = archived[0], jk_rows[0]
    require(doc["N"] == n and doc["g"] == 1 and doc["dt"] == 0.04, "Wrong simulation")
    require(jk["hashes"] == [digest] and audit["manifest_sha256"] == digest, "Manifest SHA")
    require(jk["ns"] == [count] and audit["chains"] == count, "Archive size")
    files = doc["checkpoint_files"]
    require(ids == sums["chain_ids"] == list(range(count)) ==
            [i for f in files for i in f["chain_ids"]], "Chain ids")
    require(sums["sha256"] == [f["sha256"] for f in files], "Checkpoint SHA")
    pairs = np.array(plan["pairs"]).reshape(len(t), 4, 2)
    np.testing.assert_array_equal(pairs, plan["time_plan"]["anchor_pairs"])
    np.testing.assert_allclose((pairs[:, :, 1]-pairs[:, :, 0])*doc["dt"],
                               np.repeat(t[:, None], 4, axis=1))
    np.testing.assert_allclose(pairs.sum(axis=2).mean(axis=1), doc["slices"])
    w = np.array(sums["weight"])
    require(w.shape == (count,) and np.all(np.isfinite(w) & (w > 0)), "Chain weights")
    base = plan["multiplet_fit_window"]
    windows = {"original": base, "delayed": [round(a+.20, 2) for a in base]}
    common = np.arange(24, 81 if n == 8 else 97, 8)/100
    subset = np.isin(t, common)
    np.testing.assert_array_equal(t[subset], common)
    config = {k:doc[k] for k in ("N", "g", "dt", "slices", "theta", "status", "seed",
              "task_id", "init_mode", "warmup", "measure_every", "block_length",
              "propagator_kind", "propagator_kwargs", "step", "collective_step",
              "bridge_weight", "bridge_theta0", "bridge_geometry")}
    config.update(n_chains=count, n_planned=len(doc["planned_chain_ids"]), blocks=3,
                  n_anchors=4, taus=plan["taus"], pairs_by_tau=pairs.tolist())
    features, channels = {}, {}
    for key in KEYS:
        x = np.array(sums[key])
        require(x.shape == (count, len(t)) and np.all(np.isfinite(x)), "Numerator grid")
        ref, = [r for r in binned if r["N"] == n and r["arm"] == "main"
                and r["family"] == "stage" and r["ch"] == key]
        require(ref["manifest"] == digest and ref["t"] == plan["taus"], "Bin manifest")
        np.testing.assert_allclose(x.reshape(-1, ref["bin_size"], len(t)).sum(axis=1),
                                   ref["bins"], rtol=1e-12, atol=1e-9)
        u = x - x.mean(axis=0)
        np.testing.assert_allclose(u.T @ u, ref["M2"], rtol=1e-10, atol=1e-7)
        total = x.sum(axis=0)
        curve = np.vstack([total/w.sum(), (total-x)/(w.sum()-w)[:, None]])
        require((curve > 0).all(), "Nonpositive full or leave-one-out curve")
        values = {"curve": describe(t, curve), "common_curve": describe(t[subset], curve[:, subset])}
        if "summary" in doc:
            old_curve = doc["summary"]["multiplet_curves"][key]
            for field in ("taus", "values", "se"):
                np.testing.assert_allclose(values["curve"][field], old_curve[field],
                                           rtol=1e-10, atol=1e-12)
        fits = {}
        for label, window in windows.items():
            fits[label] = energies(t, curve, window)
            values[label] = {name:scalar(z) for name, z in fits[label].items()}
            values[label]["window"] = window
            for name, z in fits[label].items():
                features[f"{key}.{label}.{name}"] = z
            prior = jk["result"][key]["values"][label]
            result = estimates(fits[label]["ols"])
            np.testing.assert_allclose(result, (prior["estimate"], prior["se"]), atol=2e-11, rtol=0)
            if label == "original":
                np.testing.assert_allclose(result, audit["estimates"][key], atol=2e-11, rtol=0)
        values["delayed_minus_original"] = {
            name:scalar(z - fits["original"][name]) for name, z in fits["delayed"].items()}
        values["archive_original_ols"] = dict(zip(("value", "se"), audit["estimates"][key]))
        channels[key] = values
    z = np.column_stack(list(features.values()))[1:]
    z -= z.mean(axis=0)
    return {"config": config, "manifest_sha256": digest, "checkpoint_sha256": sums["sha256"],
            "channels": channels, "covariance_order": list(features),
            "covariance": ((count-1)/count * (z.T @ z)).tolist()}


def main():
    read(Path(__file__).resolve())
    read(HERE / "reduce_stage1.py")
    sums = json.loads(read(HERE / "chain_sums.json"))
    historical = rows("source/stage_audit.jsonl")
    binned = rows("reprocess/ensembles.jsonl")
    previous = rows("reprocess/chain_jk.jsonl")
    output = {str(n): analyze(n, sums[str(n)], historical, binned, previous) for n in (8, 12)}
    output["method"] = {
        "scope": "Stage 1 main, g=1 only. N=8 is a 256-chain snapshot of a planned 512.",
        "curve": "Sum of weighted real numerators across all three blocks, four anchors averaged, divided by sum of weights.",
        "ols": "Negative slope of log C vs tau, equal weight on each point in the inclusive window.",
        "endpoint": "log(C(lo)/C(hi))/(hi-lo). This is distinct from the archived OLS.",
        "delayed": "Original window translated by +0.20.",
        "se": "Delete-one-whole-chain jackknife. Center is the full sample, no bias correction.",
        "validation": "Checked chain IDs and digests, 8-chain bins, second moments, original and delayed OLS including SE, N12 full curve and SE."
    }
    output["source_sha256"] = SHA
    (HERE / "historical.json").write_text(json.dumps(output, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    for n in ("8", "12"):
        for key, v in output[n]["channels"].items():
            print(n, key, *(f"{v[w][k]['value']:.6f}({v[w][k]['se']:.6f})"
                            for w in ("original", "delayed") for k in ("ols", "endpoint")))


if __name__ == "__main__":
    main()
