"""Read-only CF1 audit from native blocks and saved fits. No solver or estimator imports."""
import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path

import numpy as np


SOURCE = "92c10e6319b33d822c9872dc9164627f6124df052a6c2c39b6a57d694e12da47"
STATUS = "EXPLORATORY_REUSED_CHAINS"
CHANNELS = ("phi_perp", "dJ", "tensor_T", "dT")
PAIRS = [[0, 0]] + [[j, 0] for j in range(1, 17)] + [[0, j] for j in range(1, 17)]
MODELS = [f"{p}_K{k}_{s}" for p in ("half", "adaptive") for k in (2, 3)
          for s in ("full", "drop_first", "drop_last")]
PROJECT = ("raw", "gevp", "raw_gls", "constrained", "constrained_gls")


def _read(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError("digest mismatch " + str(path))
    return data


def _check(actual, target):
    a, b = np.asarray(actual, float), np.asarray(target, float)
    if a.shape != b.shape or not np.allclose(a, b, atol=1e-9, rtol=1e-9, equal_nan=True):
        raise ValueError(f"inconsistent estimate {a} vs {b}")


def _jackknife(row, values):
    x = np.asarray(values)
    deletes = x[1:].reshape(2, 16)
    se = np.linalg.norm(deletes - deletes.mean(axis=1, keepdims=True))*np.sqrt(15/16)
    _check([row["value"], *row["deletes"]], x)
    _check(row["se"], se if np.isfinite(x).all() else None)
    if row["failed_deletes"] != np.flatnonzero(~np.isfinite(x[1:])).tolist():
        raise ValueError("missing failed deletion")


def _direction(plan, hold, x, w, train, test):
    """Recompute scores and predictions using only training-chain covariance."""
    y = x[train].sum(0)/w[train].sum()
    target = x[test].sum(0)/w[test].sum()
    h = x[train] - np.outer(w[train], y)
    cov = np.cov(h, rowvar=False) / (len(train)*w[train].mean()**2)
    diag = np.diag(np.diag(cov))
    metric = (cov + diag)/2
    nt = len(y)//3
    scale = len(train)/len(test)
    scores, curves, energies = [], [], []
    for name in MODELS:
        fit = plan["fits"][name]
        lo, hi = 1 + name.endswith("first"), nt - name.endswith("last")
        _check(fit["bounds"], [lo, hi])
        k = 2 if "_K2_" in name else 3
        cut = slice(3*(lo-1), 3*hi)
        a = fit["shrinkage"]
        local = ((1-a)*cov + a*diag)[cut, cut]
        for row, mean, factor in ((hold["validation"][name], target, scale), (fit, y, 1)):
            curve = np.full_like(y, np.nan)
            if row["converged"]:
                curve.fill(0.)
                for e, v in zip(row["energy"], row["overlap_at_lo"]):
                    curve += np.kron(np.exp(-e*np.arange(1-lo, nt+1-lo)), np.outer(v, v)[np.triu_indices(2)])
                r = (curve-mean)[cut]
                _check(row["loss"], r @ np.linalg.solve(local, r)/(len(r)*factor))
        r = curve-y
        score = r @ np.linalg.solve(metric, r) + 6*k
        _check(fit["penalty_score"], score)
        if name.startswith("adaptive"):
            scores.append(score)
            curves.append(curve)
            held = hold["validation"][name]
            energies.append(min(held["energy"]) if held["converged"] else np.nan)
    if np.isfinite(scores).all():
        p = np.exp((min(scores)-np.array(scores))/2)
        p /= sum(p)
        _check([plan["weights"][m] for m in MODELS[6:]], p)
        energy = p @ energies
        r = p @ curves - target
        loss = r @ np.linalg.solve(metric, r)/(len(r)*(1+scale))
    else:
        if plan["weights"]:
            raise ValueError("weights despite failed training")
        energy = loss = np.nan
    _check([hold["values"]["average"], hold["prediction"]["average"]], [energy, loss])
    return energy, loss


def _case(case, z, key, cfg):
    streams = z["streams"]
    order = sorted(range(len(streams)), key=lambda j: sha256(("archive-split-v1/"+streams[j]).encode()).digest())
    info, fits = case["input"], case["fits"]
    if (case["status"] != STATUS or info["config"] != cfg or info["channel"] != key
            or info["order"] != order or fits["pair_indices"] != PAIRS or len(fits["paired"]) != 33):
        raise ValueError("wrong identity, split or deletion sequence")
    native = z["native_"+key].real
    dt, nt = cfg["dt"], native.shape[-1]
    width = 2*max(2, int(np.ceil(np.sqrt(nt-2)/2)))
    lo = (nt-width)//2
    _check(case["projection"]["center_bounds"], [lo, lo+width])
    c = z[key][:, :, 1:].real.sum(1)
    x = ((c+c.transpose(0, 1, 3, 2))/2)[:, :, [0, 0, 1], [0, 1, 1]].reshape(len(order), -1)
    weights = z["weight"]
    folds = np.array(order).reshape(2, 16, -1)
    values = []
    for pair, indices in zip(fits["paired"], PAIRS):
        ids = [f[np.arange(1, 17) != j].ravel() for f, j in zip(folds, indices)]
        estimates = []
        for i, j in enumerate(indices):
            train, test = ids[i], ids[1-i]
            mean = native[test].sum((0, 1))/weights[test].sum()
            raw = np.log(mean[lo]/mean[lo+width])/(width*dt)
            e, loss = _direction(fits["training"][i][j], pair[i], x, weights.sum(1), train, test)
            estimates.append([raw, e/dt, loss])
        values.append(np.mean(estimates, axis=0))
    raw, energy, loss = np.array(values).T
    avg = case["spectrum"]["average"]
    _jackknife(case["projection"]["center"]["raw"], raw)
    _jackknife(avg, energy)
    _jackknife(avg["prediction"], loss)
    failed = np.flatnonzero(~np.isfinite(energy) | ~np.isfinite(loss)).tolist()
    if failed != avg["failed_rows"]:
        raise ValueError("incomplete failure reporting")
    return dict(raw=float(raw[0]), average_failed_rows=len(failed))


def audit(source, output, pin):
    report = json.loads(_read(output/"report.json", pin))
    if (report["manifest"] != SOURCE or report["status"] != STATUS or len(report["cases"]) != 8
            or (output/"COMPLETE").read_text() != pin):
        raise ValueError("wrong CF1 release")
    manifest = _read(source/"SHA256SUMS", SOURCE).decode().splitlines()
    hashes = {name: h for h, name in (s.split(None, 1) for s in manifest if s.strip())}
    pins = {c["file"]: c["sha256"] for c in report["cases"]}
    table = list(csv.DictReader(io.StringIO(_read(output/"summary.csv", report["summary_sha256"]).decode())))
    rows, checks = {}, {}
    for n in (8, 12):
        name, data = f"n{n}.json", f"new{n}.npz"
        cfg = json.loads(_read(source/name, hashes[name]))["config"]
        with np.load(io.BytesIO(_read(source/data, hashes[data])), allow_pickle=False) as z:
            for key in CHANNELS:
                file = f"n{n}_{key}.json"
                case = json.loads(_read(output/file, pins[file]))
                checks[file] = _case(case, z, key, cfg)
                for group, obj, names in (("center", case["projection"], PROJECT),
                                          ("uniform", case["projection"], PROJECT),
                                          ("spectrum", case, MODELS+["average"]),
                                          ("odd_control", case["input"], ("raw", "corrected"))):
                    for m in names:
                        row = obj[group][m]
                        rows[str(n), key, group, m] = [row["value"], row["se"]]
    if len(rows) != len(table) or any(r["status"] != STATUS for r in table):
        raise ValueError("incomplete method table")
    for r in table:
        idx = (r["n"], r["channel"], r["family"], r["method"])
        _check([r["value"] or None, r["se"] or None], rows.pop(idx))
    return dict(cases=checks, rows=len(table), refit=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("report_sha256")
    args = parser.parse_args()
    print(json.dumps(audit(args.archive, args.output, args.report_sha256), allow_nan=False))
