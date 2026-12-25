"""Independent check of LQ1 result files against archived block sums.

No optimization, known levels or fitting imports. Rebuild physical-unit
residuals, weights, summaries and paired baselines, including failed rows.
"""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.linalg import eigh
from scipy.stats import t


BANDS = {"all": (1, 16, 9), "early": (1, 8, 3), "late": (9, 16, 11)}
TRI = np.triu_indices(3)


def checked(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"digest mismatch: {path}")
    return data


def blocks(root, pin, size):
    report = json.loads(checked(root/"report.json", pin))
    tag = f"n{size}_blocks.npz"
    checked(root/tag, report["files"][tag])
    with np.load(root/tag, allow_pickle=False) as data:
        w = data["weight"].sum(axis=1)
        x = data["tensor_T"].real.sum(axis=1)
    return (x+x.transpose(0, 1, 3, 2))/2, w


def check(actual, expected):
    if actual is None:
        if np.isfinite(expected):
            raise ValueError("unexpected missing value")
    else:
        assert_allclose(actual, expected, rtol=2.e-8, atol=1.e-8)


def ratio(data, group):
    x, w = data
    if group is not None:
        sl = np.split(np.arange(len(w)), 16)[group]
        x, w = np.delete(x, sl, axis=0), np.delete(w, sl)
    mean = x.sum(0)/sum(w)
    diff = x-w[:, None, None, None]*mean
    h = diff[:, 1:, TRI[0], TRI[1]].reshape(len(w), -1)/w.mean()
    return mean, np.cov(h.T)/len(w), len(w)


def residual(fit, mu, inv, lo, hi, k):
    if fit["energy"] is None:
        if any(a["status"] > 0 for a in fit["attempts"]):
            raise ValueError("missing successful fit")
        return np.nan
    v = np.array(fit["overlap"])
    e = np.array(fit["energy"])
    if v.shape != (k, 3) or not (np.diff(e) >= 0).all():
        raise ValueError("bad overlaps or ordering")
    mats = np.array([v.T@np.diag(np.exp(-.08*j*e))@v for j in range(hi-lo+1)])
    r = (mu[lo:hi+1]-mats)[:, TRI[0], TRI[1]].ravel()
    loss = r@inv@r
    check(fit["loss"], loss)
    check(fit["loss"], min(a["loss"] for a in fit["attempts"] if a["status"] > 0))
    return loss


def audit_row(row, inputs, counts):
    samples = {key: ratio(data, row["group"] if key == row["deleted"] else None)
               for key, data in inputs.items()}
    tr, cov, n = samples["train"]
    lam = row["shrink"]
    cov = (1-lam)*cov+lam*np.diag(np.diag(cov))
    sides = list(inputs)[1:]
    vals = {s: {} for s in sides}
    vec = eigh(tr[1], tr[0])[1][:, -1]
    for side in sides:
        mu = samples[side][0]
        proj = vec@mu@vec
        for width in (5, 8):
            for band, arr in (("early", proj[1:width+1]), ("late", proj[-width:])):
                slope = np.polyfit(.08*np.arange(width), np.log(arr), 1)[0] if min(arr)>0 else np.nan
                vals[side][f"{band}.pp{width}"] = -slope
    for band, (first, hi, last) in BANDS.items():
        scores = {}
        for lo in range(first, last+1, 2):
            sl = slice(6*(lo-1), 6*hi)
            inv = np.linalg.inv(cov[sl, sl])
            for k in range(1, 4):
                key = f"{band}.{lo}.{k}"
                for part, (mu, _, count) in samples.items():
                    fit = row[part]["models"][key]
                    loss = residual(fit, mu, inv*(count/n), lo, hi, k)
                    counts["fits"] += 1
                    counts["missing"] += int(not np.isfinite(loss))
                    if part == "train":
                        scores[key] = loss+2*(4*k+6*(lo-first))
                        check(fit["score"], scores[key])
                    else:
                        vals[part][key] = fit["energy"][0] if np.isfinite(loss) else np.nan
                        if lo == first:
                            vals[part][f"{band}.k{k}"] = vals[part][key]
        scores = np.array(list(scores.values()))
        mass = np.exp(.5*(scores.min()-scores))
        weights = mass/mass.sum()
        keys = [f"{band}.{lo}.{k}" for lo in range(first, last+1, 2) for k in range(1, 4)]
        for name, weight in zip(keys, weights):
            check(row["train"]["weights"][band][name], weight)
        for side in sides:
            y = np.array([vals[side][key] for key in keys])
            v = vals[side][band+".avg"] = weights@y
            check(row[side]["quality"][band]["spread"], np.sqrt(weights@(y-v)**2))
    for side in sides:
        for method in ("pp5", "pp8", "avg", "k1", "k2", "k3"):
            vals[side]["drift."+method] = vals[side]["late."+method]-vals[side]["early."+method]
        for term, val in vals[side].items():
            check(row[side]["values"][term], val)
    if "short" in sides:
        vals["difference"] = {k: v-vals["long"][k] for k, v in vals["short"].items()}
    return vals


def _table(n, summary, rows):
    """Human-readable rows for every candidate, including both sensitivity runs."""
    for case in (rows[0], *rows[-2:]):
        shrink = case["shrink"]
        for key, meta in case["train"]["models"].items():
            band = key.split(".")[0]
            for side in ("train", "long", "short"):
                if side not in case:
                    continue
                model = case[side]["models"][key]
                stats = summary[side][key] if side != "train" and shrink == .5 else {}
                yield dict(n=n, shrink=shrink, band=band, start=meta["lo"], end=meta["hi"],
                           states=meta["states"], side=side, n_chains=case[side]["n"],
                           training_weight=case["train"]["weights"][band][key],
                           training_score=meta["score"], loss=model["loss"],
                           lowest=None if model["energy"] is None else model["energy"][0],
                           se=stats.get("se"), failed_deletes=stats.get("failed_deletes"),
                           warnings="|".join(model["warnings"]),
                           statuses="|".join(str(a["status"]) for a in model["attempts"]))


def audit(root, digest, pp1, depth=None, depth_report=None, table=None):
    report = json.loads(checked(root/"report.json", digest))
    if (root/"COMPLETE").read_text() != digest:
        raise ValueError("unpublished result")
    if (report["depth"] is None) != (depth is None):
        raise ValueError("provide matching depth results")
    if depth is not None:
        new = json.loads(checked(depth/"report.json", depth_report))
        if (new["plan"], new["seal"]) != (report["depth"], report["seal"]):
            raise ValueError("wrong short study")
    counts = dict(fits=0, missing=0, summaries=0)
    export = []
    for n in ("8", "12"):
        x, w = blocks(pp1, report["input"], n)
        inputs = dict(train=(x[:128], w[:128]), long=(x[128:], w[128:]))
        if depth is not None:
            inputs["short"] = blocks(depth, depth_report, n)
        tag = f"n{n}_fits.json"
        rows = json.loads(checked(root/tag, report["files"][tag]))
        spec = [(None, None, .5)] + [(side, g, .5) for side in inputs for g in range(16)]
        spec += [(None, None, .25), (None, None, 1.)]
        if [(r["deleted"], r["group"], r["shrink"]) for r in rows] != spec:
            raise ValueError("missing or misordered case")
        vals = {}
        for row in rows:
            side, group = row["deleted"], row["group"]
            if side in ("long", "short") and rows[0]["train"] != row["train"]:
                raise ValueError("held deletion changed training")
            values = audit_row(row, inputs, counts)
            if row["shrink"] == .5:
                vals[side, group] = values
        summary = report["sizes"][n]
        export.extend(_table(n, summary, rows))
        if "short" in inputs:
            mat = summary["matrix"]
            def delta(group=None, role=None):
                a = ratio(inputs["short"], group if role == "short" else None)[0]
                b = ratio(inputs["long"], group if role == "long" else None)[0]
                return (a-b)[:, TRI[0], TRI[1]]
            spread = sum(15*np.var([delta(i, role) for i in range(16)], axis=0)
                         for role in ("long", "short"))
            radius = t.isf(.025/204, 15)*np.sqrt(spread)
            assert_allclose(mat["delta"], delta(), atol=1.e-12)
            assert_allclose(mat["se"], np.sqrt(spread), atol=1.e-12)
            assert_allclose(mat["radius"], radius, atol=1.e-12)
            if mat["excluded_zero"] != np.count_nonzero(abs(delta()) > radius):
                raise ValueError("wrong raw matrix comparison")
        for side, estimates in vals[None, None].items():
            for key, point in estimates.items():
                result = summary[side][key]
                check(result["value"], point)
                var, missing = 0., 0
                for part in inputs:
                    if side not in ("difference", part) and part != "train":
                        continue
                    a = np.array([vals[part, j][side][key] for j in range(16)])
                    missing += int(np.sum(~np.isfinite(a)))
                    var += 15/16*sum((a-a.mean())**2)
                if result["failed_deletes"] != missing:
                    raise ValueError("wrong failure count")
                se = np.sqrt(var) if np.isfinite(point) else np.nan
                check(result["se"], se)
                family = 1
                if side == "long" and key in {"drift.pp5", "drift.pp8", "drift.avg"}:
                    family = 6
                if side == "difference" and key == "all.avg":
                    family = 2
                for sign, bound in zip((-1, 1), result["interval"]):
                    check(bound, point+sign*t.isf(.025/family, 15)*se)
                counts["summaries"] += 1
    if table is not None:
        if any(d.resolve() in table.resolve().parents for d in (root, pp1, depth) if d):
            raise ValueError("write table outside archives")
        with table.open("x", encoding="utf8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(export[0]))
            writer.writeheader()
            writer.writerows(export)
        counts["table_rows"] = len(export)
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("digest")
    parser.add_argument("pp1", type=Path, help="PP1 results folder")
    parser.add_argument("--depth", type=Path, help="exported LQ1 depth results folder")
    parser.add_argument("--depth-report")
    parser.add_argument("--table", type=Path, help="new CSV outside all input archives")
    print(json.dumps(audit(**vars(parser.parse_args()))))
