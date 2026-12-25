"""Recompute blind decisions using only the sealed curves and Python's stdlib.

Usage: python -B independent_verify.py results.json [--sha256 FILE_DIGEST]
Also accepts a lock plan.json (NO_PLATEAU, or production awaiting results).
The digest, when provided, is for this JSON file, not freeze.sha256.
This verifies the decision layer. It does not remeasure fields or test mixing.
"""
import argparse
from collections import Counter
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import sys


PILOTS = ("pilot", "pilot_deep", "pilot_deeper")
SPIN = ("phi_perp", "dphi", "ddphi", "current_J", "dJ", "phi_para", "tensor_T", "dT")
EPS = 64 * sys.float_info.epsilon


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique(items):
    obj = dict(items)
    require(len(obj) == len(items), "duplicate JSON key")
    return obj


def match(actual, expected, path):
    """Compare exact categorical decisions, allowing roundoff only in floats."""
    if isinstance(expected, dict):
        require(isinstance(actual, dict) and set(actual) == set(expected), path + " keys")
        for k, v in expected.items():
            match(actual[k], v, path + "." + k)
    elif isinstance(expected, (tuple, list)):
        require(isinstance(actual, list) and len(actual) == len(expected), path + " shape")
        for i, v in enumerate(expected):
            match(actual[i], v, f"{path}[{i}]")
    elif isinstance(expected, float):
        require(type(actual) in (int, float) and
                math.isclose(actual, expected, abs_tol=2e-12, rel_tol=2e-11),
                f"{path} sealed={actual} recomputed={expected}")
    else:
        require(type(actual) is type(expected) and actual == expected,
                f"{path} sealed={actual} recomputed={expected}")


def jk(values):
    """Whole-chain jackknife SE via pairwise differences among deletions."""
    n = len(values) - 1
    return math.sqrt(n - 1) / n * math.hypot(*(a - b for a, b in combinations(values[1:], 2)))


def strongest(series, floors, z, windows=None):
    def contrast(i, j):
        diff = [a - b for a, b in zip(series[i], series[j])]
        se = jk(diff)
        limit = z * se + floors[i] + floors[j]
        key = {"intervals": [i, j]} if windows is None else {"windows": [windows[i], windows[j]]}
        return dict(delta=diff[0], se=se, limit=limit, excess=abs(diff[0]) - limit, **key)
    return max((contrast(i, j) for i, j in combinations(range(len(series)), 2)),
               key=lambda x: x["excess"], default=None)


def estimate(packed, cols, times, rule):
    re, im = ([[row[i] for row in plane] for i in cols] for plane in packed)
    y, yi = ([col[0] for col in plane] for plane in (re, im))
    details = dict(times=times, n_chains=len(re[0]) - 1, signal=y, imag=yi)
    z = rule["z"]

    def fail(reason):
        return dict(status=reason, gap=None, se=None, **details)

    if min(map(min, re)) <= 0:
        return fail("NONPOSITIVE_CORRELATOR")
    sy, si = ([jk(col) for col in plane] for plane in (re, im))
    details.update(signal_se=sy, imag_se=si)
    if any(s <= EPS * x for x, s in zip(y, sy)):
        return fail("UNRESOLVED_SIGNAL_SE")
    details["snr"] = [x / s for x, s in zip(y, sy)]
    if min(details["snr"]) < rule["min_snr"]:
        return fail("LOW_SNR")
    if any(abs(v) > z * s + EPS * x for v, s, x in zip(yi, si, y)):
        return fail("IMAGINARY_SIGNAL")
    intervals = [b - a for a, b in zip(times, times[1:])]
    slopes = [[math.log1p((a - b) / b) / h for a, b in zip(left, right)]
              for h, left, right in zip(intervals, re, re[1:])]
    details.update(effective=[s[0] for s in slopes], effective_se=list(map(jk, slopes)))
    if min(map(min, slopes)) <= 0:
        return fail("NONPOSITIVE_EFFECTIVE_GAP")
    floors = [EPS * (1 / h + max(v)) for h, v in zip(intervals, slopes)]
    mean = [math.fsum(row) / len(row) for row in zip(*slopes)]
    gap, se, floor = mean[0], jk(mean), math.fsum(floors) / len(floors)
    if se <= floor or any(x <= f for x, f in zip(details["effective_se"], floors)):
        return fail("UNRESOLVED_GAP_SE")
    check = strongest(slopes, floors, z)
    details.update(contrast=check, relative_se=se / gap)
    if check["excess"] > 0:
        return fail("NONFLAT")
    if gap <= z * se:
        return fail("UNRESOLVED_GAP")
    if se / gap > rule["max_relative_se"]:
        return fail("LARGE_RELATIVE_SE")
    return dict(status="PASS", gap=gap, se=se, delete_gaps=mean[1:], roundoff=floor, **details)


def compare(a, b, z):
    if a["status"] != "PASS" or b["status"] != "PASS":
        return {"status": "FIT_FAILED"}
    change, se = b["gap"] - a["gap"], math.hypot(a["se"], b["se"])
    return dict(delta=change, se=se, status="PASS" if abs(change) <= z * se else "GAP_MISMATCH")


def conflict_at(trials, point, z, pair=None):
    good = [v for v in trials if v["fits"][point]["status"] == "PASS"
            and (pair is None or v["indices"] in pair)]
    f = [v["fits"][point] for v in good]
    bad = strongest([[x["gap"], *x["delete_gaps"]] for x in f],
                    [x["roundoff"] for x in f], z, [v["indices"] for v in good])
    if bad and bad["excess"] > 0:
        return dict(point=point, **bad)


def verify_scan(sealed, decision, z):
    """Resolve ties in diagnostics only. The independently chosen windows stay fixed."""
    ties = []
    require(set(sealed) == set(decision), "selection channels")
    for name, row in decision.items():
        checks = list(row["conflicts"])
        for i, (actual, best) in enumerate(zip(sealed[name]["conflicts"], checks)):
            if best["windows"] != actual["windows"]:
                # Different implementations of log1p can swap tied maxima.
                # Recompute the recorded pair and require its violation to be
                # positive and within rounding distance of the global maximum.
                witness = conflict_at(row["candidates"], best["point"], z, actual["windows"])
                require(witness and math.isclose(best["excess"], witness["excess"],
                                                 abs_tol=2e-13, rel_tol=2e-13),
                        f"{name} recorded conflict is not maximal")
                checks[i] = witness
                ties.append([name, best["point"]])
        match(sealed[name], dict(row, conflicts=checks), "selection." + name)
    return ties


def scan(data, names, times, rule):
    width, z = rule["window"], rule["z"]
    latest, records = {1: {}, 2: {}}, {}
    for name in names:
        trials, conflicts = [], []
        for start in range(len(times) - width + 1):
            cols = list(range(start, start + width))
            t = [times[i] for i in cols]
            fits = {p: estimate(data[p][name], cols, t, rule) for p in PILOTS}
            checks = [dict(depth=d, **compare(fits[PILOTS[d-1]], fits[PILOTS[d]], z))
                      for d in (1, 2)]
            trials.append(dict(indices=cols, times=t, fits=fits, comparisons=checks))
        for p in PILOTS:
            bad = conflict_at(trials, p, z)
            if bad:
                conflicts.append(bad)
        records[name] = dict(candidates=trials, conflicts=conflicts)
        if conflicts:
            continue
        for trial in trials:
            first, second = trial["comparisons"]
            if first["status"] == "PASS" and second["status"] == "GAP_MISMATCH":
                first["veto"] = "DEEPER_MISMATCH"
            for test in (first, second):
                if test["status"] == "PASS" and "veto" not in test:
                    latest[test["depth"]][name] = trial["indices"]
    depth = 1 if len(latest[1]) >= len(latest[2]) else 2
    for name, rec in records.items():
        chosen = latest[depth].get(name, [])
        rec.update(indices=chosen, depth=depth, status="PASS" if chosen else "NO_PLATEAU")
    return records, depth


def production(data, decisions, depth, kept, times, rule):
    result = {}
    for name, row in decisions.items():
        indices = row["indices"]
        if not indices:
            result[name] = dict(status="NO_PILOT_PLATEAU", gap=None, se=None)
            continue
        cols, t = [kept.index(i) for i in indices], [times[i] for i in indices]
        fits = {p: estimate(data[p][name], cols, t, rule) for p in data}
        checks = {a + "__" + b: compare(fits[a], fits[b], rule["z"])
                  for a, b in combinations(sorted(data), 2)}
        main = fits["base_hot"]
        pilot = row["candidates"][indices[0]]["fits"][PILOTS[depth]]
        repeat = compare(pilot, main, rule["z"])
        if any(f["status"] != "PASS" for f in fits.values()):
            status = "PLATEAU_FAILED"
        elif any(c["status"] != "PASS" for c in checks.values()):
            status = "CONTROL_MISMATCH"
        elif repeat["status"] != "PASS":
            status = "PILOT_NOT_REPRODUCED"
        else:
            status = "PASS"
        result[name] = dict(status=status, times=t, fits=fits, checks=checks, replication=repeat,
                            gap=main["gap"] if status == "PASS" else None,
                            se=main["se"] if status == "PASS" else None)
    return result


def curves(panel, points, names, rows, cols):
    require(set(panel) == set(points), "unexpected curve panel")
    for p, entries in panel.items():
        require(set(entries) == set(names), p + " channels")
        for ch, arr in entries.items():
            require(len(arr) == 2 and all(len(plane) == rows for plane in arr) and
                    all(len(row) == cols and all(type(x) in (int, float) and math.isfinite(x)
                                                 for x in row) for plane in arr for row in plane),
                    f"{p}.{ch} requires finite real and imaginary planes of size {rows}x{cols}")


def verify(doc):
    full = doc["schema"] == "blind-results/1"
    policy = doc["policy"] if full else doc
    require(policy["schema"] == "blind-plan/1", "not a blind lock or result")
    base, rule = policy["base"], policy["rules"]
    n = base["n"]
    require(n in (8, 12), "only the registered N=8,12 campaigns are supported")
    for letter, item in (("n", base), ("r", rule)):
        registered = Path(__file__).with_name(f"scale-{letter}{n}.json")
        require(item == json.loads(registered.read_bytes(), object_pairs_hook=unique),
                "differs from " + registered.name)
    names = SPIN + tuple(f"singlet_{k}" for k in base["relatives"])
    pairs = base["pairs"]
    t = [(b - a) * base["dt"] for a, b in pairs]
    require(all(a + b == base["slices"] for a, b in pairs) and
            all(a < b for a, b in zip([0] + t, t)), "invalid registered time grid")

    def grid(label, layers, indices, prod=False):
        pad = layers * rule["padding"]
        scale = 2 if label.startswith("half_") else 1
        cfg = dict(base, task_id=base["task_id"] + "." + label, dt=base["dt"] / scale,
                   slices=scale * (base["slices"] + 2 * pad),
                   pairs=[[(v + pad) * scale for v in pairs[i]] for i in indices])
        if prod:
            cfg.update(warmup=rule["warmup"], block_length=rule["block_length"],
                       init_mode="zeros" if label.endswith("_cold") else "gaussian")
        return cfg

    expected = {p: grid(p, d, range(len(t))) for d, p in enumerate(PILOTS)}
    match(policy["pilot_configs"], expected, "pilot_configs")
    pilot = policy["pilot_curves"]
    curves(pilot, PILOTS, names, 1 + rule["pilot_chains"], len(t))
    decision, depth = scan(pilot, names, t, rule)
    ties = verify_scan(policy["selection"], decision, rule["z"])
    windows = {k: row["indices"] for k, row in decision.items() if row["indices"]}
    kept = sorted({i for indices in windows.values() for i in indices})
    stage = "production" if kept else "NO_PLATEAU"
    require(policy["stage"] == stage and (not full or stage == "production"), "wrong lock stage")
    controls = {}
    if kept:
        for kind in ("base", "deep", "half"):
            for init in ("hot", "cold"):
                label = kind + "_" + init
                controls[label] = grid(label, depth + int(kind == "deep"), kept, True)
    match(policy["configs"], controls, "controls")
    counts = Counter(f["status"] for row in decision.values() for candidate in row["candidates"]
                     for f in candidate["fits"].values())
    output = dict(n=n, stage=stage, pilot_fit_counts=dict(counts), depth=depth, windows=windows,
                  window_times={k: [t[i] for i in cols] for k, cols in windows.items()},
                  tied_conflict_witnesses=ties,
                  conflict_channels=[k for k in names if decision[k]["conflicts"]],
                  total_channels=len(names), production_checked=full)
    if full:
        require(doc["primary"] == "base_hot" and doc["model"]["n"] == n, "wrong primary/model")
        curves(doc["curves"], controls, names, 1 + rule["chains"], len(kept))
        channels = production(doc["curves"], decision, depth, kept, t, rule)
        match(doc["channels"], channels, "channels")
        output.update(control_pairs=len(windows) * 15,
                      outcomes={k: v["status"] for k, v in channels.items()},
                      fit_status={k: {p: fit["status"] for p, fit in channels[k]["fits"].items()}
                                  for k in windows},
                      passed={k: [v["gap"], v["se"]] for k, v in channels.items()
                              if v["status"] == "PASS"})
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--sha256", help="externally recorded SHA-256 of the JSON file")
    args = parser.parse_args()
    raw = args.file.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if args.sha256:
        require(args.sha256.lower() == digest, "wrong JSON digest")
    report = verify(json.loads(raw, object_pairs_hook=unique))
    print(json.dumps(dict(decisions_match=True, sha256=digest, external_pin=bool(args.sha256),
                          **report), indent=2, allow_nan=False))


if __name__ == "__main__":
    try:
        main()
    except (ArithmeticError, IndexError, KeyError, OSError, TypeError, ValueError) as error:
        print(f"verification failed: {error}", file=sys.stderr)
        sys.exit(1)
