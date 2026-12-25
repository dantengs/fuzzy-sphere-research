"""Postprocess open diagnostic archives. No solver calls or stopping-rule changes.

Bin each correction by the residual of the root that requested it (before the
next matvec), not the root checked after it. This partitions the actual trace.
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

from perf_dav_report import STAGES, digest, read


def costs(records):
    counts = defaultdict(int)
    seconds = defaultdict(float)

    def add(key, dt):
        counts[key] += 1
        seconds[key] += dt

    total = 0.
    for row in records:
        steps = row["trials"]["olsen"]["rows"]
        total += steps[-1][4]
        add("initial", steps[0][4])
        for a,b in zip(steps,steps[1:]):
            dt = b[4]-a[4]
            j = int(a[1])
            r = a[2+j]
            if b[5] == a[5]:
                if r >= 1e-9 or j != 0:
                    raise ValueError("unexpected root confirmation")
                add("confirmation", dt)
                continue
            if b[5]-a[5] != 1 or r < 1e-9:
                raise ValueError("unexpected correction")
            # Half-open bins. A transient rebound returns to its actual bin.
            lower = next(p for p in range(0, -10, -1) if r >= 10.**p)
            add(f"root{j}/1e{lower}", dt)
    if abs(sum(seconds.values())-total) > 1e-6:
        raise ValueError("time partition mismatch")
    out = dict(solves=len(records), total_s=total, counts=dict(counts), seconds=dict(seconds))
    for p in (-6,-7,-8):
        names = [f"root{j}/1e{i}" for i in range(-9,p) for j in (0,1)]
        cost = sum(seconds[k] for k in names)
        out[f"under_1e{p}"] = dict(corrections=sum(counts[k] for k in names), seconds=cost,
                                     fraction=cost/total, root0_s=sum(seconds[k] for k in names[::2]))
    return out


def summarize(folder):
    report = read(folder/"dav_report.json")
    n = report["N"]
    if n not in (7,8) or digest(folder/"dav.jsonl") != report["sha256"]["dav.jsonl"]:
        raise ValueError("expected the original open trace")
    rows = [json.loads(line) for line in (folder/"dav.jsonl").read_text().splitlines()]
    mid = [r for r in rows if abs(r["bond"]-n+1) <= 1]
    groups = {k:costs([r for r in mid if r["sweep"] in sweeps]) for k,sweeps in STAGES.items()}
    for k, group in groups.items():
        target = report["central"][k]
        if (abs(group["total_s"]-target["seconds"]) > 1e-6 or
                sum(group["counts"].values()) != target["steps"] or
                target["matvecs"] != target["steps"]+group["solves"]-group["counts"].get("confirmation",0)):
            raise ValueError("missing step or mismatched action count")
    return dict(N=n, run=report["run"], passed=report["passed"],
                source=digest(folder/"dav_report.json"), all_bonds=costs(rows), central=groups)


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    summary = summarize(folder)
    with (folder/"dav_cost.json").open("x") as f:
        print(json.dumps(summary, indent=2, allow_nan=False), file=f)
    print(summary["run"], summary["central"]["all"]["under_1e-6"])
