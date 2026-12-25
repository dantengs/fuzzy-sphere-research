"""Audit a released pair's live Davidson solves and fixed-problem replays.

Run with PYTHONPATH=. python -B tests/perf_dav_report.py open-JOB-core32
from the private performance deployment. Sweep and bond numbers start at zero.
Each record times a projected eigensolve through its residual check. The first
row includes the two initial actions. A joint hit requires both residuals on
the same row. A stable hit lasts through the end of this replay. Tail costs
include root confirmation rounds and cannot establish safe early stopping.
"""
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

from local_eigs_report import digest
from perf_run import check, paired
from scripts.compare_blind import read, stats


METHODS = ("olsen", "keep4", "diagonal", "none")
PROBES = (7, 8, 17)
STAGES = {"low": range(8), "growth": range(8, 10), "high": range(10, 16),
          "polish": range(16, 18), "all": range(18)}
LEVELS = [10.**i for i in range(3, -10, -1)]
ROOTS = ("root0", "root1", "both")


def validate(row):
    pair = np.asarray(row["final"])
    return bool(pair.shape == (2,) and np.all((pair >= 0) & (pair <= 1e-9))
                and 0 <= row["gram"] <= 1e-7 and 0 <= row.get("energy_err", 0.) <= 1e-8)


def trace(trial, name, key, initial, writer):
    a = np.asarray(trial["rows"], float)
    if a.ndim != 2 or a.shape[1] != 6 or len(a) < 2 or not np.isfinite(a).all():
        raise ValueError(f"invalid Davidson rows {key}")
    m, ck, r0, r1, times, calls = a.T
    drop = np.flatnonzero(np.diff(m) < 0)
    keep = 4 if name == "keep4" else 2
    if not (m[0] == 2 and calls[0] == 2 and ck[0] == 0 and
            np.isin(ck, [0, 1]).all() and np.isin(m, range(2, 17)).all() and
            np.all(m[drop] == 16) and np.all(m[drop+1] == keep+1) and
            np.all(np.diff(calls) == (np.diff(m) != 0)) and np.max(np.diff(m)) <= 1 and
            times[0] > 0 and np.min(np.diff(times)) >= 0 and np.min(a[:, 2:4]) >= 0):
        raise ValueError(f"invalid replay counters {key}")
    joint = np.maximum(r0, r1)
    ok = (validate(trial) and len(a) < 4000 and ck[-1] == 1 and joint[-1] < 1e-9
          and np.allclose(initial, a[0, 2:4], rtol=1e-7, atol=1e-10))
    energy_err = np.asarray(trial["ritz_err"])
    if (energy_err.shape != (len(a), 2) or not np.isfinite(energy_err).all()
            or np.min(energy_err) < 0 or not times[-1] <= trial["elapsed"]):
        raise ValueError(f"invalid local energy history or timer {key}")
    de = energy_err.max(axis=1)
    # The two root histories overlap in time. Only the joint history is additive
    # across solves. Retain missing crossing points on an unsuccessful replay.
    cost = np.column_stack((np.arange(1, len(a)+1), times, calls))
    hits = np.full((3, len(LEVELS), 2, 3), np.nan)
    stable_de = np.full(len(LEVELS), np.nan)
    for j, residual in enumerate((r0, r1, joint)):
        prev = np.zeros((2, 3))
        for i, tol in enumerate(LEVELS):
            under = residual < tol
            first, stable = hits[j, i]
            if under.any():
                first[:] = cost[under.argmax()]
            if under[-1]:
                index = len(a)-np.count_nonzero(np.logical_and.accumulate(under[::-1]))
                stable[:] = cost[index]
                if j == 2:
                    stable_de[i] = de[index]
            delta = hits[j, i] - prev
            writer.writerow([*key, name, ROOTS[j], tol, *first, *delta[0], *stable, *delta[1],
                             *(energy_err[index] if under[-1] else ("", ""))])
            prev = hits[j, i]
    energy_index = len(a)-np.count_nonzero(np.logical_and.accumulate(de[::-1] < 1e-8))
    return dict(hits=hits, total=cost[-1], passed=bool(ok), restarts=len(drop),
                stable_de=stable_de, elapsed=trial["elapsed"],
                energy_hit=cost[energy_index] if energy_index < len(a) else None,
                restart_rises=int(np.sum(joint[drop+1] > joint[drop])),
                ck_back=int(np.sum(np.diff(ck) < 0)), root0_steps=int(np.sum(ck == 0)),
                max_final=max(trial["final"]), energy_err=trial["energy_err"])


def totals(items):
    """A complete fixed set. Never drop rejected trials to form a speed ratio."""
    out = dict(solves=len(items), passed=all(x["passed"] for x in items),
               max_final=max(x["max_final"] for x in items),
               max_dE=max(x["energy_err"] for x in items))
    for field in ("restarts", "restart_rises", "ck_back", "root0_steps"):
        out[field] = sum(x[field] for x in items)
    steps, seconds, calls = np.sum([x["total"] for x in items], axis=0)
    out.update(steps=int(steps), seconds=seconds, matvecs=int(calls),
               instrumented_s=sum(x["elapsed"] for x in items))
    return out


def central(rows):
    items = [r["trials"]["olsen"] for r in rows]
    out = totals(items)
    out.update(native_ndav=sum(r["ndav"] for r in rows),
               native_s=sum(r["native_s"] for r in rows),
               unequal_ndav=sum(int(r["ndav"] != x["total"][0]) for r,x in zip(rows,items)),
               min_overlap_smin=min(r["overlap_smin"] for r in rows),
               initial_median=np.median([r["initial"] for r in rows], axis=0).tolist(),
               initial_max=np.max([r["initial"] for r in rows], axis=0).tolist())
    hits = np.stack([x["hits"] for x in items])
    if not np.isfinite(hits).all():
        return out
    both = hits[:, 2]
    local_de = np.stack([x["stable_de"] for x in items])
    delta = np.diff(hits.sum(axis=0), axis=1, prepend=0)
    total = np.sum([x["total"] for x in items], axis=0)
    out["bands"] = []
    out["tail"] = {}
    if all(x["energy_hit"] is not None for x in items):
        extra = total - np.sum([x["energy_hit"] for x in items], axis=0)
        out["after_local_dE_1e-08"] = dict(steps=int(extra[0]), seconds=extra[1], matvecs=int(extra[2]),
                                           time_fraction=extra[1]/total[1])
    for i, tol in enumerate(LEVELS):
        rebound = int(np.sum(both[:, i, 0, 0] < both[:, i, 1, 0]))
        out["bands"].append([tol, *delta[:, i, 1, :2].ravel().tolist(),
                             int(delta[2, i, 1, 2]), rebound, float(max(local_de[:, i]))])
        if tol in (1e-6, 1e-7, 1e-8, 1e-9):
            tail = total - both[:, i].sum(axis=0)
            out["tail"][f"{tol:.0e}"] = {
                name: dict(steps=int(v[0]), seconds=v[1], matvecs=int(v[2]),
                           step_fraction=v[0]/total[0], time_fraction=v[1]/total[1],
                           matvec_fraction=v[2]/total[2])
                for name, v in zip(("first", "stable"), tail)}
    return out


def audit(root):
    if not re.fullmatch(r"open-\d+-core32", root.name):
        raise ValueError("expected an open core32 diagnostic directory")
    plan = read(root/"plan.json")
    cfg = plan["config"]
    n = cfg["N"]
    if n not in (7, 8) or cfg != dict(read(f"configs/blind_N{n}.json"), threads=32,
                                      n_mkl_threads=1, midmem_noise=False):
        raise ValueError("expected released N=7/8 diagnostic settings")
    result, summary = read(root/"result.json"), read(root/"summary.json")
    records = result["records"]
    if (plan != dict(case="core32", config=cfg, scratch="local") or result["config"] != cfg
            or result["target"] != "pair" or result["freeze_id"] != "open-performance"
            or result["resumed"] or read(root/"full.time")["exit"] != 0 or
            [(r["M"], r["noises"]) for r in records] != [(m,a) for m,a,_ in paired.sweep_plan(cfg)]):
        raise ValueError("wrong run identity or schedule")
    quality = check(records, "pair")
    released = Path(f"../../v0.3.0/N0{n}-01/pair/result.json")
    ref = read(released)
    if ref["target"] != "pair" or ref["config"]["N"] != n or ref["config"]["g"] != cfg["g"]:
        raise ValueError("wrong released pair")
    diff = float(np.max(np.abs(np.subtract(quality["energies"],ref["records"][-1]["energies"]))))
    passed = bool(quality["local_checks"] and abs(np.prod(quality["parity"])-1) <= 1e-7
                  and diff <= 1e-8)
    timing = stats(root)
    counts = re.findall(r"Site\s*=\s*(\d+)-.*?Ndav\s*=\s*(\d+).*?Error\s*=\s*(\S+)",
                        (root/"full.log").read_text())
    rows = [json.loads(s) for s in (root/"dav.jsonl").read_text().splitlines()]
    if not (len(rows) == len(counts) == timing["bonds"] == 18*(2*n-1)
            and 0 < timing["min_ndav"] <= timing["max_ndav"] < 4000):
        raise ValueError("incomplete or capped live scan")
    failures, mid = [], []
    with (root/"dav_bonds.csv").open("w", newline="") as b, (root/"dav_decades.csv").open("w", newline="") as d:
        bonds, decades = csv.writer(b), csv.writer(d)
        fields = ("steps", "s", "matvecs")
        bonds.writerow(["sweep","bond","length","initial_smin","overlap_smin","initial0","initial1","final0","final1",
                        "gram","discarded","native_ndav","native_s","native_pass",
                        *(f"{name}_{k}" for name in METHODS for k in (*fields,"restarts","pass"))])
        decades.writerow(["sweep","bond","solver","target","threshold",
                          *(f"{p}_{k}" for p in ("first","first_delta","stable","stable_delta") for k in fields),
                          "stable_dE0","stable_dE1"])
        for i, (r, (site, count, error)) in enumerate(zip(rows, counts)):
            sweep, off = divmod(i, 2*n-1)
            bond = 2*n-2-off if sweep%2 else off
            key = (sweep, bond)
            if (key != (r["sweep"], r["bond"]) or bond != int(site) or r["end"] <= r["start"]
                    or (i and r["start"] < rows[i-1]["end"]) or len(r["initial"]) != 2
                    or not np.isfinite(r["initial"]).all() or min(r["initial"]) < 0):
                raise ValueError(f"misplaced bond or invalid initial data {key}")
            r["ndav"], r["native_s"] = int(count), (r["end"]-r["start"])*1e-9
            central_bond = abs(bond-n+1) <= 1
            if central_bond:
                mid.append(r)
            if set(r["trials"]) != (set(METHODS) if central_bond and sweep in PROBES else {"olsen"}):
                raise ValueError(f"incomplete or unexpected comparison {key}")
            if not validate(r):
                failures.append([*key, "native"])
            cols = [*key, r["length"], r["initial_smin"], r["overlap_smin"], *r["initial"], *r["final"], r["gram"],
                    float(error), r["ndav"], r["native_s"], validate(r)]
            for name in METHODS:
                if name not in r["trials"]:
                    cols.extend([""]*5)
                    continue
                t = trace(r["trials"][name], name, key, r["initial"], decades)
                r["trials"][name] = t
                cols.extend([*t["total"], t["restarts"], t["passed"]])
                if not t["passed"]:
                    failures.append([*key, name])
            bonds.writerow(cols)
    comparisons = {}
    for s in (*PROBES, "all"):
        group = [r for r in mid if r["sweep"] in (PROBES if s == "all" else [s])]
        comparisons[s] = {k: totals([r["trials"][k] for r in group]) for k in METHODS}
    peak = root/"cgroup_peak_bytes"
    return dict(N=n, run=root.name, host=summary["host"], passed=passed and not failures,
                full_state_passed=passed, failures=failures, max_residual=quality["max_residual"],
                max_dE_released=diff, released_sha256=digest(released),
                drift=quality["drift"], diagnostic_scan_s=summary["scan_s"],
                wall_s=timing["wall_s"], process_peak_kib=timing["peak_kib"],
                scan_peak_kib=summary["scan_kib"], cgroup_peak_bytes=int(peak.read_text()) if peak.exists() else None,
                native_bonds=len(rows), native_ndav=sum(r["ndav"] for r in rows),
                native_s=sum(r["native_s"] for r in rows), comparisons=comparisons,
                band_columns="threshold,delta_steps0,delta_s0,delta_steps1,delta_s1,delta_steps_both,delta_s_both,delta_matvecs_both,rebound_solves,max_local_dE_at_stable_both",
                all_bonds=central(rows),
                central={k: central([r for r in mid if r["sweep"] in ids]) for k,ids in STAGES.items()},
                sha256={f:digest(root/f) for f in ("plan.json","full.log","dav.jsonl","result.json",
                                                   "dav_bonds.csv","dav_decades.csv")},
                report_sha256=digest(Path(__file__)))


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    report = audit(folder)
    (folder/"dav_report.json").write_text(json.dumps(report, allow_nan=False, indent=2)+"\n")
    print(report["run"], report["passed"], report["central"]["all"].get("tail", {}).get("1e-06"))
    if not report["passed"]:
        sys.exit(2)
