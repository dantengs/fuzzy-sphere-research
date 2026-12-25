"""Recheck open local replay/seed pairs and profile the released N08-01 pair.

From an isolated performance deployment, run with PYTHONPATH=.
Arguments are pairs of completed replay and seed job IDs, or --space and
individual subspace jobs in that deployment.
"""
import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np

from perf_run import check, paired, profile_scan, read, stats
from perf_plan import cases


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def totals(rows, name):
    return {k: sum(r[name][k] for r in rows) for k in ("calls", "seconds", "action_s")}


def run(job, mode):
    root = Path(f"local-{job}")
    result = read(root/"result.json")
    cfg = result["config"]
    n, width = cfg["N"], 2*cfg["N"]-1
    if (n not in (4, 5, 6, 7) or result["freeze_id"] != "open-local-"+mode
            or result["target"] != "pair" or cfg["threshold"] != 1e-18):
        raise ValueError("unexpected control")
    plan = [(m, noises) for m, noises, _ in paired.sweep_plan(cfg)]
    if plan != [(r["M"], r["noises"]) for r in result["records"]]:
        raise ValueError("unexpected schedule")
    path = root/"local.jsonl"
    rows = [json.loads(s) for s in path.read_text().splitlines()]
    final = check(result["records"], "pair")
    if (len(rows) != width*sum(len(a) for _, a in plan) or not final["local_checks"]
            or abs(np.prod(final["parity"])-1) > 1e-7):
        raise ValueError("missing bonds or failed final state")
    for i, r in enumerate(rows):
        sweep, bond = divmod(i, width)
        if sweep % 2:
            bond = width-1-bond
        if not r["ok"] or (r["index"], r["sweep"], r["bond"]) != (i, sweep, bond):
            raise ValueError("failed or misplaced step")
    methods = ("block",) if mode == "seed" else ("davidson", "block")
    if mode == "space":
        methods += tuple(key for key in cases() if key.startswith("dav"))
    out = dict(job=job, steps=len(rows), max_n=max(r["n"] for r in rows),
               local_sha256=digest(path), result_sha256=digest(root/"result.json"),
               native_s=sum(r["native_s"] for r in rows), final=final)
    for name in methods+("native",):
        residual = np.max([r[name]["residual"] for r in rows], axis=0)
        gram = max(r[name]["gram"] for r in rows)
        err = np.max([np.abs(np.subtract(r[name]["energy"], r["native"]["energy"]))
                      for r in rows], axis=0)
        if not (max(residual) <= 1e-9 and gram <= 1e-7 and max(err) <= 1e-8):
            raise ValueError("bad local pair")
        out[name] = dict(max_residuals=residual.tolist(), gram=gram, max_dE=err.tolist())
        if name != "native":
            out[name].update(totals(rows, name), max_calls=max(r[name]["calls"] for r in rows))
    if mode == "space":
        out["initial_smin"] = min(r["initial_smin"] for r in rows)
        for name in methods:
            smin = min(r[name]["overlap_smin"] for r in rows)
            if not smin >= 1-1e-7:
                raise ValueError(f"doublet subspace mismatch for {name}")
            out[name]["overlap_smin"] = smin
    if mode in ("space", "replay"):
        out["max_solver_dE"] = max(np.max(np.abs(np.subtract(
            r["davidson"]["energy"], r["block"]["energy"]))) for r in rows)
        if not out["max_solver_dE"] <= 1e-8:
            raise ValueError("solver mismatch")
        out["block_fewer_calls"] = sum(r["block"]["calls"] < r["davidson"]["calls"] for r in rows)
        out["block_faster"] = sum(r["block"]["seconds"] < r["davidson"]["seconds"] for r in rows)
        for label, subset in [("after_first", rows[1:]),
                              ("central3", [r for r in rows if abs(r["bond"]-n+1) <= 1])]:
            out[label] = {m: totals(subset, m) for m in methods}
    return cfg, out


def compare(left, right):
    cfg, a = run(left, "replay")
    other, b = run(right, "seed")
    diff = max(abs(np.subtract(a["final"]["energies"], b["final"]["energies"])))
    if cfg != other or not diff <= 1e-8:
        raise ValueError("different inputs or inconsistent final energy")
    return dict(config=cfg, replay=a, seed=b, max_physical_dE=diff)


def open_profile():
    root = Path("../../v0.3.0/N08-01/pair")
    log = root/"full.log"
    timings = stats(root)
    stages = profile_scan.summarize(root, read(root/"result.json")["records"])
    rows = [(int(b), int(d), float(t)) for b, d, t in re.findall(
        r"Site\s*=\s*(\d+)-.*?Ndav\s*=\s*(\d+).*?Tdav\s*=\s*([\d.]+)", log.read_text())]
    teig = timings["timers_s"]["Teig"]
    scan = sum(r["sweep_s"] for r in stages)
    if (len(rows) != 270 or len(rows) != timings["bonds"]
            or any(sorted(b for b,_,_ in rows[i:i+15]) != list(range(15))
                   for i in range(0, len(rows), 15))
            or abs(sum(t for b, d, t in rows)-teig) > 0.005*len(rows)+0.01):
        raise ValueError("recheck timing format")

    def group(items):
        return dict(steps=len(items), ndav=sum(r[1] for r in items),
                    tdav_s=round(sum(r[2] for r in items), 2))

    return dict(log_sha256=digest(log), scan_s=scan, teig_s=teig, wall_s=timings["wall_s"],
                stages=[dict(M=r["M"], ndav=r["ndav"], scan_s=r["sweep_s"],
                             teig_s=r["timers_s"]["Teig"]) for r in stages],
                total=group(rows), central3=group([r for r in rows if 6 <= r[0] <= 8]),
                central5=group([r for r in rows if 5 <= r[0] <= 9]),
                by_bond=[group([r for r in rows if r[0] == b]) for b in range(15)],
                by_sweep=[group(rows[i:i+15]) for i in range(0, len(rows), 15)],
                scan_if_faster_s={str(k):scan-teig+teig/k for k in (1.25, 1.5, 2)})


if __name__ == "__main__":
    if sys.argv[1:2] == ["--space"] and len(sys.argv) > 2:
        results = [dict(config=cfg, space=out) for cfg, out in
                   (run(int(j), "space") for j in sys.argv[2:])]
    else:
        jobs = list(map(int, sys.argv[1:]))
        if not jobs or len(jobs) % 2:
            raise ValueError("pass replay and seed job IDs in pairs")
        results = [compare(a, b) for a, b in zip(jobs[::2], jobs[1::2])]
    print(json.dumps(dict(inputs_sha256=digest(Path("inputs.sha256")),
                          audit_sha256=digest(Path(__file__)),
                          comparisons=results,
                          N08_01_pair=open_profile()), indent=2, allow_nan=False))
