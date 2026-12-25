"""Small fixed-M planning model, interpolating neither g nor the measured thread counts.

All three channels start together. The bound uses the sum of per-worker peaks.
Worker costs assume release at exit. Exclusive-pool cost reserves all selected cores
through completion of the slowest channel. These are estimates, never joint timings.
"""

from itertools import product
from math import isfinite
from pathlib import Path
import sys

from parallel import CASES, controls, mask, need, read, score
from resources import load, summarize, write_csv

CHANNELS = ("pair", "J", "T")
METHOD = {"pair": "optimized", "J": "block2", "T": "block2"}


def candidates(rows):
    cases = {key: [] for key in CHANNELS}
    for r in rows:
        key = r["group"]
        if METHOD.get(key) == r["method"] and key in cases:
            need(r["matched"] is True and r["scaling_ok"] is True, "precision or serial reference")
            need(r["threads"] > 0 and all(isfinite(r[k]) and r[k] > 0 for k in ("elapsed_s","peak_gib")),
                 "invalid worker cost")
            cases[key].append(r)
    for key, seq in cases.items():
        need(seq and len({r["threads"] for r in seq}) == len(seq), "missing or duplicate thread count")
        need({r["M"] for r in seq} == ({3000} if key == "pair" else {4000}), "wrong bond dimension")
    used = [x for seq in cases.values() for x in seq]
    need({r["N"] for r in used} == {12} and len({(r["host"], r["g"]) for r in used}) == 1,
         "mixed host or physical point")
    need(len({r["job"] for r in used}) == len(used), "repeated measurement")
    for group in product(*cases.values()):
        cost = max(r["elapsed_s"] for r in group)
        total = sum(r["threads"] for r in group)
        yield dict(cores=total, **{r["group"]:r["threads"] for r in group}, wall_s=cost,
                   worker_core_h=sum(r["threads"]*r["elapsed_s"] for r in group)/3600,
                   reserved_core_h=cost*total/3600, peak_sum_gib=sum(r["peak_gib"] for r in group),
                   jobs=" ".join(r["job"] for r in group))


def fastest(choices, budgets):
    for budget in budgets:
        valid = [c for c in choices if c["cores"] <= budget]
        need(valid, "core budget too small")
        selected = min(valid, key=lambda c: (c["wall_s"], c["worker_core_h"], c["peak_sum_gib"]))
        yield dict(budget=budget, **selected)


def table(rows):
    choices = list(candidates(rows))
    need(len(choices) == 125, "incomplete grid")
    return list(fastest(choices, [24, 32, 48, 64, 80, 96, 128, 160]))


def concurrent(raw, jobs, plan):
    """Audit a real three-channel run against the individual thread-count controls."""
    cores = set()
    workers, deltas = [], []
    record = dict(budget=plan["budget"], projected_s=plan["wall_s"])
    for key, prefix in zip(CHANNELS, ("p12fast", "epyj", "epyt")):
        role = CASES[key][0]
        nt = plan[key]
        old, new = prefix+str(nt), prefix+"c"+str(nt)
        need(read(raw/new/"plan.json") == dict(read(raw/old/"plan.json"), name=new),
             "different solver plans")
        (a,b), _ = score(raw, jobs, key, [old, new])
        need(a["matched"] and b["matched"] and a["job"] == plan["jobs"].split()[len(workers)]
             and a["total_ndav"] == b["total_ndav"] and a["threads"] == b["threads"] == nt,
             "incompatible three-channel replay")
        task = jobs[b["job"]]
        ids, _ = mask(raw/"logs"/f'g12-{new}-{role}-{b["job"]}.out', task[0], nt)
        need(cores.isdisjoint(ids["siblings"]), "workers overlap physical cores")
        cores.update(ids["siblings"])
        workers.append(task)
        deltas.append(b)
        record.update({key+"_job":b["job"], key+"_s":b["elapsed_s"], key+"_peak_gib":b["peak_gib"]})
    need(len(cores) == plan["cores"] and len({x["host"] for x in deltas}) == 1
         and len({x["g"] for x in deltas}) == 1, "mixed nodes or g")
    stages = [x[-1][0] for x in workers]
    first = min(s["start"] for s in stages)
    last = max(s["finish"] for s in stages)
    overlap = min(s["finish"] for s in stages)-max(s["start"] for s in stages)
    need(overlap > 0, "three solve intervals did not overlap")
    cost = summarize(workers)
    record.update(wall_s=last-first, launch_spread_s=max(s["start"] for s in stages)-first,
                  overlap_s=overlap, projection_ratio=(last-first)/plan["wall_s"],
                  worker_core_h=sum(x["worker_core_h"] for x in deltas))
    for field in ("first_start_to_end_s", "submit_to_end_s", "physical_core_h",
                  "concurrent_sample_gib", "concurrent_stage_bound_gib", "max_gap_s"):
        record[field] = cost[field]
    for field in ("energy","slope","L2","C2"):
        record["max_"+field] = max(x[field] for x in deltas)
    return record


def main(raw, folder):
    jobs = {x[0]["job"]:x for x in load(raw)}
    rows, stages = controls(raw,jobs)
    need(len(rows)==19 and all(r["matched"] for r in rows), "unverified or incomplete controls")
    plans = table(rows)
    results = [concurrent(raw, jobs, p) for p in plans if p["budget"] in (48,96)]
    folder.mkdir(parents=True, exist_ok=True)
    write_csv(folder/"performance.csv", rows)
    write_csv(folder/"pair_stages.csv", stages)
    write_csv(folder/"placement.csv", plans)
    write_csv(folder/"concurrent.csv", results)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
