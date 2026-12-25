"""Read process timings and footprint fields only, outside the scientific comparison."""
import csv
from datetime import datetime
import json
from pathlib import Path

root = Path("score/fresh01")


def read(path):
    return json.loads((root/path).read_text())


def stats(values):
    xs = list(values)
    return dict(total=sum(xs), min=min(xs), max=max(xs), mean=sum(xs)/len(xs))


def span(runs, start, stop):
    begin = min(datetime.fromisoformat(r[start]) for r in runs)
    end = max(datetime.fromisoformat(r[stop]) for r in runs)
    return dict(start_utc=begin.isoformat(), stop_utc=end.isoformat(), wall_s=(end-begin).total_seconds())


def traces():
    slots = {}
    for node in range(5):
        with (root/f"run{node}.rss.csv").open(newline="") as f:
            for r in csv.DictReader(f):
                if r["sample"] != "periodic":
                    continue
                bynode = slots.setdefault(int(r["slot_ns"]), {})
                if node in bynode:
                    raise ValueError("duplicate timing slot")
                bynode[node] = r
    def size(slot):
        return sum(int(r["rss_kib"]) for r in slots[slot].values())
    def at(slot):
        rows = list(slots[slot].values())
        lag = (max(datetime.fromisoformat(r["finished_utc"]) for r in rows) -
               min(datetime.fromisoformat(r["started_utc"]) for r in rows))
        return dict(utc=rows[0]["scheduled_utc"], nodes=len(rows), rss_kib=size(slot),
                    processes=sum(int(r["processes"]) for r in rows),
                    unreadable=sum(int(r["unreadable"]) for r in rows),
                    collection_span_ms=1000*lag.total_seconds())
    common = [s for s, group in slots.items() if len(group)==5]
    return dict(common_slots=len(common), slots=len(slots), peak_common=at(max(common,key=size)),
                peak_observed=at(max(slots,key=size)),
                note="200 ms UTC slots for batch shells and descendants. Shared pages repeat. Short peaks may be missed.")


def report():
    jobs = [read(f"run{i}.time.json") for i in range(5)]
    stages = {k:read(k+".time.json") for k in ("aggregate","predict")}
    resources = read("aggregate/meta.json")["resources"]
    if len(resources)!=64 or any(r["status"] != 0 for r in jobs+list(stages.values())):
        raise ValueError("incomplete accounting")
    rss = [r["max_rss_kib"] for r in resources]
    solver = {k:stats(r["solver"][k] for r in resources)
              for k in ("elapsed_s", "sampling_s", "green_s", "measurement_s", "checkpoint_s")}
    return dict(phase={k:dict(wall_s=v["wall_s"], cpu_s=v["cpu_sys_s"]+v["cpu_user_s"],
                              rusage_maxrss_kib=v["rss_kib"]) for k,v in stages.items()},
                observation=traces(), worker_job_span=span(jobs,"start_utc","stop_utc"),
                worker_job_cpu_s=sum(v["cpu_sys_s"]+v["cpu_user_s"] for v in jobs),
                solver_launch_span=span(resources,"start","end"), solver_timers=solver,
                solver_wall_s=stats(r["wall_s"] for r in resources),
                solver_cpu_s=stats(r["cpu_s"] for r in resources),
                regular_rusage_kib=stats(rss[1:]), audit_rusage_kib=rss[0],
                sum_64_solver_peaks_kib=sum(rss),
                note="Sum of nonconcurrent single-process maxima excludes wrappers. Solver sampling_s includes warmup.")


if __name__ == "__main__":
    with Path("score/resource01/report.json").open("x") as f:
        json.dump(report(), f, indent=2, allow_nan=False)
