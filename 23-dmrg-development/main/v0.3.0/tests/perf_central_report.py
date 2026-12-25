"""Audit released pair controls only, from research-cluster's isolated performance directory.

Pass N, native jobs in subspace order 16 24 32 48, and the separate 16-vector probe.
Use PYTHONPATH=. after the jobs stop. A complete scan rejected by perf_run
remains an explicit failure in the report. Exit 2 after emitting its data.
"""
import json
import re
import sys
from bisect import bisect_left
from pathlib import Path

import numpy as np

from local_eigs_report import digest
from perf_plan import restart_choices
from perf_run import check, paired, profile_scan, read, stats


def group(rows):
    elapsed = sum(r["end"]-r["start"] for r in rows)*1e-9
    return dict(bonds=len(rows), local_s=elapsed, cpu_cores=sum(r["cpu_s"] for r in rows)/elapsed,
                ndav=sum(r["ndav"] for r in rows), max_vector_entries=max(r["length"] for r in rows),
                sampled_peak_kib=max((r["rss"] for r in rows if r["rss"]), default=None))


def probe_summary(mid):
    if any(len(r["residual"]) != 2 or max(r["residual"]) > 1e-9 or r["gram"] > 1e-7 for r in mid):
        raise ValueError("bad central root")
    probes = []
    for r in mid:
        if r["sweep"] not in (0, 7, 8, 9, 12, 15, 17):
            continue
        seq = r["samples"]
        if ([a["cores"] for a in seq] != [8, 16, 32, 32, 16, 8]
                or any(not (a["seconds"] > 0 and a["rel"] <= 1e-10) for a in seq)):
            raise ValueError("bad operator probe")
        # Equal numbers of matvecs for each direction of the thread ladder.
        times = [0.5*(seq[j]["seconds"]+seq[-1-j]["seconds"]) for j in range(3)]
        # CPU time is charged to the process, including any runtime spin waits.
        cpu = [0.5*sum(seq[i]["seconds"]*seq[i]["cpu"] for i in (j,-1-j)) for j in range(3)]
        probes.append(dict(sweep=r["sweep"], bond=r["bond"], length=r["length"],
                           seconds=times, cpu_s=cpu))
    if len(probes) != 21:
        raise ValueError("missing representative central bonds")

    def scaling(part):
        times = np.array([r["seconds"] for r in part])
        avg = np.mean(times, axis=0)
        cpu = np.mean([r["cpu_s"] for r in part], axis=0)
        return dict(samples=len(part), avg_ms=(avg*1000).tolist(), cpu_cores=(cpu/avg).tolist(),
                    speed_vs_8=(avg[0]/avg).tolist(), efficiency_vs_8=(avg[0]/avg/[1, 2, 4]).tolist(),
                    fastest_counts=np.bincount(np.argmin(times, axis=1), minlength=3).tolist())

    return dict(cores=[8, 16, 32], timed_calls_per_point=10, probe_points=probes,
                all_points=scaling(probes), low=scaling([r for r in probes if r["sweep"] < 8]),
                high=scaling([r for r in probes if r["sweep"] >= 8]),
                high_by_bond={b:scaling([r for r in probes if r["bond"] == b and r["sweep"] >= 8])
                              for b in sorted(set(r["bond"] for r in mid))},
                max_rel=max(a["rel"] for r in mid for a in r.get("samples", [])),
                max_residuals=np.max([r["residual"] for r in mid], axis=0).tolist())


def audit(n, job, p, mode, ref, *, restart_keep=None):
    case = "core32" if p == 16 else f"dav{p}"
    root = Path(f"open-{job}-{case}")
    status = Path(f"central-{job}.out").read_text().splitlines()
    node, kind, size, label, mask = status[0].split()
    rejected = status[-1] == "ValueError: local checks failed, preserve this sample"
    if ((status[-1] != "COMPLETE" and not rejected) or (kind, int(size), label) != (mode, n, case)
            or len(set(mask.split(","))) != 32):
        raise ValueError("incomplete or unexpected job")
    result, plan = read(root/"result.json"), read(root/"plan.json")
    cfg, records = result["config"], result["records"]
    expected_cfg = dict(ref["config"], threads=32, subspace=p, n_mkl_threads=1, midmem_noise=False)
    if restart_keep is not None:
        if mode != "native" or restart_keep not in restart_choices(p):
            raise ValueError("unexpected restart test")
        expected_cfg["restart_keep"] = restart_keep
    if (cfg != expected_cfg
            or plan != dict(case=case, config=cfg, scratch="local")
            or result["target"] != "pair" or result["freeze_id"] != "open-performance"
            or [(r["M"], r["noises"]) for r in records] != [(m, a) for m,a,_ in paired.sweep_plan(cfg)]):
        raise ValueError("inputs or schedule changed")
    quality = check(records, "pair")
    de = np.max(np.abs(np.subtract(quality["energies"], ref["records"][-1]["energies"])))
    local_ok = bool(quality["local_checks"] and abs(np.prod(quality["parity"])-1) <= 1e-7)
    if local_ok == rejected or read(root/"full.time")["exit"] != 0:
        raise ValueError("unexpected solver exit or inconsistent recorded decision")
    failed_residuals = [dict(root=i, operator=k, value=r[k+"_residual"])
                        for i,r in enumerate(records[-1]["checks"])
                        for k in ("H","L2","C2","parity") if abs(r[k+"_residual"]) > 1e-6]
    timing = stats(root)
    stages = profile_scan.summarize(root, records)
    rows = [json.loads(s) for s in (root/"central.jsonl").read_text().splitlines()]
    counts = re.findall(r"Site\s*=\s*(\d+)-.*?Ndav\s*=\s*(\d+).*?Tdav\s*=\s*([\d.]+)",
                        (root/"full.log").read_text())
    if not (len(rows) == len(counts) == timing["bonds"] == 18*(2*n-1)
            and 0 < timing["min_ndav"] <= timing["max_ndav"] < 4000):
        raise ValueError("incomplete or capped Davidson")
    times, rss = zip(*(tuple(map(int,x.split())) for x in (root/"full.rss").read_text().splitlines()))
    for i,(r,(b, d, t)) in enumerate(zip(rows,counts)):
        sweep, off = divmod(i, 2*n-1)
        expected = 2*n-2-off if sweep%2 else off
        if (r.get("restart_keep") != restart_keep or r["sweep"] != sweep or r["bond"] != expected or int(b) != expected
                or r["end"] <= r["start"] or (i and rows[i-1]["end"] > r["start"])):
            raise ValueError("callback and log mismatch")
        r["ndav"] = int(d)
        r["rss"] = max(rss[bisect_left(times,r["start"]):bisect_left(times,r["end"])], default=None)
    mid = [r for r in rows if abs(r["bond"]-n+1) <= 1]
    if len(mid) != 54 or abs(sum(float(t) for _,_,t in counts)-group(rows)["local_s"]) > .005*len(rows)+.2:
        raise ValueError("check local clock and callback coverage")
    cgroup = root/"cgroup_peak_bytes"
    out = dict(job=job, host=node, mode=mode, subspace=p,
               passed=bool(local_ok and de <= 1e-8), failed_residuals=failed_residuals,
               final_residuals=[{k:v for k,v in r.items() if k.endswith("_residual")}
                                for r in records[-1]["checks"]],
               max_dE_released=float(de), max_residual=quality["max_residual"],
               drift=quality["drift"], gram=records[-1]["gram_error"],
               worst_ndav=timing["max_ndav"], local=group(rows), central=group(mid),
               by_bond={b:group([r for r in mid if r["bond"]==b]) for b in range(n-2,n+1)},
               scan_s=sum(s["sweep_s"] for s in stages), wall_s=timing["wall_s"],
               scan_peak_kib=max(s["scan"]["upper_kib"] for s in stages),
               process_peak_kib=timing["peak_kib"],
               cgroup_peak_bytes=int(cgroup.read_text()) if cgroup.is_file() else None,
               stages=[dict(M=s["M"],used=s["used"],scan_s=s["sweep_s"],measure_s=s["measure_s"],
                            ndav=s["ndav"],teig_s=s["timers_s"]["Teig"],
                            scan_peak_kib=s["scan"]["upper_kib"],
                            central=group([r for r in mid if first <= r["sweep"] < last]))
                       for s,(first,last) in zip(stages, [(0,8),(8,16),(16,18)])],
               sha256={f:digest(root/f) for f in ("full.log","central.jsonl","full.rss","result.json")})
    if mode == "probe":
        out["operator"] = probe_summary(mid)
    if restart_keep is not None:
        out["restart_keep"] = restart_keep
        out["cpus"] = list(map(int, mask.split(",")))
    return out


if __name__ == "__main__":
    n, *jobs = map(int, sys.argv[1:])
    if n not in (7,8) or len(set(jobs)) != 5 or len(jobs) != 5:
        raise ValueError("N=7 or 8, four native jobs and a separate probe job")
    ref = read(Path(f"../../v0.3.0/N0{n}-01/pair/result.json"))
    native = [audit(n,j,p,"native",ref) for j,p in zip(jobs[:4],(16,24,32,48))]
    probe = audit(n,jobs[-1],16,"probe",ref)
    passed = all(r["passed"] for r in [*native, probe])
    print(json.dumps(dict(N=n, passed=passed, inputs=digest(Path("inputs.sha256")), report=digest(Path(__file__)),
                          native=native, diagnostic=probe), allow_nan=False, indent=2))
    if not passed:
        sys.exit(2)
