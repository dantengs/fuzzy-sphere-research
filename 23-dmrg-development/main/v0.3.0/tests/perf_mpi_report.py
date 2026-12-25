"""Audit explicit open MPI pair runs after serial replay. Run from a deployment with
PYTHONPATH=. python -B tests/perf_mpi_report.py 7 SINGLE_RANK_32 JOB2 ...

The first job fixes the performance baseline. Native Tcomm/Tidle/Twait are rank
averages. They can overlap the algorithm timers and must not be added to them.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np

from local_eigs_report import digest
from perf_run import check, paired, read


def maxdiff(a, b):
    if len(a) != 2 or len(b) != 2:
        raise ValueError("expected two energies")
    return float(np.max(np.abs(np.subtract(a, b))))


def audit(job, n, ref, base):
    root = Path(f"mpi-{job}")
    data = read(root/"replay.json")
    identity = data["identity"]
    cfg, mode = identity["config"], identity["storage_test"]
    t = cfg["threads"]
    if (cfg != dict(ref["config"], threads=t) or identity["test"] != f"open-mpi-{n}"
            or identity["target"] != "pair" or identity["sector"] != [0, 0, 0]
            or mode not in ("shared", "local", "balanced")):
        raise ValueError(f"unexpected input for {job}")
    plan = [(m, len(noise)) for m,noise,_ in paired.sweep_plan(cfg)]
    sweeps, width = sum(k for _,k in plan), 2*n-1
    ranks, hosts = data["ranks"], data["hosts"]
    if not ranks or hosts != [r["host"] for r in ranks] or len(data["wall"]) != len(plan):
        raise ValueError("missing ranks or stages")
    affinity = {(r["host"], cpu) for r in ranks for cpu in r["cores"]}
    if len(affinity) != len(ranks)*t:
        raise ValueError("overlapping cores")
    files = ["replay.json"]
    for i, r in enumerate(ranks):
        files.extend([f"rank-{i}.json", f"scan-{i}.log"])
        if (r != read(root/f"rank-{i}.json") or len(r["cores"]) != t or r["mode"] != mode
                or r["counts"] != ranks[0]["counts"] or len(r["counts"]) != len(ranks)
                or min(r["counts"]) <= 0 or r["gate"]["gate_residual"] > 1e-11
                or r["wall"] != data["wall"] or [(s["M"], s["sweeps"]) for s in r["stages"]] != plan
                or any(s["wall_s"] <= 0 or not 0 < s["peak_kib"] <= r["peak_kib"] for s in r["stages"])):
            raise ValueError(f"bad metadata for {job}, rank {i}")
    if any(max(r["stages"][j]["wall_s"] for r in ranks) != dt for j,dt in enumerate(data["wall"])):
        raise ValueError("MPI stage timing mismatch")
    for label in ("prev", "final"):
        stage = root/label/"generation_00000001"
        path = stage/"manifest.json"
        manifest = read(path)
        if (digest(path) != (stage/"COMPLETE").read_text().strip()
                or manifest["identity"] != identity):
            raise ValueError("checkpoint mismatch")
        if label == "final" and manifest["progress"] != {k:data[k] for k in ("aux","wall","hosts")}:
            raise ValueError("final snapshot differs from replay")
        files.append(str(path.relative_to(root)))

    log = (root/"scan-0.log").read_text(errors="replace")
    counts = list(map(int, re.findall(r"Ndav\s*=\s*(-?\d+)", log)))
    if (len(counts) != sweeps*width or sum(counts) != data["ndav"]
            or not 0 < min(counts) <= max(counts) == data["max_ndav"] < 4000):
        raise ValueError("missing bonds or capped Davidson")
    timers = data["timers_s"]
    for key in ("Time sweep", "Tcomm", "Tidle", "Twait", "Teig", "Tblk"):
        v = list(map(float, re.findall(r"\b"+key+r"\s*=\s*([\d.]+)", log)))
        if len(v) != sweeps or v != timers[key]:
            raise ValueError(f"inconsistent {key}")

    def segment(a, b):
        return dict(sweeps=b-a, ndav=sum(counts[a*width:b*width]),
                    **{k:sum(v[a:b]) for k,v in timers.items()})

    stages, offset = [], 0
    for j,(m,k) in enumerate(plan):
        rows = [r["stages"][j] for r in ranks]
        stages.append(dict(M=m, scan_s=data["wall"][j], rank_peak_kib=[r["peak_kib"] for r in rows],
                           rank_cpu_s=[r["cpu_s"] for r in rows], timers_s=segment(offset, offset+k)))
        offset += k
    quality = check(data["records"], "pair")
    energies = quality["energies"]
    aux = maxdiff(data["aux"], energies)
    local_ok = bool(quality["local_checks"] and abs(np.prod(quality["parity"])-1) <= 1e-7)
    status = Path(f"mpi-{job}.out").read_text().splitlines()
    success = status[-1] == "COMPLETE"
    if (data["local_checks"] != local_ok or data["energies"] != energies or aux != data["aux_error"]
            or success != (local_ok and aux <= 1e-8)
            or (not success and not any("distributed solve failed serial replay" in s for s in status))):
        raise ValueError(f"inconsistent replay for {job}")
    released = maxdiff(energies, ref["records"][-1]["energies"])
    against_mpi = maxdiff(energies, base["energies"]) if base else 0.
    scan = sum(data["wall"])
    return dict(job=job, hosts=hosts, mode=mode, threads_per_rank=t, counts=ranks[0]["counts"],
                passed=success and max(released, against_mpi) <= 1e-8,
                max_dE_released=released, max_dE_mpi=against_mpi, aux_error=aux, **quality,
                scan_s=scan, speedup_vs_1x32=base["scan_s"]/scan if base else 1.,
                scan_core_s=scan*len(ranks)*t, rank_peak_kib=[r["peak_kib"] for r in ranks],
                replay_s=data["replay_s"], replay_peak_kib=data["replay_peak_kib"],
                full=segment(0, sweeps), first_two=segment(0, 2), remaining=segment(2, sweeps),
                stages=stages, sha256={f:digest(root/f) for f in files})


if __name__ == "__main__":
    n, *jobs = map(int, sys.argv[1:])
    if n not in (7, 8) or not jobs or len(set(jobs)) != len(jobs):
        raise ValueError("N=7 or 8 and distinct explicit jobs, baseline first")
    refpath = Path(f"../../v0.3.0/N0{n}-01/pair/result.json")
    ref = read(refpath)
    if ref["config"] != read(f"configs/blind_N{n}.json") or ref["target"] != "pair":
        raise ValueError("released pair mismatch")
    base = audit(jobs[0], n, ref, None)
    if len(base["hosts"]) != 1 or base["threads_per_rank"] != 32:
        raise ValueError("first job must be single rank with 32 physical cores")
    rows = [base] + [audit(job, n, ref, base) for job in jobs[1:]]
    passed = all(r["passed"] for r in rows)
    print(json.dumps(dict(N=n, passed=passed, rows=rows, inputs=digest(Path("inputs.sha256")),
                          released_pair=digest(refpath), report=digest(Path(__file__))),
                     allow_nan=False, indent=2))
    if not passed:
        sys.exit(2)
