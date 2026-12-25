"""Open diagnostics only. Cluster runs use tests/perf.sbatch."""
import json
import os
from pathlib import Path
import sys
import tempfile

import numpy as np

from fsdmrg import paired, profile_scan
from fsdmrg.run import atomic_json
from scripts.compare_blind import read, stats
from perf_plan import case_config


def physical_cores(threads):
    cpus = os.sched_getaffinity(0)
    cores = {Path(f"/sys/devices/system/cpu/cpu{c}/topology/thread_siblings_list").read_text()
             for c in cpus}
    if len(cores) != threads:
        raise ValueError(f"unexpected physical affinity {len(cores)}")
    return sorted(c.strip() for c in cores)


def config(n, case):
    if n not in (4, 5, 6, 7, 8):
        raise ValueError("only released controls")
    cfg, scratch = case_config(read(f"configs/blind_N{n}.json"), case)
    if (cfg["N"] != n or cfg["threads"] != int(os.environ["SLURM_CPUS_PER_TASK"])
            or cfg["n_mkl_threads"] != int(os.environ["MKL_NUM_THREADS"])):
        raise ValueError("resource or case mismatch")
    physical_cores(cfg["threads"])
    return cfg, scratch


def run(cfg, storage, role, out):
    parent = {"shared": out, "local": os.getenv("SLURM_TMPDIR", "/tmp"),
              "tmpfs": "/dev/shm"}[storage]
    print("scratch", parent, flush=True)
    # Persistent checkpoints and traces always stay on the shared volume.
    with tempfile.TemporaryDirectory(dir=parent, prefix="open-scan-") as scratch:
        paired.solve(cfg, role, out, Path(scratch), "open-performance", "full")


def check(records, role):
    """Single-role diagnostics. No external spectrum, no blind acceptance."""
    j = int(role == "current")
    prev, last = records[-2:]
    rows = last["checks"]
    if len(rows) != 2-j or len(last["energies"]) != 2-j:
        raise ValueError("missing final states")
    drift = float(np.max(np.abs(np.subtract(prev["energies"], last["energies"]))))
    residual = max(abs(r[k+"_residual"]) for r in rows for k in ("H","L2","C2","parity"))
    good = [np.isfinite(drift), drift <= 1e-9, last["gram_error"] <= 1e-7, last["skew"] <= 1e-8,
            j or last["energies"][1] > last["energies"][0],
            j or last["max_aux_ritz"] < last["sector_floor"]]
    for i, row in enumerate(rows):
        good.extend([abs(row["energy"]-last["energies"][i]) <= 1e-8,
                     abs(row["norm"]-1) <= 1e-8, abs(abs(row["parity"])-1) <= 1e-7])
        for key, goal in (("L2", 2*j), ("C2", 3*j)):
            good.extend([abs(last[key][i]-goal) <= 1e-7,
                         abs(row[key]-last[key][i]) <= 1e-8])
        good.extend(abs(row[k+"_residual"]) <= 1e-6 for k in ("H","L2","C2","parity"))
    return dict(local_checks=bool(all(good)), drift=drift, max_residual=residual,
                parity=[r["parity"] for r in rows], energies=last["energies"])


def report(cfg, role, out):
    data = read(out/"result.json")
    if (data["config"], data["target"], data["freeze_id"]) != (cfg, role, "open-performance"):
        raise ValueError("wrong run")
    records = data["records"]
    if [(r["M"], r["noises"]) for r in records] != [(m, a) for m,a,_ in paired.sweep_plan(cfg)]:
        raise ValueError("schedule changed")
    stages = profile_scan.summarize(out, records)
    timing = stats(out)
    expected = (2*cfg["N"]-1)*(len(cfg["dims"])*cfg["sweeps"]+2)
    if timing["bonds"] != expected or not 0 < timing["min_ndav"] <= timing["max_ndav"] < 4000:
        raise ValueError("incomplete sweep or Davidson limit")
    row = dict(**check(records, role), scan_s=sum(x["sweep_s"] for x in stages),
               scan_kib=max(x["scan"]["upper_kib"] for x in stages),
               used=[x["used"] for x in stages], host=os.uname().nodename)
    atomic_json(out/"summary.json", dict(**row, stages=stages, timing=timing))
    print(json.dumps(row, allow_nan=False))
    if not row["local_checks"] or (role == "pair" and abs(np.prod(row["parity"])-1) > 1e-7):
        raise ValueError("local checks failed, preserve this sample")


if __name__ == "__main__":
    action, n, case, target, folder = sys.argv[1:]
    central = os.getenv("PERF_CENTRAL")
    if central or int(n) == 8:
        if (central not in ("native", "probe", "kernel", "blas", "band", "scanband", "xsmm", "scanxsmm", "scanright", "reuse",
                            "scanx", "scanorder", "scanboth", "davtrace")
                or target != "pair" or int(n) not in (7, 8)
                or case not in ("core32", "dav24", "dav32", "dav48")):
            raise ValueError("open central-bond comparison requires an N=7 or 8 pair")
    cfg, storage = config(int(n), case)
    if action == "run" and central == "davtrace":
        from perf_dav import observe
        with observe(cfg, Path(folder)):
            run(cfg, storage, target, Path(folder))
    elif action == "run" and central:
        from perf_central import observe
        with observe(cfg, Path(folder), central):
            run(cfg, storage, target, Path(folder))
    elif action == "run":
        run(cfg, storage, target, Path(folder))
    elif action == "report":
        report(cfg, target, Path(folder))
    else:
        raise ValueError(action)
