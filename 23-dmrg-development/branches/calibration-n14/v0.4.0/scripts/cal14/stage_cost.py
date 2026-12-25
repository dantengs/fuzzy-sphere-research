"""Reconcile sweep timers with the measured N=14 solver records.

The two-root log stores per-cut timers. Block2 prints a summary after each
single-root sweep. These timers are nested, so their columns are not additive.
"""
from datetime import datetime
import json
import re
from pathlib import Path
import sys

from ledger import INITIAL_FAILURES, ROLES, audit_run, load, need, read, write_csv


def ab_sweeps(log, n):
    # Adapt the sweep split and bond check from v0.3.0 fsdmrg/profile_scan.py and
    # tests/perf_central_report.py. Current receipts have no phase_marks array.
    for block in re.split(r"(?m)^Sweep\s*=\s*", log)[1:]:
        header = re.match(r"(\d+)\s*\|\s*Direction =\s*(forward|backward)\s*\|\s*Bond dimension =\s*(\d+)", block)
        need(header and int(header[3]) > 0, "unknown sweep header")
        site = re.findall(r"Site\s*=\s*(\d+)-.*?Ndav\s*=\s*(\d+).*?Tdav\s*=\s*([\d.]+)", block)
        seq = list(range(2*n-1))
        if header[2] == "backward":
            seq.reverse()
        need([int(s) for s,_,_ in site] == seq and all(0 < int(k) < 4000 for _,k,_ in site)
             and len(re.findall(r"\bSite\s*=\s*\d+-", block)) == len(seq),
             "missing, out-of-order or capped local solve")
        # The next call may print its own stack setup Tread/Twrite lines
        # before its Sweep header. Only use the current sweep's summary.
        need(block.count("Time sweep") == 1, "missing or duplicate block2 summary")
        summary, stop, _ = block[block.index("Time sweep"):].partition("Torth")
        need(stop, "incomplete block2 timing")
        def timer(key):
            times = re.findall(r"\b"+key+r"\s*=\s*([\d.]+)", summary)
            need(len(times) == 1, "ambiguous block2 timer "+key)
            return float(times[0])
        elapsed, solve = timer("Time sweep"), timer("Teig")
        need(0 <= solve <= elapsed and elapsed > 0, "invalid solve fraction")
        yield dict(M=int(header[3]), direction=header[2], sweep_s=elapsed, env_s=None, setup_s=None,
                   solve_s=solve, read_s=timer("Tread"), write_s=timer("Twrite"),
                   napply=None, ndav=sum(int(k) for _,k,_ in site))


def pair_sweeps(records, n):
    for sweep in records:
        cuts = sweep["records"]
        seq = list(range(1, n))
        if sweep["direction"] == "left":
            seq.reverse()
        need(sweep["direction"] in ("left","right") and [c["k"] for c in cuts] == seq, "pair cut mismatch")
        def total(k):
            return sum(c[k] for c in cuts)
        elapsed = sweep["elapsed"]
        need(elapsed > 0 and all(0 <= total(k) <= elapsed for k in ("env","solve","setup"))
             and all(c[k] >= 0 for c in cuts for k in ("env","setup","solve","napply")),
             "inconsistent pair timers")
        yield dict(M=sweep["cap"], direction=sweep["direction"], sweep_s=elapsed, env_s=total("env"),
                   setup_s=total("setup"), solve_s=total("solve"), read_s=None, write_s=None,
                   napply=total("napply"), ndav=None)


def intervals(workers):
    """Count simultaneous distinct g values separately from the number of worker allocations."""
    need(len(set(w["job"] for w in workers))==len(workers),"duplicate worker")
    times = sorted({w[k] for w in workers for k in ("start","end")})
    for lo,hi in zip(times,times[1:]):
        active = [w for w in workers if w["start"]<=lo<w["end"]]
        if not active:
            continue
        values = sorted({w["g"] for w in active})
        complete = [g for g in values if {w["role"] for w in active if w["g"]==g}==set(ROLES)]
        seconds = (datetime.fromisoformat(hi)-datetime.fromisoformat(lo)).total_seconds()
        yield dict(start=lo,end=hi,seconds=seconds,workers=len(active),n_g=len(values),
                   g=" ".join(map(str,values)),n_g_with_three_roles=len(complete),
                   all_roles_g=" ".join(map(str,complete)),
                   jobs=" ".join(w["job"] for w in active))


def settings(rec, cfg, run, log):
    role = run["identity"]["role"]
    pair = role=="pair"
    p = cfg["settings"]
    rows = run["rows"]
    ext = cfg.get("extension")
    if ext:
        tag, = [json.loads(line.partition(" ")[2]) for line in log.splitlines()
                if line.startswith("PAIR_EXTENSION ")]
        need(pair and tag["bundle"]==ext and tag["coupling_mib"]==cfg["cache_mib"],"wrong pair extension")
    return dict(job=rec["job"],phase=cfg["name"],role=role,g=cfg["g"],parent=cfg["parent"],
                start=rec["start"],end=rec["end"],threads=rec["ncores"],host=rec["node"],
                last_cap=rows[-1]["M"],last_actual=rows[-1].get("actual"),sweeps=2*len(rows),
                keep_one=None if pair else p["keep_one"],threshold=None if pair else p["threshold"],
                tol=cfg["local_tolerance"] if pair else None,
                readout=cfg.get("readout","full") if pair else None,extension=ext,
                cache_mib=cfg.get("cache_mib"),svd_retry=cfg.get("svd_retry"),
                svd_recoveries=log.count("SVD_RECOVERED "),plan=run["identity"]["plan"])


def audit(raw, out):
    jobs = {row[0]["job"]:row[0] for row in load(raw, exceptions=INITIAL_FAILURES)}
    rows,workers = [],[]
    for line in (raw/"submissions").read_text().splitlines():
        _, job, phase, role, _, host, cpus, _ = line.split()
        if role not in ROLES or job in INITIAL_FAILURES:
            continue
        cfg = read(raw/phase/"plan.json")
        if cfg["N"] != 14:
            continue
        rec = jobs[job]
        need(rec["name"] == f"g14-{phase}-{role}" and rec["node"] == host and rec["ncores"] == int(cpus),
             "mismatched allocation")
        run, _ = audit_run(raw, phase, role, rec)
        log = (raw/"logs"/(rec["name"]+"-"+job+".out")).read_text(errors="replace")
        workers.append(settings(rec,cfg,run,log))
        if role == "pair":
            sweeps = list(pair_sweeps(run["records"], cfg["N"]))
        else:
            sweeps = list(ab_sweeps(log, cfg["N"]))
        need(len(sweeps) == 2*len(run["rows"]), f"missing measurement {job}")
        for index, r in enumerate(run["rows"]):
            group = sweeps[2*index:2*index+2]
            need(all(a["M"] == r["M"] for a in group) and group[0]["direction"] != group[1]["direction"],
                 "unpaired directions or bond dimensions")
            # Block2 logs omit setup. A sweep cannot take longer than its enclosing call.
            need(sum(a["sweep_s"] for a in group) <= r["dmrg_s"]+.01, "solver timer mismatch")
            for i, a in enumerate(group, 1):
                rows.append(dict(job=job, phase=phase, role=role, g=cfg["g"], threads=int(cpus),
                                 sweep=2*index+i, **a, solve_fraction=a["solve_s"]/a["sweep_s"],
                                 env_fraction=a["env_s"]/a["sweep_s"] if role=="pair" else None))
    need(rows, "no N=14 sweeps")
    out.mkdir(parents=True, exist_ok=True)
    write_csv(out/"sweeps.csv", rows)
    write_csv(out/"workers.csv", workers)
    write_csv(out/"overlap.csv", list(intervals(workers)))


if __name__ == "__main__":
    audit(Path(sys.argv[1]), Path(sys.argv[2]))
