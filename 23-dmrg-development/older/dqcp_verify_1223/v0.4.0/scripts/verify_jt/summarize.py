"""Reconcile raw measurements with exact input fingerprints and Slurm outcomes.

Run in the archived results folder or the original private run directory.
Only reads recorded outputs. No model, MPO or checkpoint states are loaded.
"""
import csv
from collections import defaultdict
from datetime import datetime
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
from statistics import mean
import sys


def load(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def emit(rows):
    w = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
    w.writeheader()
    w.writerows(rows)


def slurm():
    out = {}
    for job in Path("submissions").read_text().split():
        pair = (s.split("=", 1) for s in Path(f"logs/{job}.final").read_text().split() if "=" in s)
        fields = dict(pair)
        require(job not in out and fields["JobId"] == job, f"duplicate or wrong ID {job}")
        require(fields["BatchHost"] == "epyc7j13-256-2", f"wrong host {job}")
        start, end = (datetime.fromisoformat(fields[k]) for k in ("StartTime", "EndTime"))
        seconds = int((end-start).total_seconds())
        threads = int(fields["CPUs/Task"])
        row = dict(job=job, job_name=fields["JobName"], state=fields["JobState"],
                   exit_code=fields["ExitCode"], submit=fields["SubmitTime"],
                   start=fields["StartTime"], end=fields["EndTime"], elapsed_s=seconds,
                   physical_cores=threads, allocated_logical_cpus=int(fields["NumCPUs"]),
                   physical_core_s=threads*seconds)
        out[job] = row
    return out


def replay(jobs):
    manifests = {digest(Path(m+".sha256")):m
                 for m in ("pilot", "native", "paired", "half", "fixed", "cuts")
                 if Path(m+".sha256").exists()}
    for path in sorted(Path("replay").glob("*/*.json")):
        run = load(path)
        n, target, job = run["n"], run["role"], run["job"]
        require(job == path.parent.name and path.stem == run["mode"], f"wrong file {path}")
        require(jobs[job]["state"] == "COMPLETED" and jobs[job]["exit_code"] == "0:0",
                f"job {job} failed")
        root = Path(f"N{n}-{target}")
        if n == 10:
            root = (Path("public") if Path("public/N10-current").exists()
                    else Path("../n10_jt"))/root
        record, check = load(root/"result.json"), load(root/"checked.json")
        src = record["identity"]
        generation = len(record["records"])
        fp = digest(root/f"checkpoints/generation_{generation:08d}/manifest.json")
        require(fp == run["fingerprint"] and src["target"] == target and src["config"]["N"] == n
                and check["identity"] == src and run["outputs_agree"], f"wrong input {path}")
        old, values = check["measured"], run["results"]
        keys = ("H", "L2", "C2")
        require(set(values) == set(keys), f"missing operator {path}")
        norm = max(abs(1.-values[k]["norm"]) for k in keys)
        mean = max(abs(old[k]-values[k]["value"]) for k in keys)
        residual = max(abs(old[k+"_residual"]-values[k]["residual"]) for k in keys)
        last = record["records"][-1]
        sweep = max(abs(last["energies" if k == "H" else k][0]-values[k]["value"]) for k in keys)
        fock = None
        if n == 6:
            direct = load(root/"small.json")
            fock = max(max(abs(direct[k]["mean"]-values[k]["value"]),
                           abs(direct[k]["residual"]-values[k]["residual"])) for k in keys)
        worst = max(mean, residual, sweep, fock or 0.)
        require(norm < 1.e-9 and worst == run["max_abs_error"] and worst < 1.e-8,
                f"identity or observable mismatch {path}")
        require(all((old[k+"_residual"] <= 1.e-6) == (values[k]["residual"] <= 1.e-6)
                    for k in keys), f"residual classification changed {path}")
        row = dict(job=job, source=manifests[run["input_hash"]], n=n, target=target,
                   method=run["mode"], seconds=run["timing_s"], setup_s=run["setup_s"],
                   cpu_s=run.get("cpu_s"), rss_kib=run["peak_kib"],
                   norm_error=norm, delta_mean=mean, delta_residual=residual,
                   delta_last_sweep=sweep, delta_fock=fock, max_check_error=worst)
        for k in keys:
            row[k+"_s"] = values[k]["total_s"]
            row[k+"_contraction_s"] = values[k]["columns_s"]
        for stem in ("L", "R", "half_L", "half_R"):
            for suffix in ("_products", "_distinct"):
                row[stem+suffix] = run["stats"].get(stem+suffix)
        for k in ("cut", "side_L_s", "side_R_s", "form_L_s", "form_R_s"):
            row[k] = run["stats"].get(k)
        if run["mode"].startswith("cut"):
            actual = row["cut"]
            expected = n+{"cutL": -1, "cut0": 0, "cutR": 1}[run["mode"]]
            require(actual == expected, f"wrong cut {path}")
            pieces = [row[k] for k in ("side_L_s", "side_R_s", "form_L_s", "form_R_s")]
            total = sum(values[k]["columns_s"] for k in keys)
            require(min(pieces) > 0. and sum(pieces) <= total, f"bad timings {path}")
        yield row


def mixed(jobs):
    """Extract the N=4 deliberately non-eigenstate checks from the raw logs."""
    for job, fields in jobs.items():
        if fields["job_name"] not in ("qr4-mixed", "qr4-cuts"):
            continue
        require(fields["state"] == "COMPLETED" and fields["exit_code"] == "0:0",
                f"mixed-state job {job} failed")
        path = Path("logs") / f'{fields["job_name"]}-{job}.out'
        cuts = (4,) if fields["job_name"] == "qr4-mixed" else (3, 4, 5)
        expect = {(t, k, c) for t in ("current", "stress")
                  for k in ("H", "L2", "C2") for c in cuts}
        seen = set()
        for line in path.read_text().splitlines():
            if not line.startswith("RANDOM "):
                continue
            case = json.loads(line[7:])
            target = case["role"]
            require(case["n"] == 4 and case["g"] == .613 and
                    case["seed"] == 1223040+int(target == "stress"), f"wrong mixed input {path}")
            for label, values in case["rows"].items():
                key, _, pos = label.partition("@")
                cut = int(pos or 4)
                point = target, key, cut
                require(point not in seen and point in expect, f"wrong mixed case {path}")
                seen.add(point)
                dm = abs(values["mean"]-values["computed_mean"])
                dr = abs(values["residual"]-values["computed_residual"])
                require(values["residual"] >= .01 and
                        max(dm, dr) <= values["max_error"] < 1.e-10, f"mixed mismatch {path}")
                yield dict(job=job, target=target, seed=case["seed"], basis_size=case["size"],
                           operator=key, cut=cut, fock_norm=values["norm"],
                           fock_mean=values["mean"], fock_residual=values["residual"],
                           delta_mean=dm, delta_residual=dr, max_check_error=values["max_error"])
        require(seen == expect, f"incomplete mixed-state test {path}")


def performance(rows):
    by_key = defaultdict(list)
    for row in rows:
        by_key[row["n"], row["target"], row["method"]].append(row)
    for (n, target, mode), runs in sorted(by_key.items()):
        baseline = by_key[n, target, "baseline"]
        times = [r["seconds"] for r in runs]
        rss = max(r["rss_kib"] for r in runs)
        result = dict(n=n, target=target, method=mode, count=len(runs),
                      jobs=" ".join(r["job"] for r in runs),
                      seconds_mean=mean(times), seconds_min=min(times), seconds_max=max(times),
                      max_rss_gib=rss/2**20, speedup=mean(r["seconds"] for r in baseline)/mean(times),
                      rss_reduction=1.-rss/max(r["rss_kib"] for r in baseline),
                      max_check_error=max(r["max_check_error"] for r in runs))
        # Some early controls predate process_time. Compare only the
        # subset with both timers when reporting mean active CPU cores.
        timed = [r for r in runs if r["cpu_s"] is not None]
        result["timed_count"] = len(timed)
        result["mean_cores"] = (sum(r["cpu_s"] for r in timed) /
                                sum(r["seconds"] for r in timed)) if timed else None
        for k in ("setup_s", "H_s", "L2_s", "C2_s"):
            result[k] = mean(r[k] for r in runs)
        yield result


def spectrum():
    # Use decimal text to keep roundoff of the comparison separate from
    # differences in the saved binary64 measurements. No solver input.
    src = Path("levels.csv") if Path("levels.csv").exists() else Path("../n10_jt/levels.csv")
    with src.open() as f:
        levels = {r["state"]: Decimal(r["E_dmrg"]) for r in csv.DictReader(f)
                  if r["N"] == "10" and r["g"] == "0.9437"}
    q, s = levels["vacuum"], levels["S"]

    def dimensions(j, t):
        return (2*t-3*j+q)/(j-q), 2*(s-q)/(j-q)

    r0, ds0 = dimensions(levels["J_mu"], levels["T_munu"])
    table = defaultdict(lambda: defaultdict(list))
    for path in sorted(Path("replay").glob("*/*.json")):
        run = json.loads(path.read_bytes(), parse_float=Decimal)
        if run["n"] == 10:
            table[run["mode"]][run["role"]].append((run["job"], run["results"]["H"]["value"]))
    for mode, rows in table.items():
        require(len(rows["current"]) == len(rows["stress"]), f"incomplete J/T pair {mode}")
        for (ji, j), (ti, t) in zip(sorted(rows["current"]), sorted(rows["stress"])):
            r, ds = dimensions(j, t)
            yield dict(mode=mode, job_J=ji, job_T=ti, E_J=j, E_T=t,
                       delta_E_J=j-levels["J_mu"], delta_E_T=t-levels["T_munu"],
                       R=r, Delta_S=ds, diff_R=r-r0, diff_Delta_S=ds-ds0)


if __name__ == "__main__":
    which = sys.argv[1]
    jobs = slurm()
    if which == "jobs":
        emit(list(jobs.values()))
    elif which == "mixed":
        emit(list(mixed(jobs)))
    else:
        rows = list(replay(jobs))
        if which == "results":
            emit(rows)
        elif which == "performance":
            emit(list(performance(rows)))
        elif which == "spectrum":
            emit(list(spectrum()))
        else:
            raise ValueError("use jobs, mixed, results, performance or spectrum")
