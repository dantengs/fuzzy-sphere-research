"""Rebuild the 44750 receipt from native logs using the standard library only."""
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
EVIDENCE = ROOT/"results_cluster/jt_local"
ROLE = {"current": ([2, 0, 2], 0., 2., 3., "E_J"),
        "stress": ([0, 0, 4], 8., 6., 0., "E_stress")}
VARIANTS = ("strict", "early")
OBS = ("H", "slope", "L2", "C2", "norm")
JOB = "44750"


def need(ok, why):
    if not ok:
        raise ValueError(why)


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parse(log, variant):
    need(log.count(f"ROUND_START {variant} 1200\n") == log.count(f"ROUND_STOP {variant}\n") == 1,
         "ambiguous round boundary")
    parts = re.split(r"^Sweep =\s+", log, flags=re.M)[1:]
    need(len(parts) == 2, "incomplete sweep pair")
    rows = []
    for i, (part, direction) in enumerate(zip(parts, ("forward", "backward"))):
        header = [x.strip() for x in part.splitlines()[0].split("|")]
        expected = 1.e-10 if variant == "early" and i == 0 else 1.e-14
        need(header[0] == str(i) and header[1].split() == ["Direction", "=", direction]
             and header[2].split() == ["Bond", "dimension", "=", "1200"]
             and header[3].startswith("Noise =") and float(header[3].split()[-1]) == 0.
             and header[4].startswith("Dav threshold =") and float(header[4].split()[-1]) == expected,
             "incorrect native sweep parameters")
        sites = re.findall(r"Site =\s*(\d+)-\s*(\d+) \.\. Mmps =\s*(\d+) Ndav =\s*(\d+)", part)
        cuts = list(range(11))[::1-2*i]
        need([int(a) for a, _, _, _ in sites] == cuts and part.count("Ndav =") == len(cuts)
             and all(int(b) == int(a)+1 and int(m) > 0 and int(d) > 0 for a, b, m, d in sites),
             "wrong bond order or iteration record")
        ndav = [int(d) for _, _, _, d in sorted(sites, key=lambda x: int(x[0]))]
        [(s, work)] = re.findall(r"Time sweep =\s*([\d.]+) \| (\d+) MFLOP/SWP", part)
        [eig] = re.findall(r"\bTeig = ([\d.]+)", part)
        rows.append(dict(direction=direction, ndav=sum(ndav), ndav_by_left_site=ndav,
                         wall_s=float(s), Teig_s=float(eig), MFLOP=int(work)))
    return rows


def source_hashes(folder):
    sha = (folder/"version.txt").read_text().strip()
    need(sha == "683f0bab88ec6e6920e77c549b02f4ee66ba9d25", "wrong run revision")
    for line in (folder/"inputs.sha256").read_text().splitlines():
        value, name = line.split("  ")
        if name == "version.txt":
            raw = (folder/name).read_bytes()
        else:
            obj = ("d58af1bd527070a477e81644077379855eac6090" if name == "pin.py"
                   else f"{sha}:{name}")
            raw = subprocess.check_output(["git", "cat-file", "blob", obj], cwd=ROOT)
        need(hashlib.sha256(raw).hexdigest() == value, f"source changed: {name}")


def audit(folder):
    source_hashes(folder)
    logs, run = folder/"logs", folder/"runs"/JOB
    final = (logs/f"{JOB}.final").read_text().split()
    need({f"JobId={JOB}", "JobState=COMPLETED", "ExitCode=0:0", "CPUs/Task=4",
          "NodeList=example-node-384-0", "MinMemoryNode=8G"}.issubset(final), "failed allocation")
    with (ROOT/"results_cluster/small_convergence/reference.csv").open(encoding="utf-8-sig") as src:
        [ref] = [r for r in csv.DictReader(src) if r["N"] == "6"]
    out = dict(job=JOB, roles={}, variants={})
    timeline = []
    for role, (sector, penalty, l2, c2, refkey) in ROLE.items():
        generation = run/role/"generation_00000001"
        meta = read(generation/"manifest.json")
        parent = digest(generation/"manifest.json")
        ident = meta["identity"]
        need(parent == (generation/"COMPLETE").read_text() and ident["source"] == digest(folder/"inputs.sha256")
             and ident["N"] == 6 and ident["g"] == float(ref["g"]) and ident["target"] == role
             and ident["sector"] == sector and ident["C2_penalty"] == penalty and ident["threads"] == 4
             and ident["dims"] == [256] and meta["state"]["center"] == 0 and meta["state"]["dot"] == 2
             and meta["state"]["nroots"] == 1 and ident["config"]["subspace"] == 16, "wrong parent")
        case = out["roles"][role] = {}
        for variant in ("parent", *VARIANTS):
            stage = f"{role}-{variant}"
            r = read(run/f"{stage}.json")
            timers = read(logs/f"{JOB}-{stage}.json")
            raw = (logs/f"{JOB}-{stage}.out").read_text()
            pin = json.loads(raw.splitlines()[0].removeprefix("PHYSICAL_CORES "))
            need(len(set(pin["cpus"])) == len(set(pin["siblings"])) == timers["cores"] == 4
                 and pin["task"] == 4 and timers["stage"] == stage and timers["returncode"] == 0
                 and timers["job"] == r["job"] == JOB and r["variant"] == variant
                 and r["identity"] == ident and r["parent"] == parent and r["calls"]["forbidden"] == 0,
                 f"worker identity: {stage}")
            timeline.append((timers["start"], timers["finish"], stage))
            samples = [[float(t), int(rss), int(hwm)] for t, rss, hwm in
                       (line.split() for line in (logs/f"{JOB}-{stage}.rss").read_text().splitlines())]
            need(samples and all(timers["start"]-.001 <= t <= timers["finish"]+.001 and 0 < rss <= hwm
                                 for t, rss, hwm in samples), "wrong memory sample")
            obs = r["observed"]
            need(all(math.isfinite(obs[k]) for k in OBS) and abs(obs["norm"]-1.) <= 1.e-8, "readout")
            entry = case[variant] = dict(observed=obs, setup_s=r["setup_s"], elapsed_s=timers["elapsed"],
                                        cpu_s=timers["cpu_s"], peak_kib=timers["peak_kib"],
                                        sampled_hwm_kib=max(h for _, _, h in samples))
            [row] = r["rounds"]
            entry.update(sweep_s=row["sweep_s"], sweep_cpu_s=row["sweep_cpu_s"], actual=row["actual"])
            if variant == "parent":
                need(meta["progress"]["rows"] == r["rounds"], "wrong saved progress")
                continue
            need(r["initial"] == r["final"] == meta["state"]
                 and max(abs(r["before"][k]-case["parent"]["observed"][k]) for k in OBS) < 1.e-11,
                 "inconsistent parent")
            need(row["M"] == 1200 and row["noise"] == [0., 0.] and
                 row["thrds"] == [1.e-14 if variant == "strict" else 1.e-10, 1.e-14], "trial options")
            rows = parse(raw, variant)
            err = obs["H"] - float(ref[refkey])
            entry.update(restore_s=r["restore_s"], before_s=r["before"]["seconds"], sweeps=rows,
                         ndav=sum(x["ndav"] for x in rows), error_H=err,
                         label_ok=abs(obs["L2"]-l2) <= 2.e-3 and abs(obs["C2"]-c2) <= 2.e-4
                         and obs["L2"] >= l2-1.e-8 and obs["C2"] >= c2-1.e-8)
        diff = case["delta"] = {k: case["early"]["observed"][k]-case["strict"]["observed"][k] for k in OBS}
        case["pass_physics"] = (all(case[v]["label_ok"] and abs(case[v]["error_H"]) <= 1.e-6 for v in VARIANTS)
                                and abs(diff["H"]) <= 1.e-7 and max(abs(diff[k]) for k in OBS[1:4]) <= 1.e-6)
    timeline.sort()
    need([x[2] for x in timeline] == ["current-parent", "current-strict", "current-early", "stress-parent",
                                     "stress-early", "stress-strict"]
         and all(x[1] <= y[0] for x, y in zip(timeline, timeline[1:])), "unexpected overlap or order")
    e0 = float(ref["E0"])
    for v in VARIANTS:
        j, t = [out["roles"][role][v] for role in ROLE]
        ej, et = j["observed"]["H"], t["observed"]["H"]
        total = out["variants"][v] = {k: j[k]+t[k] for k in ("ndav", "elapsed_s", "cpu_s", "sweep_s", "sweep_cpu_s")}
        total.update(peak_kib=max(j["peak_kib"], t["peak_kib"]), F=e0+2*et-3*ej,
                     sampled_hwm_kib=max(j["sampled_hwm_kib"], t["sampled_hwm_kib"]),
                     Delta_T=2*(et-e0)/(ej-e0), F_error=2*t["error_H"]-3*j["error_H"],
                     Teig_s=sum(s["Teig_s"] for s in j["sweeps"]+t["sweeps"]),
                     MFLOP=sum(s["MFLOP"] for s in j["sweeps"]+t["sweeps"]))
    dj, dt = [out["roles"][role]["delta"] for role in ROLE]
    out.update(delta_F=2*dt["H"]-3*dj["H"], delta_Fprime=2*dt["slope"]-3*dj["slope"])
    out["pass_physics"] = (all(x["pass_physics"] for x in out["roles"].values())
                           and abs(out["delta_F"]) <= 5.e-7 and abs(out["delta_Fprime"]) <= 5.e-6)
    out["advance"] = out["pass_physics"] and any(x["early"]["ndav"] < x["strict"]["ndav"]
                                                for x in out["roles"].values())
    return out


if __name__ == "__main__":
    result = audit(EVIDENCE/f"j{JOB}")
    if sys.argv[1:] == ["--check"]:
        need(result == read(EVIDENCE/"summary.json"), "summary mismatch")
        print("OK", JOB, "physics", result["pass_physics"], "advance", result["advance"])
    else:
        print(json.dumps(result, allow_nan=False, indent=2))
