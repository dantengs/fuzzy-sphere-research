"""After release only. Export all frozen screens and explicit cost boundaries."""
import csv
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2]
RUN = BASE/"scratch"/"ising3"/"i3_261215_local02"
FREEZE = "1080f061af4eda671d0a05548d5ef28c1246d8f2e1e226cb6eb68d1cb93c743c"
NAMES = ("E0", "Esigma", "Eepsilon", "ET", "gsigma", "gepsilon", "gT", "Dsigma", "Depsilon")


def read(p):
    return json.loads(p.read_bytes())


def write(p, rows):
    with p.open("x", encoding="utf8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def table(root, dest):
    if hashlib.sha256((root/"freeze.json").read_bytes()).hexdigest() != FREEZE:
        raise ValueError("unexpected freeze")
    receipts = {}
    for stage, pin in (("pair", "5712ac9e899d489cc69d710fd047c71e384d408d90465fd05bbc6f8dc4dc4feb"),
                       ("audit", "c5b9e91827078052b2f264f8c0e71c66d4ec7ce3e1d72b1467b625146a9b2a80")):
        lock = root/(stage+".lock")
        if hashlib.sha256(lock.read_bytes()).hexdigest() != pin or read(lock)["frozen"] != FREEZE:
            raise ValueError("lock")
        receipts.update(read(lock)["receipts"])
    dest.mkdir()
    released = root/"released"
    estimates, jobs, spaces, screens = [], [], [], []
    for n in range(4, 9):
        for tag, child in (("mc", "sample"), ("ref", "reference"), ("audit", "audit")):
            name = tag+str(n)
            perf = read(released/name/"performance.json")
            r = read(root/name/"receipt.json")
            if r != receipts[name] or not r["ok"] or not perf["ok"] or r["manifest"] != perf["manifest"]:
                raise ValueError("receipt")
            x = perf[child]
            scoring = perf.get("score")
            jobs.append(dict(N=n, role=tag, job=r["job"], host=perf["host"],
                             worker_wall_s=r["wall"], wrapper_peak_KiB=r["self_kb"],
                             child_wall_s=x["wall"], child_cpu_s=x["user"]+x["system"],
                             child_peak_KiB=x["rss_kb"], max_child_KiB=r["child_kb"],
                             scoring_wall_s=scoring["wall"] if scoring else "",
                             scoring_cpu_s=scoring["user"]+scoring["system"] if scoring else "",
                             scoring_peak_KiB=scoring["rss_kb"] if scoring else ""))
        s = read(released/("audit"+str(n))/"score.json")
        a = s["audit"]
        if n != s["n"] or not a["ok"]:
            raise ValueError("audit")
        spaces.append(dict(N=n, M0=a["m0dim"], sampled_unique=a["observed_words"],
                           sampled_fraction=a["observed_words"]/a["m0dim"], draws=a["draws"], strata=a["strata"],
                           dimensions=" ".join(map(str,a["dims"])),
                           shallow=" ".join(map(str,a["widths"][0])),
                           main=" ".join(map(str,a["widths"][1])),
                           metric_min=s["limits"][0], residual_max=s["limits"][1],
                           replay_abs_max=max(a["max_abs"].values()),
                           replay_scaled_max=max(a["max_over_tolerance"].values()),
                           passed=s["passed"], **s["cost"]))
        for i, key in enumerate(NAMES):
            for d, depth in enumerate(("A", "B")):
                y, v, ed = s["mc"][0][d][i], s["trial"][d][i], s["ref"][i]
                row = dict(N=n, depth=depth, coordinate=key, MC=y, SE=s["se"][0][d][i],
                           w=s["w"][d][i], bias=s["bias"][0][d][i], trial=v, ED=ed,
                           MC_minus_trial=y-v, trial_minus_ED=v-ed, MC_minus_ED=y-ed,
                           R=s["scale"][i], seed1=s["mc"][1][d][i], se1=s["se"][1][d][i],
                           seed2=s["mc"][2][d][i], se2=s["se"][2][d][i],
                           replica_width=s["replica_width"][d][i],
                           depth_error=s["delta_err"][i], paired_width=s["paired_width"][i])
                estimates.append(row)
        for key, values in s["checks"].items():
            values = values if isinstance(values, list) else [values]
            if isinstance(values[0], list):
                flat = values[0]+values[1]
            else:
                flat = values
            screens.append(dict(N=n, test=key, passed=sum(flat), total=len(flat),
                                mask="".join(str(int(x)) for x in flat)))
    for file, rows in (("spectrum", estimates), ("jobs", jobs), ("summary", spaces), ("tests", screens)):
        write(dest/(file+".csv"), rows)


if __name__ == "__main__":
    if sys.argv[1:] != ["--released"] or not (RUN/"released").is_dir():
        raise RuntimeError("release first")
    table(RUN, HERE/"released_tables")
