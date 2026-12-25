"""Produce human-readable comparisons after both estimates and references exist."""
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np


def load(file):
    return json.loads(file.read_text(encoding="utf8"))


def write(file, rows):
    with file.open("x", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def ritz(ref, name, d):
    blocks = ref["blocks"]
    vac = blocks["vac"]["ritz"][d-1]
    if name == "E0":
        return vac[0], blocks["vac"]["lowest"]
    e = vac[1] if name == "S" else blocks[name]["ritz"][d-1][0]
    return e-vac[0], ref["gaps"][name]


def estimate(n, row, ref):
    d = row["depth"]
    for name, est in row["estimates"].items():
        finite, full = ritz(ref, name, d)
        diag = row["diagnostics"]["vac" if name in ("E0", "S") else name]
        yield dict(n=n, depth=d, name=name, rank=diag["ranks"][0], **est,
                   residual=diag["residual"][int(name == "S")], same_basis=finite, ed=full,
                   sampling_error=est["value"]-finite, truncation=finite-full,
                   total_error=est["value"]-full)


def calibration(n, method, replicas, ref, d):
    for name in replicas[0]:
        target, full = ritz(ref, name, d)
        x = np.array([row[name]["value"] for row in replicas])
        se = np.array([row[name]["se"] for row in replicas])
        yield dict(n=n, method=method, name=name, runs=len(x), mean=x.mean(),
                   sd=x.std(ddof=1), mean_se=se.mean(), mean_minus_basis=x.mean()-target,
                   mean_minus_ed=x.mean()-full, fraction_in_one_se=np.mean(abs(x-target) <= se))


def slope(path, name, i, duration):
    ratio = np.array(path[name])/path["vac"]
    return np.log(ratio[i]/ratio[i+1])/duration


def compare(folder, dest):
    ref = load(folder/"reference.json")
    main = load(folder/"estimates.json")
    meta = load(folder/"complete.json")
    rep = load(folder/"repetitions"/"repeat.json")
    walk = load(folder/"importance"/"walk.json")
    assert meta["plan"] == rep["plan"] == walk["plan"]
    assert ref["estimates_sha256"] == sha256((folder/"estimates.json").read_text().encode()).hexdigest()
    observed = 0
    for entry in meta["runs"]+[rep[n] for n in ("3", "4")]+[walk[n] for n in ("3", "4")]:
        files = list(folder.rglob(entry["file"]))
        if files:
            assert len(files) == 1 and sha256(files[0].read_bytes()).hexdigest() == entry["sha256"]
            observed += 1
    print("raw files checked:", observed, "/ 10")
    vmc, repeats, slopes, amplitudes = [], [], [], []
    for size in meta["plan"]["n"]:
        n = str(size)
        r = ref[n]
        for row in main[f"vmc_n{n}_0"]:
            vmc.extend(estimate(n, row, r))
        d = meta["plan"]["vmc"]["depth"]
        repeats.extend(calibration(n, "uniform", rep[n]["results"], r, d))
        repeats.extend(calibration(n, "walk", [t["estimates"] for t in walk[n]["trials"]], r, d))
        for dt in meta["plan"]["fields"]["steps"]:
            paths = r["finite"][str(dt)]
            rows = main[f"fields_n{n}_{round(10000*dt)}"]["slopes"]
            for i, row in enumerate(rows):
                t, end = row["left"], row["right"]
                for key, point in row["points"].items():
                    a = point["amplitude"]
                    amp = paths[key][i+1]
                    amplitudes.append(dict(n=n, dt=dt, theta=end, name=key, **a, step_reference=amp,
                                           z=(a["value"]-amp)/a["se"], sign=point["sign"]["value"],
                                           sign_se=point["sign"]["se"], ess=point["effective_groups"],
                                           max_share=point["max_share"], flags="|".join(point["flags"])))
                for key, gap in row["gaps"].items():
                    step = slope(paths, key, i, end-t)
                    cont = slope(r["paths"], key, i, end-t)
                    ok = "value" in gap
                    slopes.append(dict(n=n, dt=dt, left=t, right=end, name=key,
                                       value=gap.get("value"), se=gap.get("se"),
                                       flags="|".join(gap.get("flags", [])), step_reference=step,
                                       z=(gap["value"]-step)/gap["se"] if ok else None,
                                       continuous=cont, ed_gap=r["gaps"][key],
                                       step_minus_continuous=step-cont, projection=cont-r["gaps"][key]))
    dest.mkdir(parents=True, exist_ok=False)
    for name, rows in [("gaps", vmc), ("calibration", repeats), ("amplitudes", amplitudes),
                       ("slopes", slopes)]:
        write(dest/f"{name}.csv", rows)
        if name in ("amplitudes", "slopes"):
            resolved = [abs(x["z"]) for x in rows if x["z"] is not None]
            print(name, len(resolved), "of", len(rows), "max |z|", max(resolved))


if __name__ == "__main__":
    compare(Path(sys.argv[1]), Path(sys.argv[2]))
