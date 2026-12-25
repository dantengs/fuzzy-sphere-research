"""Post-seal comparison to matched discrete propagation only. No fit input."""
from pathlib import Path
import csv
import json
import sys
import numpy as np
from precision import errors, window, scales

TERMS = ("one", "late", "raw", "F0", "D1", "D2", "j", "difference_one",
         "difference_late", "residual_vev")


def labels(key, index):
    j = index[0]
    u = v = a = b = i = k = ""
    if key == "raw":
        _, u, v, i, k = index
        a, b = 100-j-8*v, 100+j+8*u
    elif key == "one":
        _, v, k = index
        a = 100-j-8*v
    elif key == "late":
        _, u, i = index
        b = 100+j+8*u
    elif key == "j":
        a, b = 100-j, 100+j
    elif key == "difference_one":
        k = index[1]
    elif key == "difference_late":
        i = index[1]
    else:
        _, i, k = index
        if key == "F0":
            a, b = 100-j, 100+j
    return [key, j, u, v, a, b, 2*i, 2*k]


def compare(est, exact, file):
    with file.open("x", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["quantity","j","late_shift_units","early_shift_units",
                         "early_cut","late_cut","late_relative","early_relative",
                         "component","mc","ed_step","difference","jackknife_se","signed_z"])
        for key in TERMS:
            if est[key].shape[1:] != exact[key].shape:
                raise ArithmeticError("incorrect matched shape")
            for part in ("real", "imag"):
                x, target = getattr(est[key], part), getattr(exact[key], part)
                sigma = errors(x)
                for ix in np.ndindex(target.shape):
                    delta = x[0][ix]-target[ix]
                    se = sigma[ix]
                    writer.writerow(labels(key, ix)+[part, x[0][ix], target[ix], delta, se,
                                                     delta/se if se > 0 else ""])


def run(folder, ed, dest):
    with np.load(folder/"replicas.npz", allow_pickle=False) as f:
        if not np.array_equal(f["omitted"], np.arange(-1,64)):
            raise ValueError("incomplete replicas")
        est = {key:f[key] for key in TERMS}
    with np.load(ed/"exact/c.npz", allow_pickle=False) as f:
        exact = {key:f[key] for key in TERMS if key != "j"}
    with np.load(ed/"pred/c.npz", allow_pickle=False) as f:
        exact["j"] = f["j"]
        if not np.array_equal(exact["D2"].real, f["c"]):
            raise ArithmeticError("curve mismatch")
    compare(est, exact, dest/"raw.csv")
    windows = json.loads((folder/"windows.json").read_text())
    scale = scales(est["F0"])
    matched = []
    for row in windows["rows"]:
        norm = 1. if row["scale"] == "raw" else scale[0]
        matrix = window(exact[row["name"]], row["j"][0])/norm
        signal = float(np.linalg.norm(matrix, "fro"))
        noise = row["noise"]
        matched.append(dict(name=row["name"], j=row["j"], scale=row["scale"],
                            exact_matrix=matrix.tolist(), exact_norm=signal,
                            mc_noise=noise, attainable_snr=signal/noise if noise>0 else None))
    with (dest/"matched.json").open("x") as f:
        json.dump(dict(rows=matched), f, indent=2, allow_nan=False)

if __name__ == "__main__":
    run(*map(Path, sys.argv[1:4]))
