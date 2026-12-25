"""Read-only post-seal diagnostics. No references to energy or fit labels."""
from pathlib import Path
import csv
import json
import sys
import numpy as np


def sym_sum(x, start):
    sub = x[start:start+5, 1:, 1:].real.sum(axis=0)
    return (sub+sub.T)/2


def check_replicas(folder):
    # Verify using unique time rows and normalized contributions on each path.
    # The original estimator works on the 4-term table after averaging.
    with np.load(folder/"table/table.npz", allow_pickle=False) as f:
        w, single, two = f["weight"], f["single"], f["pairs"]
        pair_index = {tuple(v):i for i, v in enumerate(f["pair_table"])}
    with np.load(folder/"est/replicas.npz", allow_pickle=False) as f:
        stored = {k:f[k] for k in ("F0","D1","D2")}
    ref = np.empty((3, 65, 12, 3, 3), dtype=complex)
    for j in range(12):
        a, b = 100-j, 100+j
        x = two[:, pair_index[a,b]]
        y = two[:, pair_index[a,b+8]]
        z = two[:, pair_index[a-8,b]]
        t = two[:, pair_index[a-8,b+8]]
        halves = np.stack((x, ((x-y)+(x-z))/2, (x-z)-(y-t)), axis=0)
        for row in range(65):
            weights = w.copy()
            if row:
                weights[row-1] = 0.
            weights /= weights.sum()
            ref[:,row,j] = np.einsum("n,knij->kij", weights, halves)
            ref[0,row,j] -= np.outer(weights @ single[:,b-81], weights @ single[:,a-81])
    delta = np.max(abs(ref-np.stack(list(stored.values()))))
    if not np.isfinite(delta) or delta > 1.e-9:
        raise ArithmeticError("reconstructed delete-one matrices disagree")
    return float(delta)


def background(root, dest):
    with (dest/"background.csv").open("x", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["transfer", "theta", "j_start", "j_end", "D2_frobenius",
                         "vev_frobenius", "relative_vev", "max_one_difference",
                         "below_100eps_times_one_scale"])
        for name, model, depth in (("a","continuous",8), ("b","continuous",12),
                                   ("c","discrete",8)):
            with np.load(root/f"e1/exact/{name}.npz", allow_pickle=False) as data:
                right = data["one"][:, 0]-data["one"][:, 1]
                left = data["late"][:, 0]-data["late"][:, 1]
                residue = left[:, :, None]*right[:, None, :]
                if not np.allclose(residue, data["residual_vev"], atol=0., rtol=1.e-13):
                    raise ArithmeticError("residual VEV mismatch")
                for start in (4, 2, 6):
                    part = slice(start, start+5)
                    norm = np.linalg.norm(sym_sum(data["D2"], start))
                    background = np.linalg.norm(sym_sum(residue, start))
                    scale = max(1., np.max(abs(data["one"][part, :, 1:])))
                    delta = np.max(abs(right[part, 1:]))
                    writer.writerow([model, depth, start, start+4, norm, background,
                                     background/norm if norm else "", delta,
                                     bool(delta < 100*np.finfo(float).eps*scale)])


def windows(folder, dest):
    measured = json.loads((folder/"est/windows.json").read_text())["rows"]
    matched = json.loads((folder/"comparison/matched.json").read_text())["rows"]
    if len(measured) != len(matched):
        raise ArithmeticError("incomplete matched rows")
    with (dest/"windows.csv").open("x", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["method", "scale", "j_start", "j_end", "mc_V2", "se_V2", "mc_V4",
                         "se_V4", "mc_offdiag", "se_offdiag", "mc_norm", "noise", "mc_snr",
                         "matched_norm", "matched_snr"])
        for row, exact in zip(measured, matched):
            if any(row[key]!=exact[key] for key in ("scale","name","j")):
                raise ArithmeticError("wrong matched window")
            m, e = row["matrix"], row["se"]
            writer.writerow([row["name"], row["scale"], *row["j"], m[0][0], e[0][0],
                             m[1][1], e[1][1], m[0][1], e[0][1], row["norm"], row["noise"],
                             row["snr"], exact["exact_norm"], exact["attainable_snr"]])


def costs(root, dest):
    with (dest/"costs.csv").open("x", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["chain","measurement","elapsed_s","cpu_s","peak_kib","read_replay_s",
                         "combined_measure_s","includes_exterior_check"])
        for i in range(64):
            data = json.loads((root/f"f1/logs/{i}.time").read_text())
            phase = json.loads((root/f"f2/phase/{i}.json").read_text()) if i else {}
            writer.writerow([i, 144, data["wall_s"], data["user_s"]+data["sys_s"],
                             data["rss_kib"], phase.get("reconstruct", ""),
                             phase.get("unpack_driver", ""), i==0])


if __name__ == "__main__":
    root, dest = map(Path, sys.argv[1:3])
    err = check_replicas(root/"s1")
    background(root, dest)
    windows(root/"s1", dest)
    costs(root, dest)
    with (dest/"crosscheck.json").open("x") as f:
        json.dump(dict(full_and_64_loo_max_error=err), f, allow_nan=False)
