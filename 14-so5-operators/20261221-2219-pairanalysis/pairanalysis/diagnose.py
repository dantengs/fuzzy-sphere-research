"""Apply both prescribed bases. Late moments and fixed-leg comparisons are diagnostics only."""
import json
from pathlib import Path
import sys

import numpy as np
import moments as E
import expanded

DEPTH = {"a": 8, "b": 12}


def dump(path, data):
    with Path(path).open("x") as f:
        json.dump(data, f, sort_keys=True, separators=(",", ":"), allow_nan=False)


def project(conn, anchor):
    v = anchor["direction"]
    row = dict(direction=v, anchor_reasons=anchor["reasons"], flags=[],
               c=[None]*12, M=[None]*9, residuals=[None]*10,
               shifts={"0":None, "6":None}, attenuation=None)
    if v is None:
        row["flags"].append("no_direction")
        return row
    b = conn[:, 1:, 1:]
    sym = (b+b.transpose(0, 2, 1))/2
    v = np.asarray(v)
    c = v @ sym @ v
    weights = np.array(E.RULES["weights"], dtype=float)
    weights /= weights.sum()
    M = np.array([weights @ c[r:r+4] for r in range(9)])
    for k, data in (("c", c), ("M", M)):
        for i, value in enumerate(data):
            if np.isfinite(value):
                row[k][i] = float(value)
            if not np.isfinite(value) or value <= 0:
                row["flags"].append(f"invalid_{k}_{i}")
    for i in range(10):
        a, b, d = c[i:i+3]
        if np.all(np.isfinite(c[i:i+3])) and min(a, b, d) > 0:
            value = a*d/(b*b)-1
            if np.isfinite(value):
                row["residuals"][i] = float(value)
        if row["residuals"][i] is None:
            row["flags"].append(f"invalid_residual_{i}")
    for r in (0, 6):
        if np.isfinite(M[r:r+3:2]).all() and min(M[r], M[r+2]) > 0:
            gap = -np.log(M[r+2]/M[r])/(2*E.RULES["dt_pair"])
            if np.isfinite(gap):
                row["shifts"][str(r)] = float(gap)
        if row["shifts"][str(r)] is None or row["shifts"][str(r)] <= 0:
            row["flags"].append(f"invalid_decay_{r}")
    if min(M[6], M[0]) > 0 and np.isfinite(M[6]/M[0]):
        row["attenuation"] = float(M[6]/M[0])
    if row["attenuation"] is None or row["attenuation"] <= 0:
        row["flags"].append("invalid_attenuation")
    return row


def run(n):
    records = {}
    for tag in DEPTH:
        with np.load("inputs/"+tag+".npz", allow_pickle=False) as z:
            if set(z.files) != {"mirror", "fixed", "j"}:
                raise ValueError("wrong input fields")
            records[tag] = dict(z)
    for basis in ("reference", "full"):
        target = Path(basis)
        target.mkdir()
        modes = [2, 4] if basis == "reference" else list(range(2, n, 2))
        size = 1 + len(modes)
        anchors = {}
        for tag, data in records.items():
            x = data["mirror"][:, :size, :size]
            result = E.extract(x, data["j"]) if basis == "reference" else expanded.extract(n, x, data["j"])
            dump(target/(tag+".json"), result)
            anchors[tag] = result["S"]["anchor"]
        controls = []
        for origin, measurement in (("a","a"), ("b","b"), ("a","b")):
            for mode in ("mirror", "fixed"):
                row = project(records[measurement][mode][:,:size,:size], anchors[origin])
                row.update(mode=mode, direction_theta=DEPTH[origin],
                           theta=DEPTH[measurement] if mode == "mirror" else None,
                           P=DEPTH[measurement]//2 if mode == "fixed" else None)
                controls.append(row)
        dump(target/"controls.json", dict(k=modes, diagnostic_only=True, rows=controls))


if __name__=="__main__":
    run(int(sys.argv[1]))
