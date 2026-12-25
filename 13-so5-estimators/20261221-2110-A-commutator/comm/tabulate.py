"""Lock all 64 selected fields before any uncertainty or signal calculation."""
from pathlib import Path
import csv
import json
import sys
import numpy as np
from fixed_replay import PAIRS, CUTS, INDEX, K, T

def tabulate(source, dest):
    fields = ("one", "late", "raw", "j", "single", "pairs", "weight", "meta")
    records = []
    ids = []
    for chain in range(64):
        info = json.loads((source/f"{chain}.json").read_text())
        if (not info["passed"] or info["measurement"] != T or info["chain"] != chain):
            raise ValueError("wrong or invalid selection")
        ids.append((chain, T, info["sha256"], info["checkpoint"], info["input"]))
        with np.load(source/f"{chain}.npz", allow_pickle=False) as f:
            checks = [(f["chain"], chain), (f["measurement"], T),
                      (f["pair_table"], PAIRS), (f["time_table"], CUTS),
                      (f["raw"], f["pairs"][INDEX]),
                      (f["one"], f["single"][100-K-81]),
                      (f["late"], f["single"][100+K-81])]
            if not all(np.array_equal(x,y) for x,y in checks):
                raise ArithmeticError("index mismatch in fixed-field record")
            records.append({k:f[k] for k in fields})
    if len(set(row[2] for row in ids)) != 64:
        raise ArithmeticError("repeated field hash")
    stacked = {key:np.stack([row[key] for row in records]) for key in fields}
    if not all(np.isfinite(x).all() for x in stacked.values()):
        raise ArithmeticError("nonfinite input")
    with (dest/"table.npz").open("xb") as f:
        np.savez(f, **stacked, chain=np.arange(64), measurement=T,
                 pair_table=PAIRS, time_table=CUTS)
    with (dest/"index.csv").open("x", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["chain", "measurement", "field_sha256", "checkpoint_sha256",
                         "input_sha256"])
        writer.writerows(ids)

if __name__ == "__main__":
    tabulate(Path(sys.argv[1]), Path(sys.argv[2]))
