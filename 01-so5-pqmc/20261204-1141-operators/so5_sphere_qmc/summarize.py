"""Rebuild the small-sphere tables from saved independent production batches."""

import argparse
import json
from math import hypot
from pathlib import Path

from .__main__ import linear_limit


def summarize(directory):
    def read(name):
        return json.loads((directory / (name + ".json")).read_text(encoding="utf-8"))["rows"]

    output = {}
    for n in (2, 3, 4, 5):
        rows = read(f"n{n}")
        if n in (3, 5):
            repeats = read(f"repeat{n}")
            if len(rows) != len(repeats):
                raise ValueError(f"mismatched row count for N={n}")
            for row, repeat in zip(rows, repeats):
                first, second = row["qmc"], repeat["qmc"]
                for key in ("n", "g", "theta", "slices", "method"):
                    if first[key] != second[key]:
                        raise ValueError(f"mismatched {key} for N={n}")
                if float(first.get("bridge_weight", 0.0)) != float(second.get("bridge_weight", 0.0)):
                    raise ValueError(f"mismatched bridge_weight for N={n}")
                if first["seed"] == second["seed"]:
                    raise ValueError("repeated random seed")
                # Run-level inverse-count combination (exact pooling for unbridged runs;
                # for bridged runs this averages independent run-level ratio estimates).
                counts = [q["sweeps"] * q["chains"] for q in (first, second)]
                w1, w2 = [c / sum(counts) for c in counts]
                for obs in ("energy", "m2"):
                    first[obs] = w1 * first[obs] + w2 * second[obs]
                    first[obs + "_se"] = hypot(w1 * first[obs + "_se"], w2 * second[obs + "_se"])
        table = []
        for row in rows:
            q, ed = row["qmc"], row["ed"]
            item = {"slices": q["slices"], "dt": q["dt"]}
            for obs in ("energy", "m2"):
                se_v = q[obs + "_se"]
                item[obs] = {
                    "mean": q[obs],
                    "se": se_v,
                    "ed": ed[obs],
                    "delta_over_se": ((q[obs] - ed[obs]) / se_v) if se_v else None,
                }
            table.append(item)
        limits = {}
        for obs in ("energy", "m2"):
            try:
                limits[obs] = linear_limit(rows, obs)
            except ValueError as exc:
                limits[obs] = {"status": "unavailable", "reason": str(exc)}
        output[n] = {"all_meshes": table, "linear_dt_limit": limits}
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    content = json.dumps(summarize(args.directory), indent=2, allow_nan=False)
    if args.out:
        args.out.write_text(content+"\n", encoding="utf-8")
    else:
        print(content)
