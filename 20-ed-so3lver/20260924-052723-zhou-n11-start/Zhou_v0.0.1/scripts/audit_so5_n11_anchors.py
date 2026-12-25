"""Check the N=11 Zhou runner's saved physical anchor windows."""

import csv
import json
import math
from pathlib import Path
import sys


EXPECTED = {
    (0, 0, 0): 1_280_172,
    (0, 1, 1): 6_295_212,
    (0, 0, 2): 6_235_308,
}
TARGETS = {
    "ground": ((0, 0, 0), 0.0),
    "current": ((0, 1, 1), 3.0),
    "stress": ((0, 0, 2), 0.0),
}


def audit(raw_path, stages_path, required):
    with raw_path.open(newline="") as stream:
        data = list(csv.DictReader(stream, delimiter="\t"))
    if not data:
        raise ValueError("No saved eigenstates")
    blocks = {}
    for line in data:
        key = (int(line["sA"]), int(line["sB"]), int(line["L"]))
        values = {name: float(line[column]) for name, column in (
            ("energy", "energy"), ("c2", "C2_expectation"),
            ("c2_residual", "C2_residual"), ("h_residual", "H_residual"),
            ("norm", "state_norm"))}
        if not all(map(math.isfinite, values.values())):
            raise ValueError("Nonfinite eigenstate in block %s" % (key,))
        if values["c2_residual"] >= 1e-6 or values["h_residual"] >= 1e-6:
            raise ValueError("H/C2 residual exceeds 1e-6 in block %s" % (key,))
        if abs(values["norm"] - 1) >= 1e-6:
            raise ValueError("State norm differs from one in block %s" % (key,))
        blocks.setdefault(key, []).append(values)

    with stages_path.open(newline="") as stream:
        events = list(csv.DictReader(stream, delimiter="\t"))
    high_water_kib = max(int(event["VmHWM_kib"]) for event in events
                         if event["VmHWM_kib"].isdigit())
    if high_water_kib >= 1_200_000_000:
        raise ValueError("Prior anchor peak exceeds 1.2 billion KiB resource gate")
    dimensions = {}
    for event in events:
        if event["stage"] == "H_assembly" and event["phase"] == "begin":
            key = (int(event["sA"]), int(event["sB"]), int(event["L"]))
            dimensions[key] = int(event["detail"].removeprefix("D="))

    windows = {}
    for key in required:
        rows = sorted(blocks.get(key, []), key=lambda row: row["energy"])
        if len(rows) < 32:
            raise ValueError("Returned only %d states in block %s" % (len(rows), key))
        if dimensions.get(key) != EXPECTED[key]:
            raise ValueError("Wrong or unlogged dimension in block %s" % (key,))
        edge_gap = rows[-1]["energy"] - rows[-2]["energy"]
        gap_tol = max(1e-7, 1e-8 * max(1.0, abs(rows[-1]["energy"])))
        if edge_gap <= gap_tol:
            raise ValueError("Open energy window in block %s: gap=%g" % (key, edge_gap))
        windows[str(key)] = {
            "dimension": dimensions[key], "returned_states": len(rows),
            "boundary_gap": edge_gap, "boundary_gap_tolerance": gap_tol,
            "max_h_residual": max(row["h_residual"] for row in rows),
            "max_c2_residual": max(row["c2_residual"] for row in rows),
        }

    states = {}
    for name, (key, c2) in TARGETS.items():
        if key not in required:
            continue
        matches = [row for row in blocks[key]
                   if abs(row["c2"] - c2) < 1e-5]
        if not matches:
            raise ValueError("No verified %s with C2=%g" % (name, c2))
        states[name] = min(matches, key=lambda row: row["energy"])
    if "ground" in states:
        if abs(states["ground"]["energy"] - min(
                row["energy"] for row in blocks[(0, 0, 0)])) >= 1e-7:
            raise ValueError("Selected ground is not the lowest saved (0,0,0) state")
    result = {"N": 11, "g": 0.9437, "windows": windows, "states": states,
              "stage_high_water_kib": high_water_kib,
              "global_ground_verified": False}
    if len(states) == 3:
        e0, ej, et = (states[name]["energy"] for name in
                      ("ground", "current", "stress"))
        if ej <= e0:
            raise ValueError("Nonpositive current gap")
        result["F_g"] = 2 * (et - e0) / (ej - e0) - 3
    return result


def main():
    if len(sys.argv) != 4 or sys.argv[1] not in ("ground", "all"):
        raise SystemExit("usage: audit_so5_n11_anchors.py ground|all RAW_TSV STAGES_TSV")
    required = [TARGETS[name][0] for name in
                (("ground",) if sys.argv[1] == "ground" else TARGETS)]
    print(json.dumps(audit(Path(sys.argv[2]), Path(sys.argv[3]), required),
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
