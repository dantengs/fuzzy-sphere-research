"""Audit all 18 saved N=11 SO(5) blocks and their physical anchors."""

import csv
import json
import math
from pathlib import Path
import re
import sys


def expected_dimensions(path):
    table = json.loads(path.read_text(encoding="utf-8"))["11"]
    result = {}
    for pair, dimensions in table.items():
        match = re.fullmatch(r"\((\d+),(\d+)\)", pair)
        if match is None or len(dimensions) != 3:
            raise ValueError("Invalid independent dimension table")
        sa, sb = map(int, match.groups())
        for angular, dim in enumerate(dimensions):
            result[(sa, sb, angular)] = int(dim)
    if len(result) != 18:
        raise ValueError("Independent dimension table lacks 18 blocks")
    return result


def audit(raw_path, stages_path, coverage_path, dimension_path, min_states):
    expected = expected_dimensions(dimension_path)
    if "blocks_complete=18/18" not in coverage_path.read_text():
        raise ValueError("The 18-block runner coverage is incomplete")
    with raw_path.open(newline="") as stream:
        raw = list(csv.DictReader(stream, delimiter="\t"))
    blocks = {}
    for line in raw:
        key = (int(line["sA"]), int(line["sB"]), int(line["L"]))
        if key not in expected:
            raise ValueError("Unexpected block %s" % (key,))
        row = {name: float(line[column]) for name, column in (
            ("energy", "energy"), ("c2", "C2_expectation"),
            ("rC", "C2_residual"), ("rH", "H_residual"),
            ("norm", "state_norm"))}
        if not all(map(math.isfinite, row.values())):
            raise ValueError("Nonfinite level in block %s" % (key,))
        if row["rC"] >= 1e-6 or row["rH"] >= 1e-6:
            raise ValueError("H/C2 residual exceeds 1e-6 in block %s" % (key,))
        if abs(row["norm"] - 1) >= 1e-6:
            raise ValueError("Nonunit state norm in block %s" % (key,))
        blocks.setdefault(key, []).append(row)
    if set(blocks) != set(expected):
        raise ValueError("Missing blocks: %s" % (sorted(set(expected) - set(blocks)),))

    with stages_path.open(newline="") as stream:
        events = list(csv.DictReader(stream, delimiter="\t"))
    dimensions = {}
    for event in events:
        if event["stage"] == "H_assembly" and event["phase"] == "begin":
            key = (int(event["sA"]), int(event["sB"]), int(event["L"]))
            dimensions[key] = int(event["detail"].removeprefix("D="))
    high_water_kib = max(int(event["VmHWM_kib"]) for event in events
                         if event["VmHWM_kib"].isdigit())
    if high_water_kib >= 330_000_000:
        raise ValueError("Process HWM exceeds 330 million KiB gate")

    windows = {}
    for key, dim in sorted(expected.items()):
        if dimensions.get(key) != dim:
            raise ValueError("Wrong or unlogged dimension for %s" % (key,))
        rows = sorted(blocks[key], key=lambda row: row["energy"])
        if len(rows) < min_states:
            raise ValueError("Only %d states returned in %s" % (len(rows), key))
        gap = rows[-1]["energy"] - rows[-2]["energy"]
        tolerance = max(1e-7, 1e-8 * max(1.0, abs(rows[-1]["energy"])))
        if gap <= tolerance:
            raise ValueError("Open energy window %s: gap=%g" % (key, gap))
        observed_c2 = {}
        for row in rows:
            label = "%.6f" % row["c2"]
            group = observed_c2.setdefault(label, {"count": 0,
                                                   "lowest_energy": row["energy"]})
            group["count"] += 1
            group["lowest_energy"] = min(group["lowest_energy"], row["energy"])
        windows[str(key)] = {
            "dimension": dim, "returned_states": len(rows),
            "boundary_gap": gap, "boundary_gap_tolerance": tolerance,
            "lowest_32_energy_ceiling": rows[31]["energy"],
            "observed_c2_labels": observed_c2,
            "max_h_residual": max(row["rH"] for row in rows),
            "max_c2_residual": max(row["rC"] for row in rows),
        }

    targets = {"ground": ((0, 0, 0), 0.0),
               "current": ((0, 1, 1), 3.0),
               "stress": ((0, 0, 2), 0.0)}
    states = {}
    for name, (key, c2) in targets.items():
        matches = [row for row in blocks[key] if abs(row["c2"] - c2) < 1e-5]
        if not matches:
            raise ValueError("No verified %s candidate" % name)
        states[name] = min(matches, key=lambda row: row["energy"])
        terminal_energy = max(row["energy"] for row in blocks[key])
        if terminal_energy - states[name]["energy"] <= 1e-6:
            raise ValueError("Target %s touches solved-window boundary" % name)
    e0, ej, et = (states[name]["energy"] for name in
                  ("ground", "current", "stress"))
    if abs(e0 - min(row["energy"] for rows in blocks.values()
                    for row in rows)) >= 1e-7:
        raise ValueError("Selected E0 is not the global lowest saved state")
    if ej <= e0:
        raise ValueError("Nonpositive current gap")
    objective = 2 * (et - e0) / (ej - e0) - 3
    if abs(objective) > 1e-4:
        raise ValueError("Full-spectrum physical F(g) is not tuned: %g" % objective)
    return {"N": 11, "blocks": 18, "states_saved": len(raw),
            "minimum_returned": min(len(rows) for rows in blocks.values()),
            "stage_high_water_kib": high_water_kib,
            "global_ground_verified_among_18_blocks": True,
            "F_g": objective, "states": states, "windows": windows}


def main():
    if len(sys.argv) != 6:
        raise SystemExit("usage: audit_so5_n11_full.py RAW STAGES COVERAGE DIMENSIONS MIN_STATES")
    result = audit(*(Path(item) for item in sys.argv[1:5]), int(sys.argv[5]))
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
