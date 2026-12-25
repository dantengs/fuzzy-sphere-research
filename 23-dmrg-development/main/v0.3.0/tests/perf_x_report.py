"""Audit four released pair scans. Run in the isolated performance directory.

PYTHONPATH=. python -B tests/perf_x_report.py N NATIVE SCANX SCANORDER SCANBOTH [SECOND_NATIVE]
When the fifth job is present, require exactly one matching host and core mask
per candidate. Never select a baseline using its measured speed or accuracy.
Exit 2 preserves the full report for a completed but numerically rejected scan.
"""
import json
import sys
from pathlib import Path

from perf_central_report import audit, digest, read


MODES = ("native", "scanx", "scanorder", "scanboth")


def schedule(root, n, mode):
    # Count the static plan once per central bond, never multiply it by calls.
    rows = [json.loads(s) for s in (root/"central.jsonl").read_text().splitlines()]
    plans = [r["schedule"] for r in rows if n-2 <= r["bond"] <= n]
    keys = ("calls", "pairs", "swaps", "before", "after", "runs_before", "runs_after")
    if (len(plans) != 54 or any(type(p[k]) is not int or p[k] < 0
                               for p in plans for k in (*keys, "plan_bytes"))):
        raise ValueError("invalid central schedule counters")
    total = {k: sum(p[k] for p in plans) for k in keys}
    checks = [r["initial_check"] for r in rows if "initial_check" in r]
    grouped = mode in ("scanx", "scanboth")
    ordered = mode in ("scanorder", "scanboth")
    if (len(checks) != 1 or max(checks[0]["relative"]) > 1e-10
            or bool(total["swaps"]) != ordered
            or not all(0 < p["calls"] and 0 <= p["swaps"] <= p["pairs"]
                       and 0 < p["after"] <= p["runs_after"] <= p["pairs"]
                       and 0 < p["before"] <= p["runs_before"] <= p["pairs"]
                       and 0 < p["new_work"] <= p["old_work"]
                       and (p["swaps"] > 0) == (p["new_work"] < p["old_work"])
                       and (p["after"] == p["runs_after"] if grouped else
                            (p["before"],p["runs_before"]) == (p["after"],p["runs_after"]))
                       for p in plans)):
        raise ValueError("inactive or inconsistent central schedule")
    total["plan_bytes"] = max(p["plan_bytes"] for p in plans)
    total["initial_check"] = checks[0]
    total["setup_s"] = sum(p["setup_ns"] for p in plans)*1e-9
    total["weighted"] = {k:sum(p["calls"]*p[k] for p in plans)
                         for k in (*keys[1:], "old_work", "new_work", "max_before", "max_after")}
    return total


def compare(n, jobs):
    matched = len(jobs) == 5
    modes = (*MODES,"native") if matched else MODES
    if n not in (7, 8) or len(jobs) != len(modes) or len(set(jobs)) != len(modes):
        raise ValueError("expected distinct released N=7/8 jobs")
    reference = Path(f"../../v0.3.0/N0{n}-01/pair/result.json")
    ref = read(reference)
    if ref["target"] != "pair" or ref["config"] != read(f"configs/blind_N{n}.json"):
        raise ValueError("wrong released control")
    rows = [audit(n, job, 16, mode, ref) for mode, job in zip(modes, jobs)]
    baselines, energies = {}, {}
    for row in rows:
        root = Path(f"open-{row['job']}-core32")
        result = read(root/"result.json")
        if result["resumed"]:
            raise ValueError("expected an uninterrupted scan")
        energies[row["job"]] = result["records"][-1]["energies"]
        row["cpus"] = Path(f"central-{row['job']}.out").read_text().splitlines()[0].split()[4]
        if row["mode"] == "native":
            key = (row["host"], row["cpus"])
            if key in baselines:
                raise ValueError("ambiguous control")
            baselines[key] = row
        else:
            row["schedule"] = schedule(root, n, row["mode"])
    for row in rows:
        base = baselines[(row["host"], row["cpus"])] if matched else rows[0]
        row["native_job"] = base["job"]
        row["max_dE_native"] = max(abs(a-b) for a,b in zip(energies[row["job"]],energies[base["job"]]))
        row["passed"] = bool(row["passed"] and row["max_dE_native"] <= 1e-8)
        ratios = {k: row[k]/base[k] for k in ("scan_s", "wall_s", "scan_peak_kib", "process_peak_kib")}
        row["versus_native"] = ratios
        row["same_node"] = row["host"] == base["host"]
        row["fits_memory"] = max(ratios["scan_peak_kib"], ratios["process_peak_kib"]) <= 1.05
        row["faster_within_budget"] = (row["passed"] and base["passed"] and row["fits_memory"]
                                       and max(ratios["scan_s"], ratios["wall_s"]) < 1)
    return dict(N=n, passed=all(r["passed"] for r in rows), rows=rows, matched=matched,
                inputs=digest(Path("inputs.sha256")), reference=digest(reference),
                report=digest(Path(__file__)), extension=digest(Path("x.so")))


if __name__ == "__main__":
    data = compare(int(sys.argv[1]), list(map(int, sys.argv[2:])))
    print(json.dumps(data, allow_nan=False, indent=2))
    if not data["passed"]:
        sys.exit(2)
