"""Released N=7/8 pair, 18 sweeps. Pass JOB:P:KEEP, baseline 16:2 first.

With --qr before N, attach the independent replay of each final checkpoint.
Pass one wave at a time so every ratio uses its own control.

Reuses the full central audit. Only consider a change if it saves scan
and total time within 5% of both baseline memory peaks. Numerical
rejections are retained and return 2, uneconomical cases do not.
"""
import json
import sys
from pathlib import Path

from perf_central_report import audit, digest, read


def recheck(n, row):
    job = row["job"]
    root = Path(f"open-{job}-core32")
    src = read(root/"result.json")
    if (src["resumed"] or src["seed"] != src["config"]["seed"] or src["sector"] != [0, 0, 0]):
        raise ValueError("unexpected initial state")
    path, = Path(".").glob(f"qr-*-{job}.json")
    qr = read(path)
    failed = [[r["root"], r["operator"]+"_residual"] for r in row["failed_residuals"]]
    if (qr["N"] != n or qr["role"] != "pair" or not qr["reduced"] or not qr["skip_wide"]
            or qr["result_sha256"] != row["sha256"]["result.json"]
            or not 0 <= qr["max_change"] <= 1e-10 or sorted(qr["failed_residuals"]) != sorted(failed)):
        raise ValueError("missing or inconsistent checkpoint verification")
    row["qr"] = dict(file=path.name, sha256=digest(path), **qr)
    row["sampled_peak_kib"] = max(int(s.split()[1]) for s in (root/"full.rss").read_text().splitlines())
    row["energies"] = src["records"][-1]["energies"]


def compare(n, cases, *, qr=False):
    if n not in (7, 8) or len(cases) < 2 or cases[0][1:] != (16, 2):
        raise ValueError("open N=7/8 and baseline first")
    if len({i for i, _, _ in cases}) != len(cases):
        raise ValueError("duplicate trial")
    reference = Path(f"../../v0.3.0/N0{n}-01/pair/result.json")
    ref = read(reference)
    if ref["target"] != "pair" or ref["config"] != read(f"configs/blind_N{n}.json"):
        raise ValueError("wrong released control")
    rows = [audit(n, i, p, "native", ref, restart_keep=k) for i, p, k in cases]
    base = rows[0]
    for r in rows:
        if qr:
            if r["subspace"] != 16 or r["host"] != base["host"]:
                raise ValueError("expected same-node p16 controls")
            recheck(n, r)
            r["max_dE_base"] = max(abs(a-b) for a,b in zip(r["energies"], base["energies"]))
            r["passed"] = r["passed"] and not r["qr"]["failed_residuals"] and r["max_dE_base"] <= 1e-8
        ratios = {key: r[key]/base[key] for key in
                  ("scan_s", "wall_s", "scan_peak_kib", "process_peak_kib")}
        r["versus_first"] = ratios
        r["fits_memory"] = max(ratios["scan_peak_kib"], ratios["process_peak_kib"]) <= 1.05
        r["faster_within_budget"] = (r["passed"] and base["passed"] and r["fits_memory"]
                                     and max(ratios["scan_s"], ratios["wall_s"]) < 1)
    return dict(N=n, passed=all(r["passed"] for r in rows), rows=rows,
                inputs=digest(Path("inputs.sha256")), reference=digest(reference),
                report=digest(Path(__file__)))


if __name__ == "__main__":
    qr = sys.argv[1:2] == ["--qr"]
    n, *cases = sys.argv[2:] if qr else sys.argv[1:]
    result = compare(int(n), [tuple(map(int, s.split(":"))) for s in cases], qr=qr)
    print(json.dumps(result, allow_nan=False, indent=2))
    if not result["passed"]:
        sys.exit(2)
