"""Audit N=7/8 native and 17..64 selective scans, plus an independent paired replay.

Usage: python -B tests/perf_band_report.py [--xsmm] N PROBE NATIVE SCAN [NATIVE SCAN ...]
       python -B tests/perf_band_report.py --right N NATIVE SCANRIGHT [NATIVE SCANRIGHT ...]
Exit 2 means a numerical rejection. Compare memory and time separately.
"""
import json
import sys
import inspect
from pathlib import Path
from statistics import mean

from perf_central_report import audit, digest, read
from perf_kernel_report import report
from perf_kernel import registry_budget


def collect(n, probe, *jobs, mode="band"):
    if (n not in (7, 8) or not jobs or len(jobs)%2
            or len(set((probe, *jobs))) != len(jobs)+1):
        raise ValueError("one probe and distinct control/candidate pairs")
    src = Path(f"../../v0.3.0/N0{n}-01/pair/result.json")
    ref = read(src)
    if ref["target"] != "pair" or ref["config"] != read(f"configs/blind_N{n}.json"):
        raise ValueError("wrong released pair")
    if (mode == "right") != (probe is None):
        raise ValueError("only the exploratory right-bond test is scan-only")
    paired = None if probe is None else report(n, probe, mode)
    rows = []
    for i,job in enumerate(jobs):
        tuned = i % 2
        row = audit(n, job, 16, "scan"+mode if tuned else "native", ref)
        path = Path(f"open-{job}-core32")/"central.jsonl"
        calls = flops = size = kernels = 0
        mid = {b:[0,0] for b in range(n-2,n+1)}
        for line in path.read_text().splitlines():
            r = json.loads(line)
            if ("cumulative_selected" in r) != bool(tuned) or "samples" in r:
                raise ValueError("unexpected routing or timed replay in a scan")
            if tuned:
                a, b = r["cumulative_selected"]
                if mode == "right" and r["bond"] != n and (a,b) != (calls,flops):
                    raise ValueError("routed outside the right central bond")
                if a < calls or b < flops or (a == calls) != (b == flops):
                    raise ValueError("inconsistent GEMM counters")
                if r["bond"] in mid:
                    mid[r["bond"]][0] += a-calls
                    mid[r["bond"]][1] += b-flops
                if mode == "xsmm":
                    size = max(size, r["registry_bytes"])
                    kernels = max(kernels, r["kernels"])
                calls, flops = a, b
        if tuned:
            if not (mid[n][0] if mode == "right" else all(c for c,_ in mid.values())):
                raise ValueError("missing central products")
            row.update(central_routed=mid)
            if mode == "xsmm":
                if not kernels or size > registry_budget(n):
                    raise ValueError("check LIBXSMM registry")
                row.update(registry_bytes=size, kernels=kernels)
        row.update(routed_calls=calls, routed_flops=flops)
        rows.append(row)
    # Use the maximum of each arm for memory and mean of each arm for time.
    ratios = {}
    for k in ("scan_s","wall_s","scan_peak_kib","process_peak_kib"):
        fn = mean if k.endswith("_s") else max
        ratios[k] = fn(r[k] for r in rows[1::2])/fn(r[k] for r in rows[::2])
    passed = (paired is None or paired["passed"]) and all(r["passed"] for r in rows)
    fits = max(ratios["scan_peak_kib"],ratios["process_peak_kib"]) <= 1.05
    lib = "libxsmm.so.2" if mode == "xsmm" else "libblis-mt.so.5.2.0"
    return dict(N=n, mode=mode, passed=passed, fits_memory=fits,
                faster_within_budget=passed and fits and max(ratios["scan_s"],ratios["wall_s"])<1,
                ratios=ratios, rows=rows, probe=paired, reference=digest(src),
                report=digest(Path(__file__)), kernel_report=digest(Path(inspect.getfile(report))),
                library=digest(Path(lib)), bridge=digest(Path("gemm.so")))


if __name__ == "__main__":
    xsmm = sys.argv[1:2] == ["--xsmm"]
    if sys.argv[1:2] == ["--right"]:
        data = collect(int(sys.argv[2]), None, *map(int,sys.argv[3:]), mode="right")
    else:
        data = collect(*map(int,sys.argv[2 if xsmm else 1:]), mode="xsmm" if xsmm else "band")
    print(json.dumps(data,allow_nan=False,indent=2))
    if not data["passed"]:
        sys.exit(2)
