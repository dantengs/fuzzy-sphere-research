"""Time a child, or summarize the measured phases of an open DMRG trial."""
import json
import re
import resource
import subprocess
import sys
import time
from pathlib import Path

import psutil


def timed(out, argv):
    # Sample outside Python/block2 so that holding the GIL cannot hide a sweep.
    start = time.monotonic()
    with out.with_suffix(".rss").open("x") as trace:
        child = subprocess.Popen(argv)
        proc = psutil.Process(child.pid)
        while child.poll() is None:
            try:
                rss = proc.memory_info().rss // 1024
            except psutil.NoSuchProcess:
                break
            print(time.monotonic_ns(), rss, file=trace)
            time.sleep(.02)
        code = child.wait()
    with out.open("x") as f:
        json.dump(dict(peak_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                       wall_s=time.monotonic()-start, exit=code), f)
    return code


def summarize(path, records):
    """Use the kernel high water mark if it rose, otherwise report bounds."""
    samples, sweeps = [], []
    for name in ("full", "prefix", "resume"):
        trace = path / (name+".rss")
        if not trace.exists():
            continue
        samples.extend(tuple(map(int, line.split())) for line in trace.read_text().splitlines())
        log = trace.with_suffix(".log").read_text(errors="replace")
        sweeps.extend(re.split(r"(?m)^Sweep\s*=\s*\d+", log)[1:])
    if len(sweeps) != sum(len(s["aux_sweeps"]) for s in records):
        raise ValueError("incomplete sweep profile")
    result, first = [], 0
    for s in records:
        last = first + len(s["aux_sweeps"])
        body = "\n".join(sweeps[first:last])
        first = last
        times = {k: sum(map(float, re.findall(k+r"\s*=\s*([\d.]+)", body)))
                 for k in ("Teig", "Tprt", "Tdm", "Tsplt", "Tmve", "Trot", "Teff",
                           "Torth", "Tread", "Twrite", "Tblk")}
        sizes = {}
        for k in ("Hmem", "Wmem", "Pmem"):
            matches = re.findall(k+r"\s*=\s*([\d.]+)\s*([KMGT]?)B", body)
            sizes[k] = max((float(x)*1024**" KMGT".index(u or " ") for x,u in matches), default=None)
        profile = dict(M=s["M"], used=s["used"], sweep_s=s["dmrg_s"], measure_s=s["measure_s"],
                       timers_s=times, block2_approx_bytes=sizes,
                       ndav=sum(map(int, re.findall(r"Ndav\s*=\s*(\d+)", body))))
        a, b, c = s["phase_marks"]
        for key, start, end in (("scan", a, b), ("measurement", b, c)):
            observed = [rss for t, rss in samples if start[0] <= t <= end[0]]
            peak = max([start[2], end[2], *observed])
            if end[1] > start[1]:
                peak = max(peak, end[1])
            profile[key] = dict(lower_kib=peak, upper_kib=max(end[1], peak),
                                samples=len(observed), initial_kib=start[2])
        result.append(profile)
    return result


if __name__ == "__main__":
    if sys.argv[1] == "time":
        sys.exit(timed(Path(sys.argv[2]), sys.argv[3:]))
    folder = Path(sys.argv[1])
    data = json.loads((folder/"result.json").read_text())
    print(json.dumps(summarize(folder, data["records"]), indent=2))
