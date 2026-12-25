"""Audit paired local/remote p16 k4 scans. Pass N and two wave TSV files."""
import json
import sys
from pathlib import Path

from perf_central_report import audit, digest, read
from perf_restart import recheck


def placement(n, row, host, mode):
    job = row["job"]
    trace = Path(f"numa-{job}.jsonl")
    meta, *samples = map(json.loads, trace.read_text().splitlines())
    log = Path(f"numa-{job}.out")
    affinity, = [json.loads(s.split(" ", 2)[2]) for s in log.read_text().splitlines()
                 if s.startswith("solver ")]
    cpu, mem = meta["cpu"], meta["mem"]
    if (meta["job"] != job or meta["N"] != n or row["host"] != meta["host"]
            or meta["host"] != f"example-node-384-{host}" or cpu not in (0, 1) or mem not in (0, 1)
            or mode != ("local" if cpu == mem else "remote") or row["cpus"] != affinity
            or not samples or any(a[1] > b[0] for a, b in zip(samples, samples[1:]))):
        raise ValueError("NUMA identity, mode, affinity or clock mismatch")
    records = read(f"open-{job}-core32/result.json")["records"]
    for stage, record in zip(row["stages"], records):
        start, end = [mark[0] for mark in record["phase_marks"][:2]]
        part = [x for x in samples if start <= x[0] <= x[1] <= end]
        if not part:
            raise ValueError(f"missing scan placement for job {job}")
        points = [start] + [x[0] for x in part] + [end]
        gap = max(b-a for a, b in zip(points, points[1:])) * 1e-9
        min_frac = min(x[2+mem]/(x[2]+x[3]) for x in part)
        cg_frac = sum(x[4+mem] for x in part)/sum(x[4]+x[5] for x in part)
        stage["placement"] = dict(start_ns=start, end_ns=end, samples=len(part), max_gap_s=gap,
            min_fraction=min_frac, cgroup_fraction=cg_frac,
            peak_anon_bytes=max(part, key=lambda x:x[2]+x[3])[2:4],
            ok=gap <= 3*meta["interval_s"] and min(min_frac, cg_frac) >= .99)
    row["placement_ok"] = all(s["placement"]["ok"] for s in row["stages"])
    row.update(cpu=cpu, mem=mem, mode=mode, trace=meta, samples=samples)
    row["sha256"].update({f.name:digest(f) for f in (trace, log)})


def compare(n, waves):
    if n not in (7, 8) or len(waves) != 2:
        raise ValueError("expected two waves of released N=7/8 pairs")
    reference = Path(f"../../v0.3.0/N0{n}-01/pair/result.json")
    ref = read(reference)
    if ref["target"] != "pair" or ref["config"] != read(f"configs/blind_N{n}.json"):
        raise ValueError("wrong control")
    rows = []
    for w, path in enumerate(waves, 1):
        for line in path.read_text().splitlines():
            job, h, mode = line.split()
            r = audit(n, int(job), 16, "native", ref, restart_keep=4)
            recheck(n, r)
            placement(n, r, h, mode)
            r["wave"] = w
            rows.append(r)
    hosts = sorted({r["host"] for r in rows})
    if len(rows) != 8 or len({r["job"] for r in rows}) != 8 or len(hosts) != 2:
        raise ValueError("incomplete crossover")
    pairs = []
    keys = ("scan_s", "wall_s", "scan_peak_kib", "process_peak_kib", "cgroup_peak_bytes")
    for host in hosts:
        for wave in (1, 2):
            x, y = [r for r in rows if r["host"] == host and r["wave"] == wave]
            if x["mode"] != y["mode"] or x["cpu"] == y["cpu"] or set(x["cpus"]) & set(y["cpus"]):
                raise ValueError("unbalanced host")
            a, b = (r["stages"][0]["placement"] for r in (x, y))
            if max(a["start_ns"], b["start_ns"]) >= min(a["end_ns"], b["end_ns"]):
                raise ValueError("expected concurrent scans")
        for cpu in (0, 1):
            local, remote = sorted([r for r in rows if r["host"] == host and r["cpu"] == cpu],
                                   key=lambda r:r["mode"])
            if (local["mode"], remote["mode"]) != ("local", "remote") or local["cpus"] != remote["cpus"]:
                raise ValueError("unmatched physical CPUs")
            diff = max(abs(a-b) for a,b in zip(local["energies"], remote["energies"]))
            ok = diff <= 1e-8 and all(r["passed"] and r["placement_ok"] for r in (local,remote))
            pairs.append(dict(host=host, cpu=cpu, local=local["job"], remote=remote["job"],
                              passed=ok, max_dE=diff,
                              local_over_remote={k:local[k]/remote[k] for k in keys} if ok else None))
    if sum(r["wave"] == 1 and r["mode"] == "local" for r in rows) != 2:
        raise ValueError("unbalanced period order")
    return dict(N=n, passed=all(p["passed"] for p in pairs), pairs=pairs, rows=rows,
                inputs=digest(Path("inputs.sha256")), design=digest(Path("design.txt")),
                report=digest(Path(__file__)), reference=digest(reference),
                waves={path.name:digest(path) for path in waves})


if __name__ == "__main__":
    result = compare(int(sys.argv[1]), [Path(s) for s in sys.argv[2:]])
    print(json.dumps(result, allow_nan=False))
    if not result["passed"]:
        sys.exit(2)
