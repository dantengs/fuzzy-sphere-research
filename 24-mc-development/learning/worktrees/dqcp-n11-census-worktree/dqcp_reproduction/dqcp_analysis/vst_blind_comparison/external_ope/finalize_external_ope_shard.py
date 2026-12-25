#!/usr/bin/env python3
"""Atomically attach measured Slurm telemetry to a scientific OPE staging bundle."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
from pathlib import Path


SCIENTIFIC = {
    "finite_n_ope.csv", "singlet_isolation.csv", "component_matrix_elements.csv",
    "external_state_ledger.csv", "cache_audit.csv", "channel_checks.csv",
    "forbidden_controls.csv", "provenance.json", "SCIENTIFIC_READY",
    "finite_n_proxy_estimators.csv",
    "worker_pid.txt", "SHA256SUMS", "SHARD_READY",
}
FINAL_SCIENTIFIC = SCIENTIFIC - {"SCIENTIFIC_READY", "worker_pid.txt", "SHA256SUMS", "SHARD_READY"}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def checked_scientific(root: Path) -> int:
    files = {path.name for path in root.iterdir() if path.is_file()}
    if files != SCIENTIFIC:
        raise ValueError("scientific staging file-set mismatch: " + ",".join(sorted(files ^ SCIENTIFIC)))
    if (root / "SCIENTIFIC_READY").read_text() != "PASS\n" or (root / "SHARD_READY").read_text() != "PASS\n":
        raise ValueError("scientific staging readiness mismatch")
    lines = [line.split(",", 1) for line in (root / "SHA256SUMS").read_text().splitlines() if line]
    listed = dict(lines)
    expected = SCIENTIFIC - {"SHA256SUMS", "SHARD_READY"}
    if len(lines) != len(listed) or set(listed) != expected:
        raise ValueError("scientific staging receipt mismatch")
    for name, digest in listed.items():
        if sha256(root / name) != digest:
            raise ValueError(f"scientific staging hash mismatch: {name}")
    return int((root / "worker_pid.txt").read_text().strip())


def time_value(text: str, label: str) -> str:
    match = re.search(rf"^\s*{re.escape(label)}:\s*(.+?)\s*$", text, re.MULTILINE)
    if not match:
        raise ValueError(f"time-v lacks {label}")
    return match.group(1)


def elapsed_seconds(value: str) -> float:
    parts = value.split(":")
    if len(parts) == 2:
        return float(parts[0]) * 60 + float(parts[1])
    if len(parts) == 3:
        return float(parts[0]) * 3600 + float(parts[1]) * 60 + float(parts[2])
    raise ValueError("unrecognized elapsed time")


def telemetry_lines(path: Path) -> dict[str, str]:
    rows: dict[str, str] = {}
    for line in path.read_text().splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            rows[key.strip()] = value.strip()
    return rows


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scientific-root", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    parser.add_argument("--time-v", type=Path, required=True)
    parser.add_argument("--telemetry-start", type=Path, required=True)
    parser.add_argument("--telemetry-end", type=Path, required=True)
    parser.add_argument("--pilot-nm", type=int, required=True)
    parser.add_argument("--allocated-mem-bytes", type=int, required=True)
    parser.add_argument("--admit-parallelism", type=int, default=1)
    args = parser.parse_args(argv)
    if args.output_root.exists():
        raise SystemExit("create-only output exists")
    if args.pilot_nm not in range(6, 11) or args.allocated_mem_bytes <= 0 or args.admit_parallelism < 1:
        raise SystemExit("invalid finalizer resource contract")
    try:
        julia_pid = checked_scientific(args.scientific_root)
        raw_time = args.time_v.read_text()
        exit_status = int(time_value(raw_time, "Exit status"))
        peak_rss_kb = int(time_value(raw_time, "Maximum resident set size (kbytes)"))
        cpu_percent = float(time_value(raw_time, "Percent of CPU this job got").rstrip("%"))
        elapsed = elapsed_seconds(time_value(raw_time, "Elapsed (wall clock) time (h:mm:ss or m:ss)"))
        start, end = telemetry_lines(args.telemetry_start), telemetry_lines(args.telemetry_end)
        required_start={"node","cpus","threads","affinity","cgroup.root","memory.current","memory.peak","memory.swap.current","memory.swap.peak","memory.events"}
        required_end={"memory.current","memory.peak","memory.swap.current","memory.swap.peak","memory.events"}
        if not required_start<=set(start) or not required_end<=set(end) or any(start[key]=="" for key in required_start) or any(end[key]=="" for key in required_end):
            raise ValueError("cgroup/CPU telemetry incomplete")
        cgroup_peak = int(end["memory.peak"])
        peak_swap = int(end["memory.swap.peak"]) // 1024
        swap_current = int(end["memory.swap.current"])
        events = end["memory.events"]
        parsed_events={key:int(value) for key,value in re.findall(r"([a-z_]+)\s+(\d+)",events)}
        if not {"oom","oom_kill"}<=set(parsed_events):raise ValueError("cgroup memory events incomplete")
        oom = any(parsed_events.get(key,0) for key in ("oom","oom_kill","oom_group_kill"))
        if exit_status!=0 or peak_rss_kb<=0 or cgroup_peak<=0 or not math.isfinite(cpu_percent) or cpu_percent<=0 or not math.isfinite(elapsed) or elapsed<=0:
            raise ValueError("invalid process resource telemetry")
        allocated_cpus=int(start["cpus"])
        if allocated_cpus<=0 or int(start["threads"])!=allocated_cpus or cpu_percent>125.0*allocated_cpus:
            raise ValueError("CPU allocation/utilization mismatch")
        memory_safe = max(peak_rss_kb * 1024, cgroup_peak) <= int(0.85 * args.allocated_mem_bytes)
        status = "PASS" if memory_safe and peak_swap == 0 and swap_current == 0 and not oom else "FAIL"
        admission = {
            "status": status, "pilot_nm": args.pilot_nm, "cpu_percent": cpu_percent,
            "peak_rss_kb": peak_rss_kb, "peak_swap_kb": peak_swap,
            "elapsed_seconds": elapsed, "admit_parallelism": args.admit_parallelism if status == "PASS" else 0,
        }
        if status != "PASS":
            raise ValueError("pilot admission failed memory/swap/OOM gate")
        time_sha = sha256(args.time_v)
        pilot_text = json.dumps(admission, sort_keys=True, separators=(",", ":")) + "\n"
        pilot_sha = hashlib.sha256(pilot_text.encode()).hexdigest()
        telemetry = {
            "threads": int(start["threads"]), "julia_child_pid": julia_pid,
            "node": start.get("node", "unknown"), "affinity": start.get("affinity", "unknown"),
            "peak_rss_kb": peak_rss_kb, "cgroup_peak_bytes": cgroup_peak,
            "peak_swap_kb": peak_swap, "elapsed_seconds": elapsed,
            "cpu_percent": cpu_percent, "memory_events": events,
            "time_v_sha256": time_sha, "pilot_admission_sha256": pilot_sha,
        }
        staging = Path(str(args.output_root) + f".staging.{os.getpid()}")
        if staging.exists():
            raise ValueError("finalizer staging collision")
        staging.mkdir(parents=True)
        try:
            for name in FINAL_SCIENTIFIC:
                shutil.copyfile(args.scientific_root / name, staging / name)
            shutil.copyfile(args.time_v, staging / "time-v.txt")
            (staging / "pilot_admission.json").write_text(pilot_text)
            (staging / "resource_telemetry.json").write_text(json.dumps(telemetry, sort_keys=True, separators=(",", ":")) + "\n")
            covered = sorted(path.name for path in staging.iterdir() if path.is_file())
            (staging / "SHA256SUMS").write_text("".join(f"{name},{sha256(staging / name)}\n" for name in covered))
            (staging / "SHARD_READY").write_text("PASS\n")
            staging.rename(args.output_root)
        except Exception:
            if staging.exists():
                shutil.rmtree(staging)
            raise
    except (OSError, ValueError, KeyError) as error:
        print(f"ERROR: {error}")
        return 2
    print("PASS finalized telemetry-bound external OPE shard")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
