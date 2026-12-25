#!/usr/bin/env python3
"""Fail-closed Linux process-tree and cgroup-v2 resource monitor."""

from __future__ import annotations

import argparse
import csv
import json
import os
import signal
import time
from pathlib import Path


def read_int(path: Path, default: int = 0) -> int:
    try:
        return int(path.read_text(encoding="ascii").strip())
    except (FileNotFoundError, ProcessLookupError, ValueError, PermissionError):
        return default


def read_key_values(path: Path) -> dict[str, int]:
    values: dict[str, int] = {}
    try:
        for line in path.read_text(encoding="ascii").splitlines():
            key, value, *_ = line.split()
            values[key] = int(value)
    except (FileNotFoundError, ProcessLookupError, ValueError, PermissionError):
        pass
    return values


def descendants(root_pid: int) -> list[int]:
    found: list[int] = []
    pending = [root_pid]
    seen: set[int] = set()
    while pending:
        pid = pending.pop()
        if pid in seen:
            continue
        seen.add(pid)
        if not Path(f"/proc/{pid}").exists():
            continue
        found.append(pid)
        children = Path(f"/proc/{pid}/task/{pid}/children")
        try:
            pending.extend(int(item) for item in children.read_text(encoding="ascii").split())
        except (FileNotFoundError, ProcessLookupError, ValueError, PermissionError):
            pass
    return found


def process_sample(root_pid: int) -> tuple[int, int, int, int, bool]:
    ticks = rss_kib = hwm_kib = 0
    root_running = False
    pids = descendants(root_pid)
    for pid in pids:
        try:
            stat = Path(f"/proc/{pid}/stat").read_text(encoding="ascii")
            tail = stat[stat.rfind(")") + 2 :].split()
            if pid == root_pid:
                root_running = tail[0] != "Z"
            ticks += int(tail[11]) + int(tail[12])
            for line in Path(f"/proc/{pid}/status").read_text(encoding="ascii").splitlines():
                if line.startswith("VmRSS:"):
                    rss_kib += int(line.split()[1])
                elif line.startswith("VmHWM:"):
                    hwm_kib += int(line.split()[1])
        except (FileNotFoundError, ProcessLookupError, ValueError, PermissionError, IndexError):
            continue
    return len(pids), ticks, rss_kib, hwm_kib, root_running


def cgroup_for_pid(pid: int) -> Path:
    lines = Path(f"/proc/{pid}/cgroup").read_text(encoding="ascii").splitlines()
    relative = next((line.split("::", 1)[1] for line in lines if line.startswith("0::")), None)
    if relative is None or relative == "/":
        raise RuntimeError("payload is not in a non-root unified cgroup-v2 group")
    path = (Path("/sys/fs/cgroup") / relative.lstrip("/")).resolve()
    if path == Path("/sys/fs/cgroup").resolve() or not (path / "cpu.stat").is_file():
        raise RuntimeError(f"unsafe or invalid cgroup path: {path}")
    return path


def terminate_group(pgid: int) -> None:
    try:
        os.killpg(pgid, signal.SIGTERM)
    except ProcessLookupError:
        return
    time.sleep(2.0)
    try:
        os.killpg(pgid, signal.SIGKILL)
    except ProcessLookupError:
        pass


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pid", type=int, required=True)
    parser.add_argument("--pgid", type=int, required=True)
    parser.add_argument("--cgroup", type=Path)
    parser.add_argument("--allocated-cpus", type=int, required=True)
    parser.add_argument("--guard-bytes", type=int, required=True)
    parser.add_argument("--interval", type=float, default=0.2)
    parser.add_argument("--telemetry", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--ready", type=Path, required=True)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    if args.allocated_cpus < 1 or args.interval <= 0 or args.guard_bytes < 1:
        raise ValueError("invalid resource-monitor arguments")
    discovered = cgroup_for_pid(args.pid)
    cgroup = args.cgroup.resolve() if args.cgroup else discovered
    if cgroup != discovered:
        raise RuntimeError(f"cgroup mismatch: requested={cgroup} discovered={discovered}")

    clock_ticks = os.sysconf(os.sysconf_names["SC_CLK_TCK"])
    start_wall = time.monotonic()
    start_cpu = read_key_values(cgroup / "cpu.stat").get("usage_usec", 0)
    start_events = read_key_values(cgroup / "memory.events")
    previous_wall = start_wall
    previous_ticks = 0
    previous_cgroup_cpu = start_cpu
    peak_tree_rss = peak_tree_hwm = peak_current = peak_reported = peak_swap = 0
    peak_process_cpu = peak_allocation_cpu = 0.0
    sample_count = 0
    guard_reason = ""
    fieldnames = [
        "elapsed_seconds", "process_count", "tree_cpu_ticks", "tree_rss_kib",
        "tree_hwm_kib", "process_cpu_percent", "cgroup_cpu_seconds",
        "allocation_cpu_percent", "memory_current_bytes", "memory_peak_bytes",
        "swap_current_bytes", "oom", "oom_kill",
    ]
    args.telemetry.parent.mkdir(parents=True, exist_ok=True)
    with args.telemetry.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        while True:
            now = time.monotonic()
            process_count, ticks, rss_kib, hwm_kib, root_running = process_sample(args.pid)
            cpu_values = read_key_values(cgroup / "cpu.stat")
            events = read_key_values(cgroup / "memory.events")
            cgroup_cpu = cpu_values.get("usage_usec", previous_cgroup_cpu)
            memory_current = read_int(cgroup / "memory.current")
            memory_peak = read_int(cgroup / "memory.peak", memory_current)
            swap_current = read_int(cgroup / "memory.swap.current")
            delta_wall = max(now - previous_wall, 1e-9)
            if sample_count == 0:
                process_cpu = 0.0
                allocation_cpu = 0.0
            else:
                process_cpu = max(ticks - previous_ticks, 0) / clock_ticks / delta_wall * 100.0
                allocation_cpu = max(cgroup_cpu - previous_cgroup_cpu, 0) / 1e6 / delta_wall / args.allocated_cpus * 100.0
            writer.writerow({
                "elapsed_seconds": f"{now - start_wall:.6f}",
                "process_count": process_count,
                "tree_cpu_ticks": ticks,
                "tree_rss_kib": rss_kib,
                "tree_hwm_kib": hwm_kib,
                "process_cpu_percent": f"{process_cpu:.3f}",
                "cgroup_cpu_seconds": f"{max(cgroup_cpu - start_cpu, 0) / 1e6:.6f}",
                "allocation_cpu_percent": f"{allocation_cpu:.3f}",
                "memory_current_bytes": memory_current,
                "memory_peak_bytes": memory_peak,
                "swap_current_bytes": swap_current,
                "oom": events.get("oom", 0),
                "oom_kill": events.get("oom_kill", 0),
            })
            handle.flush()
            sample_count += 1
            peak_tree_rss = max(peak_tree_rss, rss_kib)
            peak_tree_hwm = max(peak_tree_hwm, hwm_kib)
            peak_current = max(peak_current, memory_current)
            peak_reported = max(peak_reported, memory_peak)
            peak_swap = max(peak_swap, swap_current)
            peak_process_cpu = max(peak_process_cpu, process_cpu)
            peak_allocation_cpu = max(peak_allocation_cpu, allocation_cpu)
            if sample_count == 1:
                args.ready.write_text(str(os.getpid()) + "\n", encoding="ascii")
            if max(memory_current, memory_peak) > args.guard_bytes:
                guard_reason = "memory_guard"
            elif swap_current > 0:
                guard_reason = "swap_used"
            elif events.get("oom", 0) > start_events.get("oom", 0) or events.get("oom_kill", 0) > start_events.get("oom_kill", 0):
                guard_reason = "cgroup_oom"
            if guard_reason:
                terminate_group(args.pgid)
                break
            if not root_running:
                break
            previous_wall = now
            previous_ticks = ticks
            previous_cgroup_cpu = cgroup_cpu
            time.sleep(args.interval)

    end_wall = time.monotonic()
    final_cpu = read_key_values(cgroup / "cpu.stat").get("usage_usec", previous_cgroup_cpu)
    final_events = read_key_values(cgroup / "memory.events")
    wall = max(end_wall - start_wall, 1e-9)
    cpu_seconds = max(final_cpu - start_cpu, 0) / 1e6
    summary = {
        "schema": "dqcp-resource-monitor/v1",
        "pid": args.pid,
        "pgid": args.pgid,
        "cgroup": str(cgroup),
        "allocated_cpus": args.allocated_cpus,
        "sample_interval_seconds": args.interval,
        "sample_count": sample_count,
        "wall_seconds": wall,
        "cgroup_cpu_seconds": cpu_seconds,
        "average_used_cores": cpu_seconds / wall,
        "average_allocation_cpu_utilization_percent": cpu_seconds / wall / args.allocated_cpus * 100.0,
        "peak_interval_process_cpu_percent": peak_process_cpu,
        "peak_interval_allocation_cpu_utilization_percent": peak_allocation_cpu,
        "peak_process_tree_rss_kib": peak_tree_rss,
        "peak_process_tree_hwm_kib": peak_tree_hwm,
        "peak_cgroup_memory_current_bytes": peak_current,
        "peak_cgroup_memory_reported_bytes": peak_reported,
        "peak_swap_current_bytes": peak_swap,
        "memory_guard_bytes": args.guard_bytes,
        "guard_triggered": bool(guard_reason),
        "guard_reason": guard_reason,
        "oom_delta": final_events.get("oom", 0) - start_events.get("oom", 0),
        "oom_kill_delta": final_events.get("oom_kill", 0) - start_events.get("oom_kill", 0),
    }
    args.summary.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 42 if guard_reason else 0


if __name__ == "__main__":
    raise SystemExit(main())
