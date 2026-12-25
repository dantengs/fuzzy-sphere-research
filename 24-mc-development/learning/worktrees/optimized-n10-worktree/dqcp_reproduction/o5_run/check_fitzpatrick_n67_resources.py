#!/usr/bin/env python3
"""Fail-closed resource gate for a single N=6/7 benchmark run.

This gate deliberately validates only operational telemetry.  It never turns a
numerical result into a physical acceptance.  The Slurm wrapper is expected to
write text snapshots using cgroup-v2 names (``memory.peak``, ``memory.events``,
``memory.swap.current``, ``memory.swap.peak``) before and after the numerical
child.  Keeping parsers below pure makes malformed or incomplete telemetry
easy to test without a scheduler allocation.  ``cpuset.cpus.effective`` is
the task cgroup's CPU set and may include SMT siblings; the required
``task.cpus_allowed_list`` is the allocation-specific task affinity.
"""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import tempfile


RESOURCE_LOG_RSS = re.compile(
    r"Maximum resident set size \(kbytes\):\s*(\d+)", re.IGNORECASE)
RESOURCE_LOG_EXIT = re.compile(r"Exit status:\s*(\d+)", re.IGNORECASE)
RESOURCE_LOG_NUMBERS = {
    "wall_seconds": re.compile(r"Elapsed wall time \(seconds\):\s*([0-9.eE+-]+)"),
    "user_seconds": re.compile(r"User time \(seconds\):\s*([0-9.eE+-]+)"),
    "system_seconds": re.compile(r"System time \(seconds\):\s*([0-9.eE+-]+)"),
    "cpu_hours": re.compile(r"CPU hours:\s*([0-9.eE+-]+)"),
    "major_page_faults": re.compile(r"Major page faults:\s*(\d+)"),
    "minor_page_faults": re.compile(r"Minor page faults:\s*(\d+)"),
    "read_bytes": re.compile(r"Process read bytes:\s*(\d+)"),
    "write_bytes": re.compile(r"Process write bytes:\s*(\d+)"),
}
KEY_VALUE = re.compile(r"^\s*([A-Za-z][A-Za-z0-9_.-]*)\s*(?:=|:)\s*(.*?)\s*$")
CPUSET_VALUE = re.compile(
    r"(?:^|\n)\s*(?:cpuset\.cpus(?:\.effective)?|Cpus_allowed_list)\s*(?:=|:)\s*([^\s#]+)",
    re.IGNORECASE)
MEMORY_UNITS = {
    "": 1, "B": 1, "K": 1024, "KB": 1024, "KIB": 1024,
    "M": 1024 ** 2, "MB": 1024 ** 2, "MIB": 1024 ** 2,
    "G": 1024 ** 3, "GB": 1024 ** 3, "GIB": 1024 ** 3,
    "T": 1024 ** 4, "TB": 1024 ** 4, "TIB": 1024 ** 4,
}


def read_regular_text(path):
    """Read a required, non-symlink regular text file."""
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"missing or linked evidence file: {path}")
    return path.read_text(encoding="utf-8", errors="replace")


def parse_key_value_text(text):
    """Return a strict key=value mapping; conflicting duplicate keys fail."""
    result = {}
    for raw in text.splitlines():
        match = KEY_VALUE.match(raw)
        if not match:
            continue
        key, value = match.group(1), match.group(2).strip()
        if key in result and result[key] != value:
            raise ValueError(f"conflicting metadata value for {key}")
        result[key] = value
    return result


def parse_nonnegative_int(value, label):
    value = str(value).strip()
    if not re.fullmatch(r"\d+", value):
        raise ValueError(f"{label} must be a non-negative integer")
    return int(value)


def parse_memory_bytes(value, label):
    """Parse Slurm/sstat-style binary-unit byte values without rounding."""
    match = re.fullmatch(r"\s*(\d+)\s*([A-Za-z]*)\s*", str(value))
    if not match:
        raise ValueError(f"invalid {label} value: {value!r}")
    unit = match.group(2).upper()
    if unit not in MEMORY_UNITS:
        raise ValueError(f"unsupported {label} unit: {unit}")
    return int(match.group(1)) * MEMORY_UNITS[unit]


def parse_cpuset(value):
    """Return CPUs in a Linux cpuset expression such as ``0-3,8,10-11``."""
    seen = set()
    if not value or value.strip() in ("", "-"):
        raise ValueError("empty cpuset")
    for part in value.strip().split(","):
        if re.fullmatch(r"\d+", part):
            indices = (int(part),)
        else:
            match = re.fullmatch(r"(\d+)-(\d+)", part)
            if not match or int(match.group(2)) < int(match.group(1)):
                raise ValueError(f"invalid cpuset component: {part!r}")
            indices = range(int(match.group(1)), int(match.group(2)) + 1)
        for index in indices:
            if index in seen:
                raise ValueError("overlapping cpuset components")
            seen.add(index)
    if not seen:
        raise ValueError("empty cpuset")
    return seen


def parse_cpuset_size(value):
    """Count a Linux cpuset expression without losing overlap validation."""
    return len(parse_cpuset(value))


def parse_cpuset_snapshot(text):
    """Extract exactly one cgroup/Slurm CPU list from a topology snapshot."""
    values = CPUSET_VALUE.findall(text)
    if not values:
        raise ValueError("topology snapshot lacks cpuset metadata")
    sizes = {parse_cpuset_size(value) for value in values}
    if len(sizes) != 1:
        raise ValueError("conflicting cpuset metadata")
    return next(iter(sizes))


def parse_lscpu_topology(text):
    """Parse online rows emitted by ``lscpu -e=CPU,CORE,SOCKET,NODE,ONLINE``."""
    result = {}
    for line in text.splitlines():
        match = re.fullmatch(
            r"\s*(\d+)\s+(\d+)\s+(\d+)\s+(-?\d+)\s+(yes|no)\s*",
            line, re.IGNORECASE)
        if not match:
            continue
        cpu, core, socket, node, online = match.groups()
        if online.lower() == "yes":
            result[int(cpu)] = (int(core), int(socket), int(node))
    if not result:
        raise ValueError("topology snapshot lacks online lscpu rows")
    return result


def parse_cgroup_snapshot(text):
    """Parse the key=value cgroup-v2 snapshot written by the Slurm wrapper.

    Memory, swap, event, cpuset and affinity evidence remain mandatory.  Some
    supported cluster kernels omit PSI entirely; that capability is recorded
    explicitly and no pressure-stall claim is made for those jobs.
    """
    values = parse_key_value_text(text)
    required = (
        "cgroup_path", "memory.current", "memory.peak", "memory.max", "memory.swap.current",
        "memory.swap.peak", "memory.events.max", "memory.events.oom",
        "memory.events.oom_kill", "cpuset.cpus.effective", "task.cpus_allowed_list",
        "memory.pressure.available", "memory.pressure.some_total",
        "memory.pressure.full_total",
    )
    missing = [key for key in required if key not in values or not values[key]]
    if missing:
        raise ValueError("incomplete cgroup-v2 snapshot: " + ", ".join(missing))
    if values["cgroup_path"].strip() in ("/", "unavailable"):
        raise ValueError("invalid cgroup path")
    memory = {
        key: parse_nonnegative_int(values[key], key)
        for key in ("memory.current", "memory.peak", "memory.swap.current", "memory.swap.peak")
    }
    memory_max_text = values["memory.max"].strip()
    memory_max = None if memory_max_text == "max" else parse_nonnegative_int(
        memory_max_text, "memory.max")
    events = {
        key.removeprefix("memory.events."): parse_nonnegative_int(values[key], key)
        for key in ("memory.events.max", "memory.events.oom", "memory.events.oom_kill")
    }
    pressure_available_text = values["memory.pressure.available"].strip().lower()
    if pressure_available_text not in ("true", "false"):
        raise ValueError("invalid memory.pressure.available")
    pressure_available = pressure_available_text == "true"
    if pressure_available:
        pressure = {
            key.removeprefix("memory.pressure.").removesuffix("_total"):
                parse_nonnegative_int(values[key], key)
            for key in ("memory.pressure.some_total", "memory.pressure.full_total")
        }
    else:
        if any(values[key].strip() != "unavailable" for key in (
                "memory.pressure.some_total", "memory.pressure.full_total")):
            raise ValueError("unavailable memory pressure must be explicit")
        pressure = None
    return {
        "path": values["cgroup_path"].strip(),
        "memory": memory,
        "memory_max": memory_max,
        "events": events,
        "pressure": pressure,
        "pressure_available": pressure_available,
        "cpuset": parse_cpuset(values["cpuset.cpus.effective"]),
        "task_affinity": parse_cpuset(values["task.cpus_allowed_list"]),
    }


def parse_process_resource_log(text):
    """Return maximum child RSS in bytes after checking the child exit status."""
    rss = RESOURCE_LOG_RSS.findall(text)
    exits = RESOURCE_LOG_EXIT.findall(text)
    if not rss or not exits or int(exits[-1]) != 0:
        raise ValueError("resource monitor evidence is missing or unsuccessful")
    rss_kib = int(rss[-1])
    if rss_kib <= 0:
        raise ValueError("process maximum RSS is not positive")
    return rss_kib * 1024


def parse_process_metrics(text):
    """Parse required phase timings, faults and /proc I/O counters."""
    metrics = {}
    for key, pattern in RESOURCE_LOG_NUMBERS.items():
        matches = pattern.findall(text)
        if not matches:
            raise ValueError(f"resource monitor lacks {key}")
        try:
            value = float(matches[-1]) if key in {
                "wall_seconds", "user_seconds", "system_seconds", "cpu_hours"
            } else int(matches[-1])
        except ValueError as exc:
            raise ValueError(f"resource monitor has invalid {key}") from exc
        if value < 0 or not (value < float("inf")):
            raise ValueError(f"resource monitor has invalid {key}")
        metrics[key] = value
    if metrics["wall_seconds"] <= 0:
        raise ValueError("resource monitor wall time is not positive")
    return metrics


def parse_sstat(text):
    """Parse optional pipe-delimited sstat output into JSON-safe rows.

    sstat can be unavailable at completion time.  Its absence is recorded as
    supplementary evidence and never replaces the mandatory process/cgroup
    measurements.
    """
    lines = [line.strip() for line in text.splitlines() if "|" in line]
    if len(lines) < 2:
        return {"available": False, "max_rss_bytes": None, "rows": 0}
    header = [field.strip() for field in lines[0].split("|")]
    if "MaxRSS" not in header:
        return {"available": False, "max_rss_bytes": None, "rows": 0}
    index = header.index("MaxRSS")
    values = []
    for line in lines[1:]:
        fields = [field.strip() for field in line.split("|")]
        if len(fields) != len(header) or index >= len(fields) or not fields[index]:
            continue
        try:
            values.append(parse_memory_bytes(fields[index], "sstat MaxRSS"))
        except ValueError:
            continue
    return {
        "available": bool(values),
        "max_rss_bytes": max(values) if values else None,
        "rows": len(values),
    }


def validate_resources(launch, topology_text, cgroup_before, cgroup_after,
                       process_log_text, allocated_memory_bytes, expected_cores=None,
                       sstat_text=""):
    """Pure fail-closed validator returning a receipt payload or raising ValueError."""
    allocation = parse_nonnegative_int(allocated_memory_bytes, "allocated memory bytes")
    if allocation <= 0:
        raise ValueError("allocated memory bytes must be positive")
    metadata = parse_key_value_text(launch) if isinstance(launch, str) else dict(launch)
    try:
        declared_cores = parse_nonnegative_int(metadata["cores"], "launch cores")
        native_threads = parse_nonnegative_int(metadata["native_threads"], "launch native_threads")
    except KeyError as exc:
        raise ValueError(f"launch.meta lacks {exc.args[0]}") from exc
    expected = declared_cores if expected_cores is None else parse_nonnegative_int(expected_cores, "expected cores")
    if expected <= 0 or declared_cores != expected or native_threads != expected:
        raise ValueError("launch core/thread metadata does not match expected cores")
    if "julia_threads" in metadata and parse_nonnegative_int(metadata["julia_threads"], "julia_threads") > expected:
        raise ValueError("Julia thread metadata exceeds allocation")
    if not topology_text.strip():
        raise ValueError("topology snapshot is empty")

    before = parse_cgroup_snapshot(cgroup_before)
    after = parse_cgroup_snapshot(cgroup_after)
    if before["path"] != after["path"]:
        raise ValueError("cgroup path changed during run")
    for snapshot_name, snapshot in (("before", before), ("after", after)):
        if len(snapshot["cpuset"]) < expected:
            raise ValueError(f"cgroup cpuset is smaller than allocation ({snapshot_name})")
        if not snapshot["task_affinity"].issubset(snapshot["cpuset"]):
            raise ValueError(f"task CPU affinity escapes cgroup cpuset ({snapshot_name})")
    topology = parse_lscpu_topology(topology_text)
    if not after["task_affinity"].issubset(topology):
        raise ValueError("task affinity contains CPUs absent from lscpu topology")
    physical_sets = []
    for snapshot_name, snapshot in (("before", before), ("after", after)):
        selected_snapshot = [topology[cpu] for cpu in sorted(snapshot["task_affinity"])]
        physical_snapshot = {(core, socket) for core, socket, _ in selected_snapshot}
        if len(physical_snapshot) != expected:
            raise ValueError(
                f"task affinity does not contain the expected physical cores ({snapshot_name})")
        physical_sets.append(physical_snapshot)
    if physical_sets[0] != physical_sets[1]:
        raise ValueError("task physical-core affinity changed during run")
    selected = [topology[cpu] for cpu in sorted(after["task_affinity"])]
    physical = physical_sets[1]
    sockets = {socket for _, socket, _ in selected}
    numa_nodes = {node for _, _, node in selected if node >= 0}
    # A topology log with CPU-list evidence is useful corroboration, but older
    # lscpu-only topology logs have no allocation-specific cpuset.  The cgroup
    # snapshot above is the mandatory authority.
    topology_values = CPUSET_VALUE.findall(topology_text)
    if topology_values and parse_cpuset_snapshot(topology_text) != expected:
        raise ValueError("topology cpuset evidence conflicts with launch threads")
    peak = after["memory"]["memory.peak"]
    if before["memory_max"] != allocation or after["memory_max"] != allocation:
        raise ValueError("cgroup memory.max does not match allocated memory")
    if peak <= 0:
        raise ValueError("cgroup memory.peak is not positive")
    peak_limit = allocation * 3 // 4
    if peak > peak_limit:
        raise ValueError("cgroup memory.peak exceeds 75% of allocation")
    if after["memory"]["memory.swap.current"] != 0 or after["memory"]["memory.swap.peak"] != 0:
        raise ValueError("cgroup swap usage is non-zero")
    event_delta = {}
    for key in ("oom", "oom_kill", "max"):
        event_delta[key] = after["events"][key] - before["events"][key]
        if event_delta[key] != 0:
            raise ValueError(f"memory.events {key} changed during run")
    process_rss = parse_process_resource_log(process_log_text)
    process = parse_process_metrics(process_log_text)
    if before["pressure_available"] != after["pressure_available"]:
        raise ValueError("memory pressure capability changed during run")
    if after["pressure_available"]:
        pressure_delta = {
            key: after["pressure"][key] - before["pressure"][key]
            for key in ("some", "full")
        }
        if any(value < 0 for value in pressure_delta.values()):
            raise ValueError("memory pressure counters decreased during run")
        if pressure_delta["full"] != 0:
            raise ValueError("full memory-pressure stall occurred during run")
    else:
        pressure_delta = {"some": None, "full": None}
    sstat = parse_sstat(sstat_text)
    return {
        "resource_gate_passed": True,
        "physical_accepted": False,
        "allocated_memory_bytes": allocation,
        "allocated_cores": expected,
        "native_threads": native_threads,
        "cpuset_cores": len(after["cpuset"]),
        "task_affinity_cores": len(physical),
        "task_affinity_logical_cpus": len(after["task_affinity"]),
        "task_cpus_allowed_list": ",".join(str(cpu) for cpu in sorted(after["task_affinity"])),
        "physical_core_count": len(physical),
        "socket_count": len(sockets),
        "sockets": sorted(sockets),
        "numa_node_count": len(numa_nodes),
        "numa_nodes": sorted(numa_nodes),
        "placement": "single-socket" if len(sockets) == 1 else "cross-socket",
        "process_max_rss_bytes": process_rss,
        "wall_seconds": process["wall_seconds"],
        "user_seconds": process["user_seconds"],
        "system_seconds": process["system_seconds"],
        "cpu_hours": process["cpu_hours"],
        "major_page_faults": process["major_page_faults"],
        "minor_page_faults": process["minor_page_faults"],
        "read_bytes": process["read_bytes"],
        "write_bytes": process["write_bytes"],
        "io_bytes_per_second": (process["read_bytes"] + process["write_bytes"]) / process["wall_seconds"],
        "cgroup_memory_peak_bytes": peak,
        "cgroup_memory_max_bytes": after["memory_max"],
        "cgroup_memory_current_bytes": after["memory"]["memory.current"],
        "cgroup_memory_peak_limit_bytes": peak_limit,
        "cgroup_memory_events_before": before["events"],
        "cgroup_memory_events_after": after["events"],
        "cgroup_memory_events_delta": event_delta,
        "cgroup_memory_pressure_before": before["pressure"],
        "cgroup_memory_pressure_after": after["pressure"],
        "cgroup_memory_pressure_delta": pressure_delta,
        "cgroup_memory_pressure_available": after["pressure_available"],
        "memory_pressure_gate": (
            "passed" if after["pressure_available"] else "unavailable-kernel-interface"
        ),
        "cgroup_swap_current_bytes": after["memory"]["memory.swap.current"],
        "cgroup_swap_peak_bytes": after["memory"]["memory.swap.peak"],
        "oom_killed": False,
        "swap_used": False,
        "affinity_ok": True,
        "memory_peak_kib": peak / 1024.0,
        "memory_allocation_kib": allocation / 1024.0,
        "swap_kib": 0,
        "sstat": sstat,
        "scope": "N=6/7 resource telemetry gate only",
    }


def publish_json(path, receipt):
    """Atomically replace a receipt and its SHA256 completion marker."""
    path = Path(path)
    if path.is_symlink():
        raise ValueError("refusing to replace symlink receipt")
    path.parent.mkdir(parents=True, exist_ok=True)
    payload = (json.dumps(receipt, sort_keys=True, indent=2) + "\n").encode("utf-8")
    digest = hashlib.sha256(payload).hexdigest().encode("ascii") + b"\n"
    marker = Path(str(path) + ".complete.sha256")
    if marker.is_symlink():
        raise ValueError("refusing to replace symlink completion marker")
    temporary_paths = []
    try:
        for target, content in ((path, payload), (marker, digest)):
            fd, temporary = tempfile.mkstemp(prefix=target.name + ".tmp.", dir=target.parent)
            temporary_paths.append(temporary)
            with os.fdopen(fd, "wb") as stream:
                stream.write(content)
                stream.flush()
                os.fsync(stream.fileno())
        os.replace(temporary_paths[0], path)
        os.replace(temporary_paths[1], marker)
    finally:
        for temporary in temporary_paths:
            if os.path.exists(temporary):
                os.unlink(temporary)


def check(root, allocated_memory_bytes, expected_cores=None,
          launch_relative="launch.meta", topology_relative="topology_before.log",
          cgroup_before_relative="cgroup_before.meta", cgroup_after_relative="cgroup_after.meta",
          sstat_relative="sstat_after.log", log_relative=None):
    """Read one run root and return its validated resource receipt."""
    root = Path(root)
    if root.is_symlink() or not root.is_dir():
        raise ValueError("run root must be a non-symlink directory")
    launch = read_regular_text(root / launch_relative)
    metadata = parse_key_value_text(launch)
    if log_relative is None:
        mode = metadata.get("mode", "")
        log_relative = "sector.log" if mode.startswith("sector:") else "point.log" if mode == "point-cache-only" else ""
    if not log_relative:
        raise ValueError("launch.meta has unsupported or absent benchmark mode")
    return validate_resources(
        launch,
        read_regular_text(root / topology_relative),
        read_regular_text(root / cgroup_before_relative),
        read_regular_text(root / cgroup_after_relative),
        read_regular_text(root / log_relative),
        allocated_memory_bytes,
        expected_cores,
        read_regular_text(root / sstat_relative),
    )


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("allocated_memory_bytes")
    parser.add_argument("--expected-cores")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--launch-relative", default="launch.meta")
    parser.add_argument("--topology-relative", default="topology_before.log")
    parser.add_argument("--cgroup-before-relative", default="cgroup_before.meta")
    parser.add_argument("--cgroup-after-relative", default="cgroup_after.meta")
    parser.add_argument("--sstat-relative", default="sstat_after.log")
    parser.add_argument("--log-relative")
    args = parser.parse_args(argv)
    try:
        receipt = check(
            args.root, args.allocated_memory_bytes, args.expected_cores,
            args.launch_relative, args.topology_relative,
            args.cgroup_before_relative, args.cgroup_after_relative,
            args.sstat_relative, args.log_relative,
        )
        output = args.output or args.root / "resource_gate.json"
        publish_json(output, receipt)
        print(json.dumps(receipt, sort_keys=True))
        return 0
    except (OSError, ValueError, KeyError) as exc:
        print(json.dumps({"resource_gate_passed": False, "physical_accepted": False,
                          "error": str(exc)}, sort_keys=True))
        return 1


if __name__ == "__main__":
    sys.exit(main())
