#!/usr/bin/env python3
"""Python 3.9: measure.py --output DIR --cpus C [--bind-physical] -- COMMAND...

Inherit command stdout/stderr. Optional one-second /proc telemetry never aborts
the calculation. Physical binding, when requested, is a resource requirement.
"""
import argparse
import csv
import datetime as dt
import json
import os
from pathlib import Path
import subprocess
import sys
import time
try:
    import resource
except ImportError:
    resource = None


def timestamp():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def usage(kind):
    try:
        value = resource.getrusage(kind)
    except (OSError, ValueError):
        return None
    return dict(user_seconds=value.ru_utime, system_seconds=value.ru_stime,
                maxrss_raw=value.ru_maxrss)


def cpu_delta(before, after):
    return None if before is None or after is None else sum(
        after[k]-before[k] for k in ("user_seconds", "system_seconds"))


def bind_physical(cpus):
    """Select distinct physical cores without ever expanding allowed affinity."""
    allowed = sorted(os.sched_getaffinity(0))
    topology = []
    for cpu in allowed:
        path = Path("/sys/devices/system/cpu") / ("cpu" + str(cpu))
        socket = int((path / "topology/physical_package_id").read_text())
        core = int((path / "topology/core_id").read_text())
        nodes = sorted(int(p.name[4:]) for p in path.glob("node[0-9]*"))
        topology.append(dict(cpu=cpu, socket=socket, core=core,
                             numa_node=nodes[0] if nodes else None))
    topology.sort(key=lambda t: (t["socket"], t["numa_node"] if t["numa_node"] is not None else -1,
                                 t["core"], t["cpu"]))
    selected, seen = [], set()
    for entry in topology:
        identity = (entry["socket"], entry["core"])
        if identity not in seen:
            selected.append(entry)
            seen.add(identity)
        if len(selected) == cpus:
            break
    if len(selected) < cpus:
        raise ValueError("only %d allowed physical cores; requested %d" % (len(selected), cpus))
    os.sched_setaffinity(0, [entry["cpu"] for entry in selected])
    return dict(original_allowed_cpus=allowed,
                selected_cpus=[entry["cpu"] for entry in selected], selected_topology=selected)


def proc_sample(pid):
    """Aggregate own utime/stime only: child-inclusive counters would overlap."""
    entries, visited, pending = {}, set(), [pid]
    while pending:
        current = pending.pop()
        if current in visited:
            continue
        visited.add(current)
        path = Path("/proc") / str(current)
        # Linux exposes children per thread, including subprocesses created by
        # non-main threads. Visit this command's tree, never every PID on node.
        try:
            for task in (path / "task").iterdir():
                try:
                    pending.extend(int(p) for p in (task / "children").read_text().split())
                except (OSError, ValueError):
                    continue
        except OSError:
            pass
        try:
            raw = (path / "stat").read_text()
            fields = raw[raw.rfind(")")+2:].split()
            entries[current] = (int(fields[1]), int(fields[11])+int(fields[12]),
                                int(fields[21]), int(fields[36]))
        except (OSError, ValueError, IndexError):
            continue
    live = list(entries)
    if not live:
        return None
    affinity = ""
    try:
        affinity = ";".join(map(str, sorted(os.sched_getaffinity(pid))))
    except (AttributeError, OSError):
        pass
    return dict(process_count=len(live),
        aggregate_rss_bytes=sum(max(0, entries[p][2]) for p in live)*os.sysconf("SC_PAGE_SIZE"),
        live_own_cpu_seconds=sum(entries[p][1] for p in live)/os.sysconf("SC_CLK_TCK"),
        root_processor=entries[pid][3] if pid in entries else "", root_affinity=affinity)


def measure(command, output, cpus, physical=False):
    output.mkdir(parents=True, exist_ok=True)
    warnings, affinity = set(), {}
    if physical:
        try:
            affinity = bind_physical(cpus)
        except (OSError, ValueError, AttributeError) as error:
            print("Physical-core resource configuration failed: " + str(error), file=sys.stderr)
            return 2
    columns = ["timestamp_utc", "elapsed_seconds", "process_count", "aggregate_rss_bytes",
               "live_own_cpu_seconds", "root_processor", "root_affinity"]
    stream = writer = None
    try:
        stream = (output/"samples.csv").open("w", newline="", encoding="utf-8")
        writer = csv.DictWriter(stream, fieldnames=columns)
        writer.writeheader()
    except OSError as error:
        warnings.add("sample file unavailable: " + str(error))
    before = usage(resource.RUSAGE_CHILDREN) if resource else None
    monitor_before = usage(resource.RUSAGE_SELF) if resource else None
    started_utc, started = timestamp(), time.monotonic()
    peak_rss, sample_count, exitcode, status = None, 0, None, "launch_failed"
    try:
        child = subprocess.Popen(command)
    except OSError as error:
        warnings.add("command launch failed: " + str(error))
    else:
        while True:
            try:
                sample = proc_sample(child.pid)
                if sample is not None:
                    sample_count += 1
                    peak_rss = max(peak_rss or 0, sample["aggregate_rss_bytes"])
                    if writer:
                        writer.writerow(dict(timestamp_utc=timestamp(),
                            elapsed_seconds=time.monotonic()-started, **sample))
                        stream.flush()
            except (OSError, ValueError, AttributeError) as error:
                warnings.add("optional /proc telemetry: " + str(error))
            try:
                exitcode = child.wait(timeout=1.0)
                break
            except subprocess.TimeoutExpired:
                continue
        status = "complete" if exitcode == 0 else "failed"
    elapsed, finished_utc = time.monotonic()-started, timestamp()
    after = usage(resource.RUSAGE_CHILDREN) if resource else None
    monitor_after = usage(resource.RUSAGE_SELF) if resource else None
    cpu_seconds = cpu_delta(before, after)
    ru_maxrss_units = "KiB" if sys.platform.startswith("linux") else "platform dependent"
    children_maxrss = after.get("maxrss_raw") if after is not None else None
    rss_metrics = {
        "rss_sampled_tree_peak": dict(
            value=peak_rss,
            unit="bytes",
            source="proc_sample() reads /proc/<pid>/stat RSS for the live command process tree at one-second intervals; process RSS values are summed.",
            kind="sampled_peak_aggregate_live_process_tree",
            available=peak_rss is not None),
        "rss_getrusage_children_high_water": dict(
            value=children_maxrss,
            unit=ru_maxrss_units,
            source="resource.getrusage(RUSAGE_CHILDREN).ru_maxrss after the wrapped command has been waited for.",
            kind="cumulative_children_high_water_mark_not_delta_or_tree_sum",
            available=children_maxrss is not None),
    }
    if stream:
        try:
            stream.close()
        except OSError as error:
            warnings.add("sample stream close: " + str(error))
    report = dict(status=status, command=command, exitcode=exitcode,
        started_utc=started_utc, finished_utc=finished_utc, allocated_cores=cpus,
        wall_seconds=elapsed, physical_binding_requested=physical, physical_binding=affinity,
        child_cpu_seconds=cpu_seconds, core_seconds=cpus*elapsed,
        cpu_efficiency=cpu_seconds/(cpus*elapsed) if cpu_seconds is not None else None,
        monitor_cpu_seconds=cpu_delta(monitor_before, monitor_after),
        peak_sampled_aggregate_rss_bytes=peak_rss, sample_count=sample_count,
        sample_interval_seconds=1.0, children_rusage_before=before, children_rusage_after=after,
        ru_maxrss_units=ru_maxrss_units,
        ru_maxrss_semantics="RUSAGE_CHILDREN high-water mark, not a sum or delta; Linux reports largest child RSS, not simultaneous tree RSS.",
        cpu_semantics="RUSAGE_CHILDREN user+system delta after wait; OS includes reaped descendants. Live /proc samples use each process own utime+stime and are not integrated over time.",
        rss_semantics="Sampled sum of living RSS may count shared pages twice and miss short peaks.",
        metrics=rss_metrics,
        processor_semantics="Root stat processor is last CPU; affinity is allowed set, not thread occupancy.",
        warnings=sorted(warnings))
    try:
        temporary = output/"resources.json.tmp"
        temporary.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
        temporary.replace(output/"resources.json")
    except OSError as error:
        print("Resource report write failed after child completion: " + str(error), file=sys.stderr)
    return exitcode if exitcode is not None else 127


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cpus", type=int, required=True)
    parser.add_argument("--bind-physical", action="store_true")
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if args.cpus < 1 or not command:
        parser.error("positive --cpus and command after -- required")
    sys.exit(measure(command, args.output, args.cpus, args.bind_physical))
