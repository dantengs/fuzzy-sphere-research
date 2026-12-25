#!/usr/bin/env python3
"""Run one numerical child and emit stable Linux resource telemetry.

The child is a single Julia process with native worker threads.  Sampling
``/proc/<pid>`` therefore covers the numerical process without summing RSS over
threads.  RUSAGE_CHILDREN remains the authoritative completed-process record.
"""

from __future__ import annotations

import os
from pathlib import Path
import resource
import subprocess
import sys
import time


POLL_SECONDS = 0.20
PUBLISH_SECONDS = 30.0


def _proc_key_values(path: Path) -> dict[str, int]:
    result: dict[str, int] = {}
    try:
        text = path.read_text(encoding="ascii", errors="strict")
    except (FileNotFoundError, PermissionError, ProcessLookupError):
        return result
    for line in text.splitlines():
        if ":" not in line:
            continue
        key, raw = line.split(":", 1)
        token = raw.strip().split()[0] if raw.strip() else ""
        try:
            result[key] = int(token)
        except ValueError:
            continue
    return result


def _proc_text_value(path: Path, wanted: str) -> str:
    try:
        text = path.read_text(encoding="ascii", errors="strict")
    except (FileNotFoundError, PermissionError, ProcessLookupError):
        return ""
    prefix = wanted + ":"
    for line in text.splitlines():
        if line.startswith(prefix):
            return line.split(":", 1)[1].strip()
    return ""


def _parse_cpu_list(value: str) -> set[int]:
    cpus: set[int] = set()
    for part in value.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            first_text, last_text = part.split("-", 1)
            first, last = int(first_text), int(last_text)
            if first > last:
                raise ValueError("descending CPU range")
            cpus.update(range(first, last + 1))
        else:
            cpus.add(int(part))
    return cpus


def _thread_group_affinity(proc_root: Path) -> set[int]:
    """Return the union of all currently visible native-thread affinities."""
    result: set[int] = set()
    try:
        task_roots = list((proc_root / "task").iterdir())
    except (FileNotFoundError, PermissionError, ProcessLookupError):
        task_roots = []
    for task_root in task_roots:
        value = _proc_text_value(task_root / "status", "Cpus_allowed_list")
        if value:
            try:
                result.update(_parse_cpu_list(value))
            except ValueError:
                continue
    if not result:
        value = _proc_text_value(proc_root / "status", "Cpus_allowed_list")
        if value:
            try:
                result.update(_parse_cpu_list(value))
            except ValueError:
                pass
    return result


def _read_counter(path: Path) -> int:
    try:
        value = path.read_text(encoding="ascii", errors="strict").strip()
        return int(value)
    except (FileNotFoundError, PermissionError, ProcessLookupError, ValueError):
        return -1


def _publish_sample(path: Path, fields: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + f".tmp.{os.getpid()}")
    try:
        with temporary.open("x", encoding="ascii", newline="\n") as stream:
            for key in sorted(fields):
                stream.write(f"{key}={fields[key]}\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    finally:
        try:
            temporary.unlink()
        except FileNotFoundError:
            pass


def main(argv: list[str]) -> int:
    if not argv:
        raise SystemExit("usage: measure_n67_process.py COMMAND [ARG ...]")

    started = time.monotonic()
    usage_before = resource.getrusage(resource.RUSAGE_CHILDREN)
    try:
        child = subprocess.Popen(argv)
    except OSError as exc:
        print(f"resource-monitor launch failed: {exc}", file=sys.stderr)
        return 127

    status_max: dict[str, int] = {}
    io_max: dict[str, int] = {}
    affinity_cpus: set[int] = set()
    cgroup_text = os.environ.get("N67_JOB_CGROUP", "")
    sample_text = os.environ.get("N67_RESOURCE_SAMPLE_OUT", "")
    cgroup = Path(cgroup_text) if cgroup_text else None
    if cgroup is not None and (not cgroup.is_absolute() or not cgroup.is_dir()):
        child.terminate()
        child.wait()
        print("resource-monitor invalid N67_JOB_CGROUP", file=sys.stderr)
        return 126
    memory_sample_peak = 0
    swap_sample_peak = 0
    sample_count = 0
    last_publish = started

    def publish_sample() -> None:
        if not sample_text:
            return
        _publish_sample(Path(sample_text), {
            "cgroup_path": cgroup_text,
            "memory.current.sample_peak": memory_sample_peak,
            "memory.swap.current.sample_peak": swap_sample_peak,
            "sample_count": sample_count,
            "sample_period_seconds": f"{POLL_SECONDS:.3f}",
        })

    proc_root = Path("/proc") / str(child.pid)
    while child.poll() is None:
        for key, value in _proc_key_values(proc_root / "status").items():
            status_max[key] = max(status_max.get(key, 0), value)
        for key, value in _proc_key_values(proc_root / "io").items():
            io_max[key] = max(io_max.get(key, 0), value)
        affinity_cpus.update(_thread_group_affinity(proc_root))
        if cgroup is not None:
            memory_value = _read_counter(cgroup / "memory.current")
            swap_value = _read_counter(cgroup / "memory.swap.current")
            if memory_value < 0 or swap_value < 0:
                child.terminate()
                child.wait()
                print("resource-monitor lost required cgroup counters", file=sys.stderr)
                return 126
            memory_sample_peak = max(memory_sample_peak, memory_value)
            swap_sample_peak = max(swap_sample_peak, swap_value)
        sample_count += 1
        now = time.monotonic()
        if sample_text and now - last_publish >= PUBLISH_SECONDS:
            publish_sample()
            last_publish = now
        time.sleep(POLL_SECONDS)

    # Make one last best-effort sample before /proc reaps the child completely.
    for key, value in _proc_key_values(proc_root / "status").items():
        status_max[key] = max(status_max.get(key, 0), value)
    for key, value in _proc_key_values(proc_root / "io").items():
        io_max[key] = max(io_max.get(key, 0), value)
    affinity_cpus.update(_thread_group_affinity(proc_root))
    affinity = ",".join(str(cpu) for cpu in sorted(affinity_cpus))

    usage_after = resource.getrusage(resource.RUSAGE_CHILDREN)
    elapsed = time.monotonic() - started
    user_seconds = usage_after.ru_utime - usage_before.ru_utime
    system_seconds = usage_after.ru_stime - usage_before.ru_stime
    code = child.returncode
    result = code if code >= 0 else 128 - code

    if sample_text:
        publish_sample()
        # The terminal sample additionally binds the union of all observed
        # native-thread affinities.  Periodic samples intentionally omit this
        # field because the process may still be creating worker threads.
        terminal = Path(sample_text)
        fields = {
            "cgroup_path": cgroup_text,
            "memory.current.sample_peak": memory_sample_peak,
            "memory.swap.current.sample_peak": swap_sample_peak,
            "sample_count": sample_count,
            "sample_period_seconds": f"{POLL_SECONDS:.3f}",
            "task.cpus_allowed_list": affinity,
        }
        _publish_sample(terminal, fields)

    print("Resource monitor: n67 Linux RUSAGE_CHILDREN plus /proc sampling", file=sys.stderr)
    print(f"Monitor PID: {os.getpid()}", file=sys.stderr)
    print(f"Child PID: {child.pid}", file=sys.stderr)
    print(f"Elapsed wall time (seconds): {elapsed:.6f}", file=sys.stderr)
    print(f"User time (seconds): {user_seconds:.6f}", file=sys.stderr)
    print(f"System time (seconds): {system_seconds:.6f}", file=sys.stderr)
    print(f"CPU hours: {(user_seconds + system_seconds) / 3600.0:.9f}", file=sys.stderr)
    print(f"Maximum resident set size (kbytes): {usage_after.ru_maxrss}", file=sys.stderr)
    print(f"Sampled VmHWM (kbytes): {status_max.get('VmHWM', 0)}", file=sys.stderr)
    print(f"Sampled Threads (count): {status_max.get('Threads', 0)}", file=sys.stderr)
    print(f"Major page faults: {usage_after.ru_majflt - usage_before.ru_majflt}", file=sys.stderr)
    print(f"Minor page faults: {usage_after.ru_minflt - usage_before.ru_minflt}", file=sys.stderr)
    print(f"Filesystem input operations: {usage_after.ru_inblock - usage_before.ru_inblock}", file=sys.stderr)
    print(f"Filesystem output operations: {usage_after.ru_oublock - usage_before.ru_oublock}", file=sys.stderr)
    print(f"Process read bytes: {io_max.get('read_bytes', 0)}", file=sys.stderr)
    print(f"Process write bytes: {io_max.get('write_bytes', 0)}", file=sys.stderr)
    print(f"Process cancelled write bytes: {io_max.get('cancelled_write_bytes', 0)}", file=sys.stderr)
    print(f"Cgroup memory.current sampled peak (bytes): {memory_sample_peak}", file=sys.stderr)
    print(f"Cgroup memory.swap.current sampled peak (bytes): {swap_sample_peak}", file=sys.stderr)
    print(f"Cgroup sample count: {sample_count}", file=sys.stderr)
    print(f"Task CPUs allowed list: {affinity}", file=sys.stderr)
    print(f"Exit status: {result}", file=sys.stderr)
    return result


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
