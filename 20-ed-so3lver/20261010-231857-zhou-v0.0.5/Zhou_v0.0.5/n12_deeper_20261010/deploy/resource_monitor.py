#!/usr/bin/env python3
"""Linux job-scoped resource monitor; no accounting-storage dependency.

Slurm MaxRSS is a task metric. Summed /proc RSS can count shared pages twice.
wait4 CPU is the direct child plus descendants whose usage it collected by waiting.
No one of those memory scopes is silently substituted for another.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import csv
import datetime as dt
import json
import math
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import time

MISSING = {"", "n/a", "na", "none", "unknown", "(null)", "not_set", "nan", "--"}


def utc_now():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def cpu_seconds(value):
    """Slurm [days-]hours:minutes:seconds, minutes:seconds, or seconds."""
    text = value.strip()
    if text.lower() in MISSING:
        return None
    try:
        days, clock = text.split("-", 1) if "-" in text else ("0", text)
        parts = [float(x) for x in clock.split(":")]
        if not 1 <= len(parts) <= 3 or not str(days).isdigit():
            return None
        total = int(days) * 86400 + sum(v * 60**i for i, v in enumerate(reversed(parts)))
        return total if math.isfinite(total) and total >= 0 else None
    except ValueError:
        return None


def memory_bytes(value, default_unit="K"):
    """Parse default sstat RSS units: bare native KiB or explicit K/M/G/T suffixes.

    ResearchCluster sstat does not support --units. Preserve and parse its default
    auto-converted suffixes instead of imposing an unavailable output option.
    """
    text = value.strip()
    if text.lower() in MISSING:
        return None
    match = re.fullmatch(r"([0-9]+(?:\.[0-9]*)?)\s*([KMGTPE]?)(?:i?[Bb])?", text, re.I)
    if not match:
        return None
    unit = match[2].upper() or ("" if text.upper().endswith("B") else default_unit)
    return int(float(match[1]) * 1024**("KMGTPE".index(unit) + 1 if unit else 0))


def parse_sstat(stdout, step):
    rows = []
    for line in stdout.splitlines():
        fields = line.split("|")
        if len(fields) < 5 or fields[0].strip() != step:
            continue
        job, average_cpu, maximum_rss, average_rss, ntasks = [x.strip() for x in fields[:5]]
        n = int(ntasks) if ntasks.isdigit() and int(ntasks) > 0 else None
        cpu = cpu_seconds(average_cpu)
        rows.append(dict(step=job, average_task_cpu_seconds=cpu, tasks=n,
                         cumulative_task_cpu_seconds=cpu*n if cpu is not None and n is not None else None,
                         maximum_task_rss_bytes=memory_bytes(maximum_rss),
                         average_task_rss_bytes=memory_bytes(average_rss)))
    # Explicit .batch only. Never sum .batch with .extern or other overlapping steps.
    return rows


def query_sstat(job_id, timeout):
    timestamp = utc_now()
    step = f"{job_id}.batch"
    command = ["sstat", "--jobs", step, "--noheader", "--parsable2",
               "--format=JobID,AveCPU,MaxRSS,AveRSS,NTasks"]
    result = dict(timestamp=timestamp, command=command, step=step, returncode=None,
                  stdout="", stderr="", error=None, rows=[], available=False,
                  rss_units="Slurm default converted suffixes; bare RSS values interpreted as native KiB")
    try:
        p = subprocess.run(command, capture_output=True, text=True, timeout=timeout, check=False)
        result.update(returncode=p.returncode, stdout=p.stdout, stderr=p.stderr)
        if p.returncode == 0:
            result["rows"] = parse_sstat(p.stdout, step)
            result["available"] = any(any(r[k] is not None for k in
                ("cumulative_task_cpu_seconds", "maximum_task_rss_bytes", "average_task_rss_bytes"))
                for r in result["rows"])
            if not result["available"]:
                result["error"] = "No available .batch metrics in sstat output"
        else:
            result["error"] = "sstat returned nonzero status"
    except (OSError, subprocess.TimeoutExpired) as error:
        result["error"] = str(error)
        if isinstance(error, subprocess.TimeoutExpired):
            for key in ("stdout", "stderr"):
                value = getattr(error, key, None) or ""
                result[key] = value.decode(errors="replace") if isinstance(value, bytes) else value
    result["completed_timestamp"] = utc_now()
    return result


def parse_proc_stat(text, page_size, ticks):
    pid = int(text[:text.index("(")].strip())
    fields = text[text.rfind(")") + 1:].split()
    # Fields14/15 are self utime/stime; deliberately exclude cutime/cstime16/17.
    return dict(pid=pid, ppid=int(fields[1]), pgrp=int(fields[2]), starttime=int(fields[19]),
                self_cpu_seconds=(int(fields[11]) + int(fields[12])) / ticks,
                rss_bytes=max(0, int(fields[21])) * page_size)


class ProcTree:
    def __init__(self, root_pid, proc_root="/proc", page_size=None, ticks=None):
        self.root_pid = root_pid
        self.proc_root = Path(proc_root)
        self.page_size = page_size if page_size is not None else os.sysconf("SC_PAGE_SIZE")
        self.ticks = ticks if ticks is not None else os.sysconf("SC_CLK_TCK")
        self.observed_cpu = {}
        self.known_identities = set()
        self.root_starttime = None
        self.peak_rss = None

    def sample(self, root_exited=False):
        records, read_errors = {}, 0
        try:
            paths = list(self.proc_root.iterdir())
        except OSError as error:
            return dict(available=False, error=str(error), rss_bytes=None,
                        sampled_cumulative_cpu_seconds_lower_bound=None, process_count=None)
        for path in paths:
            if not path.name.isdigit():
                continue
            try:
                record = parse_proc_stat((path / "stat").read_text(), self.page_size, self.ticks)
                records[record["pid"]] = record
            except (OSError, ValueError, IndexError):
                read_errors += 1  # Exit races/permissions remain visible, never used as zero CPU.
        root = records.get(self.root_pid)
        if root is not None and self.root_starttime is None and not root_exited:
            self.root_starttime = root["starttime"]
        recycled_root = root is not None and self.root_starttime is not None and root["starttime"] != self.root_starttime
        included = {pid for pid, r in records.items() if
                    (not recycled_root and (pid == self.root_pid or r["pgrp"] == self.root_pid)) or
                    (pid, r["starttime"]) in self.known_identities}
        while True:
            extra = {pid for pid, r in records.items() if r["ppid"] in included} - included
            if not extra:
                break
            included.update(extra)
        if not included and not root_exited:
            return dict(available=False, error="Root/descendants not observable during live-child sample",
                        rss_bytes=None, process_count=None, stat_read_errors=read_errors,
                        sampled_cumulative_cpu_seconds_lower_bound=sum(self.observed_cpu.values()) if self.observed_cpu else None,
                        peak_sampled_aggregate_rss_bytes=self.peak_rss)
        for pid in included:
            r = records[pid]
            identity = (pid, r["starttime"])
            self.known_identities.add(identity)
            self.observed_cpu[identity] = max(self.observed_cpu.get(identity, 0), r["self_cpu_seconds"])
        rss = sum(records[pid]["rss_bytes"] for pid in included)
        # A successful /proc scan with no remaining descendants is a measured zero RSS.
        self.peak_rss = max(self.peak_rss or 0, rss)
        return dict(available=True, error=None, rss_bytes=rss, process_count=len(included),
                    sampled_cumulative_cpu_seconds_lower_bound=sum(self.observed_cpu.values()),
                    observed_process_identities=len(self.observed_cpu), stat_read_errors=read_errors,
                    root_observed=root is not None and not recycled_root,
                    peak_sampled_aggregate_rss_bytes=self.peak_rss)


def atomic_json(path, value):
    temp = path.with_name(path.name + f".tmp.{os.getpid()}")
    with temp.open("w", encoding="utf-8") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(temp, path)


def send_group(pid, signum):
    try:
        os.killpg(pid, signum)
        return True
    except ProcessLookupError:
        return False


def group_exists(pid):
    try:
        os.killpg(pid, 0)
        return True
    except ProcessLookupError:
        return False


def monitor(args):
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    if (output / "finalsummary.json").exists():
        raise FileExistsError("Use a fresh output directory; finalsummary.json already exists")
    start = time.monotonic()
    started = utc_now()
    child = None
    child_started = child_finished = None
    usage = exit_code = None
    guard = False
    requested_signal = None
    termination_deadline = None
    unwaited_descendants = False
    error_text = None
    tree = None
    latest_proc = dict(available=False, error="child not started")
    slurm_results = []
    future = None
    executor = concurrent.futures.ThreadPoolExecutor(max_workers=1, thread_name_prefix="sstat")
    prior_handlers = {}
    samples_path = output / "samples.tsv"
    snapshots_path = output / "slurm_snapshots.tsv"
    samples_file = samples_path.open("w", newline="", encoding="utf-8")
    snapshots_file = snapshots_path.open("w", newline="", encoding="utf-8")
    sample_fields = ["timestamp", "elapsed_seconds", "process_count", "rss_bytes",
                     "sampled_cumulative_cpu_seconds_lower_bound", "average_busy_cores_lower_bound",
                     "percent_of_allocated_physical_cores_lower_bound", "available", "stat_read_errors"]
    sample_writer = csv.DictWriter(samples_file, fieldnames=sample_fields, delimiter="\t")
    sample_writer.writeheader()
    slurm_writer = csv.writer(snapshots_file, delimiter="\t")
    slurm_writer.writerow(["timestamp", "completed_timestamp", "returncode", "available", "stdout", "stderr", "error"])

    def handle_signal(signum, _frame):
        nonlocal requested_signal, termination_deadline
        requested_signal = signum
        if child is not None:
            send_group(child.pid, signum)
        if termination_deadline is None:
            termination_deadline = time.monotonic() + args.term_grace

    def collect_slurm(result):
        slurm_results.append(result)
        slurm_writer.writerow([result[k] for k in
            ("timestamp", "completed_timestamp", "returncode", "available", "stdout", "stderr", "error")])
        snapshots_file.flush()

    def snapshot():
        nonlocal latest_proc, guard, termination_deadline
        now = time.monotonic()
        latest_proc = tree.sample(root_exited=exit_code is not None)
        elapsed = max(now - child_started, 1e-9)
        cpu = latest_proc.get("sampled_cumulative_cpu_seconds_lower_bound")
        busy = cpu / elapsed if cpu is not None else None
        row = dict(timestamp=utc_now(), elapsed_seconds=elapsed,
            process_count=latest_proc.get("process_count"), rss_bytes=latest_proc.get("rss_bytes"),
            sampled_cumulative_cpu_seconds_lower_bound=cpu, average_busy_cores_lower_bound=busy,
            percent_of_allocated_physical_cores_lower_bound=100*busy/args.physical_cores if busy is not None else None,
            available=latest_proc["available"], stat_read_errors=latest_proc.get("stat_read_errors"))
        sample_writer.writerow({k: "NA" if v is None else v for k, v in row.items()})
        samples_file.flush()
        if latest_proc.get("rss_bytes") is not None and latest_proc["rss_bytes"] >= args.rss_cap_gib*1024**3:
            if not guard:
                guard = True
                send_group(child.pid, signal.SIGTERM)
                termination_deadline = now + args.term_grace
        atomic_json(output / "latest.json", dict(timestamp=utc_now(), status="running", job_id=args.job_id,
            physical_cores=args.physical_cores, rss_cap_gib=args.rss_cap_gib, proc=latest_proc,
            elapsed_seconds=elapsed, average_busy_cores_lower_bound=busy,
            percent_of_allocated_physical_cores_lower_bound=row["percent_of_allocated_physical_cores_lower_bound"],
            slurm=slurm_results[-1] if slurm_results else None, rss_guard_triggered=guard,
            requested_signal=requested_signal))

    try:
        for signum in (signal.SIGTERM, signal.SIGINT):
            prior_handlers[signum] = signal.signal(signum, handle_signal)
        child_started = time.monotonic()
        child = subprocess.Popen(args.command, start_new_session=True)
        if requested_signal is not None:
            send_group(child.pid, requested_signal)
        tree = ProcTree(child.pid)
        next_sample = next_slurm = time.monotonic()
        while exit_code is None:
            now = time.monotonic()
            if now >= next_sample:
                snapshot()
                next_sample = now + args.interval
            if future is not None and future.done():
                collect_slurm(future.result())
                future = None
            if args.job_id and future is None and now >= next_slurm:
                future = executor.submit(query_sstat, args.job_id, args.sstat_timeout)
                next_slurm = now + args.slurm_interval
            if termination_deadline is not None and now >= termination_deadline:
                send_group(child.pid, signal.SIGKILL)
                termination_deadline = None
            waited, status, child_usage = os.wait4(child.pid, os.WNOHANG)
            if waited:
                child_finished = time.monotonic()
                exit_code = os.waitstatus_to_exitcode(status)
                child.returncode = exit_code  # Popen must not reap again.
                usage = child_usage
                snapshot()
                break
            time.sleep(min(0.1, args.interval))
    except BaseException as error:
        error_text = f"{type(error).__name__}: {error}"
    finally:
        if child is not None and exit_code is not None:
            unwaited_descendants = group_exists(child.pid)
            if unwaited_descendants and exit_code == 0 and error_text is None:
                error_text = "Top-level command exited zero while its process group still contained unwaited descendants"
        # Also clean surviving same-group descendants after a terminated top-level shell.
        if child is not None and (exit_code is None or guard or requested_signal is not None or error_text or unwaited_descendants):
            send_group(child.pid, signal.SIGTERM)
            deadline = termination_deadline or time.monotonic() + args.term_grace
            while (exit_code is None or group_exists(child.pid)) and time.monotonic() < deadline:
                if exit_code is None:
                    waited, status, child_usage = os.wait4(child.pid, os.WNOHANG)
                    if waited:
                        exit_code = os.waitstatus_to_exitcode(status)
                        child.returncode = exit_code
                        usage, child_finished = child_usage, time.monotonic()
                time.sleep(0.1)
            send_group(child.pid, signal.SIGKILL)
            if exit_code is None:
                _, status, usage = os.wait4(child.pid, 0)
                exit_code = os.waitstatus_to_exitcode(status)
                child.returncode = exit_code
                child_finished = time.monotonic()
        if future is not None:
            try:
                collect_slurm(future.result(timeout=args.sstat_timeout + 2))
            except Exception as error:
                slurm_results.append(dict(available=False, error=str(error), rows=[]))
        executor.shutdown(wait=True, cancel_futures=True)
        for signum, handler in prior_handlers.items():
            signal.signal(signum, handler)
        samples_file.close()
        snapshots_file.close()
        wall = child_finished-child_started if child_finished is not None and child_started is not None else None
        cpu = usage.ru_utime+usage.ru_stime if usage is not None else None
        busy = cpu/wall if cpu is not None and wall and wall > 0 else None
        slurm_rows = [row for result in slurm_results for row in result.get("rows", [])]
        def max_available(key):
            values = [r[key] for r in slurm_rows if r[key] is not None]
            return max(values) if values else None
        wrapper_exit = 75 if guard else 128+requested_signal if requested_signal else 70 if error_text else exit_code
        if wrapper_exit is not None and wrapper_exit < 0:
            wrapper_exit = 128-wrapper_exit
        summary = dict(started_timestamp=started, finished_timestamp=utc_now(), job_id=args.job_id,
            command=args.command, child_pid=child.pid if child else None, exit_code=exit_code,
            wrapper_exit_code=wrapper_exit, error=error_text, requested_signal=requested_signal,
            rss_guard_triggered=guard, rss_cap_gib=args.rss_cap_gib, physical_cores=args.physical_cores,
            unwaited_descendants_detected=unwaited_descendants,
            full_tree_cpu_may_be_incomplete=unwaited_descendants or guard or requested_signal is not None or error_text is not None,
            child_wall_seconds=wall, monitor_wall_seconds=time.monotonic()-start,
            wait4_available=usage is not None, user_cpu_seconds=usage.ru_utime if usage else None,
            system_cpu_seconds=usage.ru_stime if usage else None, final_cpu_seconds=cpu,
            average_busy_cores=busy, average_percent_of_allocated_physical_cores=100*busy/args.physical_cores if busy is not None else None,
            cpu_scope="wait4 direct child plus descendants whose usage was collected by waiting; excludes monitor/sstat; not guaranteed for detached/unwaited descendants",
            peak_sampled_aggregate_rss_bytes=tree.peak_rss if tree else None,
            aggregate_rss_scope="maximum sampled sum of resident pages for live observed descendants/process-group members; shared pages may be counted more than once; not VSZ",
            wait4_maxrss_kib=usage.ru_maxrss if usage else None,
            wait4_maxrss_scope="Linux maximum individual-process RSS in child/waited-descendant accounting; not sum of simultaneous RSS",
            proc_last_sample=latest_proc, proc_cpu_scope="sum of per-(pid,starttime) observed selfCPU maxima; lower bound misses unsampled short-lived CPU; excludes cutime/cstime",
            sample_interval_seconds=args.interval, slurm_interval_seconds=args.slurm_interval,
            slurm_available=any(r.get("available", False) for r in slurm_results),
            slurm_attempts=len(slurm_results), slurm_max_cumulative_task_cpu_seconds=max_available("cumulative_task_cpu_seconds"),
            slurm_maximum_task_rss_bytes=max_available("maximum_task_rss_bytes"),
            slurm_scope="sstat exact .batch step only; AveCPU*NTasks is reported step cumulative CPU (may be rounded/stale); MaxRSS is maximum reported task/cgroup RSS according to JobAcctGatherType, not a simultaneous aggregate job RSS measurement",
            slurm_unavailable_reason=None if any(r.get("available", False) for r in slurm_results) else
                ("job-id not provided" if not args.job_id else "no valid metrics; inspect slurm_snapshots.tsv"))
        atomic_json(output / "finalsummary.json", summary)
        atomic_json(output / "latest.json", dict(status="finished", **summary))
    return wrapper_exit if wrapper_exit is not None and wrapper_exit >= 0 else 128-exit_code if exit_code is not None else 70


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--physical-cores", type=int, required=True)
    parser.add_argument("--rss-cap-gib", type=float, required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--job-id", default=os.environ.get("SLURM_JOB_ID"))
    parser.add_argument("--interval", type=float, default=5)
    parser.add_argument("--slurm-interval", type=float, default=30)
    parser.add_argument("--sstat-timeout", type=float, default=10)
    parser.add_argument("--term-grace", type=float, default=15)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    if args.command and args.command[0] == "--":
        args.command.pop(0)
    if not args.command or args.physical_cores <= 0 or any(not math.isfinite(v) or v <= 0 for v in
        (args.rss_cap_gib, args.interval, args.slurm_interval, args.sstat_timeout, args.term_grace)):
        parser.error("command, core count and all limits/intervals must be positive")
    if args.job_id and not re.fullmatch(r"[0-9]+(?:_[0-9]+)?(?:\+[0-9]+)?", args.job_id):
        parser.error("job-id must be a numeric Slurm job/array/heterogeneous component id")
    if not sys.platform.startswith("linux") or not hasattr(os, "wait4"):
        parser.error("production monitor requires Linux /proc and wait4")
    return monitor(args)


if __name__ == "__main__":
    sys.exit(main())
