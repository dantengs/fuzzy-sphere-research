"""Read-only monitor of already-running target-builder Julia processes.

Never submits, cancels, restarts, or changes a Slurm job. Last sampled CPU/RSS
are lower bounds when a process exits between samples, not exact final totals.
"""
import concurrent.futures
import datetime
import json
import pathlib
import subprocess
import sys
import time

JOBS = [
    dict(job=2710, sector="scalar", node="epyc7j13-256-0", pid=84009),
    dict(job=2720, sector="stress", node="example-node-384-2", pid=79035),
    dict(job=2721, sector="descendant", node="epyc7j13-256-1", pid=77010),
    dict(job=2722, sector="vector", node="example-node-384-3", pid=430147),
]
INTERVAL = 60
MAX_SECONDS = 50 * 3600


def utc_now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def remote(node, command):
    return subprocess.run(
        ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", node, command],
        capture_output=True, text=True, timeout=25, check=False,
    )


def sample(job):
    record = {**job, "sample_started_at": utc_now()}
    try:
        hz_result = remote(job["node"], "getconf CLK_TCK")
        if hz_result.returncode:
            raise RuntimeError("clock tick query: " + hz_result.stderr.strip())
        hz = int(hz_result.stdout.strip())
        pid = job["pid"]
        result = remote(job["node"], f"cat /proc/{pid}/stat /proc/{pid}/status /proc/uptime")
        if result.returncode:
            record["state"] = "exited" if f"/proc/{pid}/" in result.stderr and "No such file" in result.stderr else "read_error"
            record["detail"] = result.stderr.strip()[:1000]
            return record
        lines = result.stdout.splitlines()
        stat = lines[0]
        end = stat.rfind(")")
        fields = stat[end + 2:].split()
        ticks = int(fields[11]) + int(fields[12])
        start_ticks = int(fields[19])
        uptime = float(lines[-1].split()[0])
        status = {}
        for line in lines[1:-1]:
            key, separator, value = line.partition(":")
            if separator:
                status[key] = value.strip()
        def memory_bytes(name):
            value = status.get(name)
            return int(value.split()[0]) * 1024 if value else None
        record.update(
            state="running", process_name=status.get("Name"),
            kernel_process_state=fields[0], clock_ticks_per_second=hz,
            process_start_ticks=start_ticks, cpu_seconds=ticks / hz,
            process_elapsed_seconds=uptime - start_ticks / hz,
            rss_bytes=memory_bytes("VmRSS"), peak_rss_so_far_bytes=memory_bytes("VmHWM"),
            threads=status.get("Threads"), sample_finished_at=utc_now(),
        )
    except Exception as error:
        record.update(state="read_error", detail=str(error))
    return record


def main(directory):
    directory = pathlib.Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    pending = {job["job"]: job for job in JOBS}
    starts, latest, ended = {}, {}, {}
    begin = time.monotonic()
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        while pending and time.monotonic() - begin < MAX_SECONDS:
            cycle = time.monotonic()
            for record in pool.map(sample, list(pending.values())):
                key = record["job"]
                if record["state"] == "running":
                    starts.setdefault(key, record["process_start_ticks"])
                    if starts[key] != record["process_start_ticks"]:
                        record["state"] = "pid_reused"
                    else:
                        latest[key] = record
                with (directory / f"job_{key}.jsonl").open("a", encoding="utf-8") as stream:
                    stream.write(json.dumps(record, sort_keys=True) + "\n")
                if record["state"] in {"exited", "pid_reused"}:
                    ended[key] = record
                    pending.pop(key, None)
            summary = dict(
                updated_at=utc_now(), interval_seconds=INTERVAL,
                scope="Existing Julia processes only; excludes prerequisite processes and does not measure parallel efficiency",
                final_value_warning="Last CPU and peak RSS samples are lower bounds if process exits between reads; not exact final totals",
                latest_samples=latest, ended=ended, pending_jobs=list(pending),
            )
            temporary = directory / "summary.tmp"
            temporary.write_text(json.dumps(summary, indent=2, sort_keys=True), encoding="utf-8")
            temporary.replace(directory / "summary.json")
            print(utc_now(), "pending", list(pending), flush=True)
            if pending:
                time.sleep(max(0, INTERVAL - (time.monotonic() - cycle)))


if __name__ == "__main__":
    main(sys.argv[1])
