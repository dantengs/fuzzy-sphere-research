#!/usr/bin/env python3
"""Sample the N12 Julia process every 0.25 s and stop at the guard cap."""
from __future__ import annotations

import os
from pathlib import Path
import signal
import subprocess
import sys
import time


def rss_kib(pid: int) -> tuple[int, int]:
    text = Path(f"/proc/{pid}/status").read_text()
    values = {}
    for line in text.splitlines():
        if line.startswith(("VmRSS:", "VmHWM:")):
            key, rest = line.split(":", 1)
            values[key] = int(rest.strip().split()[0])
    return values.get("VmRSS", 0), values.get("VmHWM", 0)


def cgroup_current() -> int | None:
    for path in ("/sys/fs/cgroup/memory.current",):
        try:
            return int(Path(path).read_text().strip())
        except (FileNotFoundError, PermissionError, ValueError):
            pass
    return None


def main() -> int:
    if len(sys.argv) < 5 or sys.argv[3] != "--":
        raise SystemExit("usage: monitor_n12_resource.py cap_GiB log.tsv -- command ...")
    cap = int(sys.argv[1]) * 1024**3
    log_path = Path(sys.argv[2])
    if cap <= 0:
        raise SystemExit("cap must be positive")
    child = subprocess.Popen(sys.argv[4:], start_new_session=True)
    def forward(signum: int, _frame: object) -> None:
        if child.poll() is None:
            os.killpg(child.pid, signum)
    signal.signal(signal.SIGTERM, forward)
    signal.signal(signal.SIGINT, forward)
    with log_path.open("a", encoding="utf-8") as log:
        if log_path.stat().st_size == 0:
            log.write("unix_time\tpid\tVmRSS_kib\tVmHWM_kib\tcgroup_current_bytes\taction\n")
        while child.poll() is None:
            try:
                rss, hwm = rss_kib(child.pid)
            except FileNotFoundError:
                break
            current = cgroup_current()
            used = max(rss * 1024, current or 0)
            action = "terminate_at_cap" if used >= cap else "sample"
            log.write(f"{time.time():.3f}\t{child.pid}\t{rss}\t{hwm}\t{current if current is not None else 'NA'}\t{action}\n")
            log.flush()
            if used >= cap:
                os.killpg(child.pid, signal.SIGTERM)
                try:
                    child.wait(timeout=30)
                except subprocess.TimeoutExpired:
                    os.killpg(child.pid, signal.SIGKILL)
                    child.wait()
                return 75
            time.sleep(0.25)
    return child.wait()


if __name__ == "__main__":
    raise SystemExit(main())
