#!/usr/bin/env python3
"""Linux stdlib child-process wall time/RSS monitor; no GNU time dependency.

One numerical child per invocation. Linux ru_maxrss is in KiB and is the
maximum RSS of a child, not a sum of simultaneous independent processes.
This is appropriate for the single-process, native-threaded Julia worker.
"""
import resource
import subprocess
import sys
import time


def main(argv):
    if not argv:
        raise SystemExit("usage: measure_fitzpatrick_process.py COMMAND [ARG ...]")
    started = time.monotonic()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    try:
        completed = subprocess.run(argv, check=False)
        code = completed.returncode
    except OSError as exc:
        print(f"resource-monitor launch failed: {exc}", file=sys.stderr)
        return 127
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    elapsed = time.monotonic() - started
    result = code if code >= 0 else 128 - code
    print("Resource monitor: Python stdlib / Linux RUSAGE_CHILDREN", file=sys.stderr)
    print(f"Elapsed wall time (seconds): {elapsed:.6f}", file=sys.stderr)
    print(f"User time (seconds): {after.ru_utime - before.ru_utime:.6f}", file=sys.stderr)
    print(f"System time (seconds): {after.ru_stime - before.ru_stime:.6f}", file=sys.stderr)
    print(f"Maximum resident set size (kbytes): {after.ru_maxrss}", file=sys.stderr)
    print(f"Exit status: {result}", file=sys.stderr)
    return result


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
