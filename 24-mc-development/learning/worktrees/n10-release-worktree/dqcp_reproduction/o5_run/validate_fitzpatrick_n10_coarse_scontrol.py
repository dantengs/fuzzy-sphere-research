#!/usr/bin/env python3
"""Fail-closed contract checker for the held N10 coarse point Slurm job."""
import argparse
from pathlib import Path
import re
import sys


def fields(text):
    return dict(re.findall(r"([A-Za-z][A-Za-z0-9/:]*)=([^\s]+)", text))


def check(text, held):
    row = fields(text)
    required = {
        "Partition": "7day", "ReqNodeList": "xeon8488c-1536-0", "NumNodes": "1",
        "NumTasks": "1", "CPUs/Task": "48", "Requeue": "0",
        "OverSubscribe": "NO",
    }
    for key, value in required.items():
        if row.get(key) != value:
            raise ValueError(f"effective Slurm contract mismatch: {key}")
    if row.get("ReqB:S:C:T", "").split(":")[-1] != "1":
        raise ValueError("effective Slurm contract mismatch: threads/core")
    # Held pending jobs commonly have NodeList=(null); placement is then
    # independently pinned by ReqNodeList and checked again by hostname in-job.
    if row.get("NodeList", "(null)") not in {"(null)", "None", "xeon8488c-1536-0"}:
        raise ValueError("effective Slurm contract mismatch: NodeList")
    if row.get("MinMemoryNode") not in {"1200G", "1228800M"}:
        raise ValueError("effective Slurm contract mismatch: memory")
    if row.get("TimeLimit") not in {"36:00:00", "1-12:00:00"}:
        raise ValueError("effective Slurm contract mismatch: time")
    if row.get("Dependency", "(null)") not in {"(null)", "None"}:
        raise ValueError("dependencies are forbidden")
    if row.get("ArrayJobId") not in {None, "(null)", "N/A"} or row.get("ArrayTaskId") not in {None, "(null)", "N/A"}:
        raise ValueError("arrays are forbidden")
    if held and (row.get("JobState") != "PENDING" or row.get("Reason") != "JobHeldUser"):
        raise ValueError("job is not held pending release")
    return True


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("effective", type=Path)
    parser.add_argument("--held", action="store_true")
    args = parser.parse_args(argv)
    try:
        check(args.effective.read_text(encoding="utf-8"), args.held)
        print("effective_scontrol_passed=true")
        return 0
    except (OSError, ValueError) as exc:
        print(f"effective_scontrol_passed=false error={exc}")
        return 1


if __name__ == "__main__":
    sys.exit(main())
