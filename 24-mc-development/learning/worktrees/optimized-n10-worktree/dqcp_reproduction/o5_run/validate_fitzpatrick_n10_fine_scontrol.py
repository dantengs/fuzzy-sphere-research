#!/usr/bin/env python3
"""Fail-closed effective-Slurm checker for one held N10 fine sector."""
import argparse
import re
import sys
from pathlib import Path


FLEX_CANDIDATES = "example-node-384-[1-2],xeon8474c-512-[0-1]"
ALLOWED_NODES = {"xeon8488c-1536-0", "xeon8474c-512-0", "xeon8474c-512-1",
                 "example-node-384-1", "example-node-384-2", FLEX_CANDIDATES}


def fields(text):
    return dict(re.findall(r"([A-Za-z][A-Za-z0-9/:]*)=([^\s]+)", text))


def check(text, node, memory, held=False, released=False):
    if held == released:
        raise ValueError("select exactly one lifecycle gate")
    if node not in ALLOWED_NODES:
        raise ValueError("node is not whitelisted")
    row = fields(text)
    required = {"Partition": "7day", "ReqNodeList": node,
                "NumTasks": "1", "CPUs/Task": "48", "Requeue": "0",
                "OverSubscribe": "NO"}
    for key, value in required.items():
        if row.get(key) != value:
            raise ValueError(f"effective Slurm contract mismatch: {key}")
    if row.get("NumNodes") not in {"1", "1-1"}:
        raise ValueError("effective Slurm contract mismatch: NumNodes")
    if row.get("ReqB:S:C:T", "").split(":")[-1] != "1":
        raise ValueError("effective Slurm contract mismatch: threads/core")
    permitted_nodelists = {"(null)", "None", node}
    if node == FLEX_CANDIDATES:
        permitted_nodelists |= {"example-node-384-1", "example-node-384-2",
                                "xeon8474c-512-0", "xeon8474c-512-1"}
    if row.get("NodeList", "(null)") not in permitted_nodelists:
        raise ValueError("effective Slurm contract mismatch: NodeList")
    if row.get("MinMemoryNode") not in {memory, str(int(memory[:-1]) * 1024) + "M"}:
        raise ValueError("effective Slurm contract mismatch: memory")
    if row.get("TimeLimit") not in {"7-00:00:00", "168:00:00"}:
        raise ValueError("effective Slurm contract mismatch: time")
    if row.get("Dependency", "(null)") not in {"(null)", "None"}:
        raise ValueError("dependencies are forbidden")
    if row.get("ArrayJobId") not in {None, "(null)", "N/A"} or row.get("ArrayTaskId") not in {None, "(null)", "N/A"}:
        raise ValueError("arrays are forbidden")
    if held and (row.get("JobState") != "PENDING" or row.get("Reason") != "JobHeldUser"):
        raise ValueError("job is not held pending release")
    if released:
        if row.get("JobState") not in {"PENDING", "CONFIGURING", "RUNNING"}:
            raise ValueError("released job is already terminal or invalid")
        if row.get("Reason") == "JobHeldUser":
            raise ValueError("released job remains held")
    return True


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("effective", type=Path)
    parser.add_argument("node", choices=sorted(ALLOWED_NODES))
    parser.add_argument("memory")
    lifecycle = parser.add_mutually_exclusive_group(required=True)
    lifecycle.add_argument("--held", action="store_true")
    lifecycle.add_argument("--released", action="store_true")
    args = parser.parse_args(argv)
    try:
        check(args.effective.read_text(encoding="utf-8"), args.node, args.memory,
              held=args.held, released=args.released)
        print("effective_scontrol_passed=true")
        return 0
    except (OSError, ValueError) as exc:
        print(f"effective_scontrol_passed=false error={exc}")
        return 1


if __name__ == "__main__":
    sys.exit(main())
