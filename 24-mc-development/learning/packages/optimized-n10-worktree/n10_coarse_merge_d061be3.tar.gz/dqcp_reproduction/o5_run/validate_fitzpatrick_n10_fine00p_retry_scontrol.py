#!/usr/bin/env python3
"""Fail-closed effective Slurm gate for the one held N10 fine:00p retry."""
import argparse
import re
from pathlib import Path

NODE = "xeon8488c-1536-0"; MEMORY = "768G"

def fields(text): return dict(re.findall(r"([A-Za-z][A-Za-z0-9/:]*)=([^\s]+)", text))

def check(text, held=False, released=False, snapshot=None, deployment=None,
          control=None, root=None):
    if held == released: raise ValueError("select exactly one lifecycle gate")
    row = fields(text)
    exact = {"Partition":"7day", "ReqNodeList":NODE, "NumTasks":"1", "CPUs/Task":"48",
             "Requeue":"0", "OverSubscribe":"NO", "Exclusive":"NODE",
             "Nice":"1000"}
    for key, value in exact.items():
        if row.get(key) != value: raise ValueError(f"effective Slurm contract mismatch: {key}")
    if row.get("NumNodes") not in {"1", "1-1"}: raise ValueError("effective Slurm contract mismatch: NumNodes")
    if row.get("ReqB:S:C:T", "").split(":")[-1] != "1": raise ValueError("effective Slurm contract mismatch: threads/core")
    if row.get("MinMemoryNode") not in {MEMORY, "786432M"}: raise ValueError("effective Slurm contract mismatch: memory")
    if row.get("TimeLimit") not in {"7-00:00:00", "168:00:00"}: raise ValueError("effective Slurm contract mismatch: time")
    if row.get("Dependency", "(null)") not in {"(null)", "None"}: raise ValueError("dependencies are forbidden")
    if row.get("ArrayJobId") not in {None,"(null)","N/A"}: raise ValueError("arrays are forbidden")
    if row.get("NodeList", "(null)") not in {"(null)","None",NODE}: raise ValueError("effective Slurm contract mismatch: node")
    if any(value is not None for value in (snapshot, deployment, control, root)):
        if any(value is None for value in (snapshot, deployment, control, root)):
            raise ValueError("all path bindings are required together")
        snapshot, deployment = Path(snapshot).resolve(), Path(deployment).resolve()
        control, root = Path(control).resolve(), Path(root)
        job_id = row.get("JobId") or row.get("JobID")
        tag = deployment.name.rsplit("_", 1)[-1]
        path_exact = {
            "WorkDir": str(snapshot),
            "Command": str(deployment / "fitzpatrick_n10_fine00p_retry.slurm.sh"),
            "StdOut": str(control / f"slurm_{job_id}.out"),
            "StdErr": str(control / f"slurm_{job_id}.err"),
            "JobName": f"o5_n10fine_00p_retry_{tag}",
        }
        if not job_id or not job_id.isdigit():
            raise ValueError("effective Slurm contract lacks numeric job id")
        for key, value in path_exact.items():
            if row.get(key) != value:
                raise ValueError(f"effective Slurm path contract mismatch: {key}")
    if held and (row.get("JobState") != "PENDING" or row.get("Reason") != "JobHeldUser"): raise ValueError("job is not held")
    if released and (row.get("JobState") not in {"PENDING","CONFIGURING","RUNNING"} or row.get("Reason") == "JobHeldUser"):
        raise ValueError("released job is invalid")
    return True

def main(argv=None):
    p=argparse.ArgumentParser(); p.add_argument("effective",type=Path)
    p.add_argument("snapshot", nargs="?"); p.add_argument("deployment", nargs="?")
    p.add_argument("control", nargs="?"); p.add_argument("root", nargs="?")
    g=p.add_mutually_exclusive_group(required=True); g.add_argument("--held",action="store_true"); g.add_argument("--released",action="store_true"); a=p.parse_args(argv)
    try: check(a.effective.read_text(), a.held, a.released, a.snapshot, a.deployment,
               a.control, a.root); print("effective_scontrol_passed=true"); return 0
    except (OSError,ValueError) as e: print(f"effective_scontrol_passed=false error={e}"); return 1
if __name__ == "__main__": raise SystemExit(main())
