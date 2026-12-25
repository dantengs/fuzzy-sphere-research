#!/usr/bin/env python3
"""Validate the deliberately small, nonexclusive N10 cohort merge jobs."""
import argparse
from pathlib import Path
import re


NODE = "xeon8474c-512-0"
SHARED = "/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829"
RUN_PARENT = f"{SHARED}/results/fitzpatrick_continuation_20260904"
SNAPSHOT = f"{SHARED}/versions/fitz_f7e1013"
WAVE_TAG = "b5d7c7f49b076610"


def fields(text):
    return dict(re.findall(r"([A-Za-z][A-Za-z0-9/:]*)=([^\s]+)", text))


def check(text, dependency, cohort, content_tag, held=False, released=False):
    if held == released:
        raise ValueError("select exactly one lifecycle state")
    if cohort not in {"coarse", "fine"} or not re.fullmatch(r"[0-9a-f]{16}", content_tag):
        raise ValueError("invalid merge release identity")
    row = fields(text)
    expected_dependency = "(null)" if dependency == "none" else dependency
    deployment = f"{SHARED}/versions/fitz_f7e1013_n10continuation_{content_tag}"
    control = f"{RUN_PARENT}/n10continuation_{cohort}_f7e1013_{WAVE_TAG}_{content_tag}_control"
    required = {"Partition": "7day", "ReqNodeList": NODE, "NumTasks": "1",
                "CPUs/Task": "2", "Requeue": "0", "Dependency": expected_dependency,
                "JobName": f"o5_n10_{cohort}_merge_{content_tag}",
                "WorkDir": SNAPSHOT,
                "Command": f"{deployment}/fitzpatrick_n10_cohort_merge.slurm.sh"}
    for key, value in required.items():
        if row.get(key) != value:
            raise ValueError(f"effective merge Slurm mismatch: {key}")
    if row.get("NumNodes") not in {"1", "1-1"}:
        raise ValueError("effective merge Slurm mismatch: NumNodes")
    if row.get("MinMemoryNode") not in {"8G", "8192M"}:
        raise ValueError("effective merge Slurm mismatch: memory")
    if row.get("TimeLimit") not in {"12:00:00", "0-12:00:00"}:
        raise ValueError("effective merge Slurm mismatch: time")
    job_id = row.get("JobId")
    if job_id is None or not job_id.isdigit():
        raise ValueError("effective merge Slurm mismatch: JobId")
    if row.get("StdOut") != f"{control}/slurm_{cohort}_{job_id}.out":
        raise ValueError("effective merge Slurm mismatch: StdOut")
    if row.get("StdErr") != f"{control}/slurm_{cohort}_{job_id}.err":
        raise ValueError("effective merge Slurm mismatch: StdErr")
    if row.get("Exclusive") not in {None, "0", "NO"}:
        raise ValueError("merge job unexpectedly requests exclusive allocation")
    if row.get("ArrayJobId") not in {None, "(null)", "N/A"} or row.get("ArrayTaskId") not in {None, "(null)", "N/A"}:
        raise ValueError("merge arrays are forbidden")
    allowed_nodes = {"(null)", "None", NODE}
    if row.get("NodeList", "(null)") not in allowed_nodes:
        raise ValueError("merge node placement drift")
    if held and (row.get("JobState") != "PENDING" or row.get("Reason") != "JobHeldUser"):
        raise ValueError("merge job is not held")
    if released and (row.get("JobState") not in {"PENDING", "CONFIGURING", "RUNNING"}
                     or row.get("Reason") == "JobHeldUser"):
        raise ValueError("merge job was not released safely")
    return True


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("effective", type=Path)
    parser.add_argument("dependency")
    parser.add_argument("cohort", choices=("coarse", "fine"))
    parser.add_argument("content_tag")
    state = parser.add_mutually_exclusive_group(required=True)
    state.add_argument("--held", action="store_true")
    state.add_argument("--released", action="store_true")
    args = parser.parse_args(argv)
    try:
        check(args.effective.read_text(encoding="utf-8"), args.dependency,
              args.cohort, args.content_tag,
              held=args.held, released=args.released)
        print("effective_scontrol_passed=true")
        return 0
    except (OSError, ValueError) as exc:
        print(f"effective_scontrol_passed=false error={exc}")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
