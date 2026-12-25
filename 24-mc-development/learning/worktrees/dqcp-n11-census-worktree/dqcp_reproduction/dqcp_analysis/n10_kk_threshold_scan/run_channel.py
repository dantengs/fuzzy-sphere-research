#!/usr/bin/env python3
"""Run one immutable N=10 K-dagger-K threshold-scan array item."""

from __future__ import annotations

import argparse
import csv
import json
import os
import platform
import shutil
import socket
import time
from pathlib import Path

from common import (CHANNEL_IDS, SCHEMA, cgroup_metrics, derive_channel_summary,
                    load_validated_inputs, sha256_file)

try:
    import resource
except ModuleNotFoundError:  # Windows test host; production ResearchCluster is Linux.
    resource = None


def write_json(path: Path, payload: object) -> None:
    path.write_text(json.dumps(payload, indent=2, sort_keys=True, allow_nan=False) + "\n",
                    encoding="utf-8")


def write_scan(path: Path, rows: list[dict[str, object]]) -> None:
    fields = list(rows[0])
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(
    index: int,
    baseline_root: Path,
    output_root: Path,
    git_revision: str,
    expected_hashes: dict[str, str] | None = None,
) -> Path:
    if not 0 <= index < len(CHANNEL_IDS):
        raise ValueError("array index outside frozen 0..8 scope")
    started = time.perf_counter()
    usage_before = resource.getrusage(resource.RUSAGE_SELF) if resource is not None else None
    cpu_before = time.process_time()
    diagnostics, modes, input_hashes = load_validated_inputs(baseline_root, expected_hashes)
    channel_id = CHANNEL_IDS[index]
    summary, scan = derive_channel_summary(channel_id, diagnostics[channel_id], modes[channel_id])

    channels_root = output_root / "channels"
    channels_root.mkdir(parents=True, exist_ok=True)
    final = channels_root / channel_id
    if final.exists():
        raise FileExistsError(f"refusing to overwrite existing result: {final}")
    temporary = channels_root / f".{channel_id}.tmp.{os.getpid()}"
    if temporary.exists():
        shutil.rmtree(temporary)
    temporary.mkdir(mode=0o700)
    try:
        write_scan(temporary / "scan.csv", scan)
        write_json(temporary / "summary.json", summary)
        usage_after = resource.getrusage(resource.RUSAGE_SELF) if resource is not None else None
        wall_seconds = time.perf_counter() - started
        cpu_seconds = (time.process_time() - cpu_before if usage_after is None else
                       (usage_after.ru_utime + usage_after.ru_stime) -
                       (usage_before.ru_utime + usage_before.ru_stime))
        allocated_cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
        receipt = {
            "schema_version": SCHEMA,
            "channel_id": channel_id,
            "array_index": index,
            "git_revision": git_revision,
            "input_hashes": input_hashes,
            "hostname": socket.gethostname(),
            "platform": platform.platform(),
            "slurm_job_id": os.environ.get("SLURM_JOB_ID", ""),
            "slurm_array_job_id": os.environ.get("SLURM_ARRAY_JOB_ID", ""),
            "slurm_array_task_id": os.environ.get("SLURM_ARRAY_TASK_ID", ""),
            "allocated_cpus": allocated_cpus,
            "allocated_memory_mib": int(os.environ.get("SLURM_MEM_PER_NODE", "0")),
            "wall_seconds": wall_seconds,
            "cpu_seconds": cpu_seconds,
            "allocation_cpu_utilization_percent": (
                100.0 * cpu_seconds / (wall_seconds * allocated_cpus) if wall_seconds > 0 else 0.0),
            "process_peak_rss_kib": 0 if usage_after is None else usage_after.ru_maxrss,
            "status": summary["threshold_robustness_status"],
        }
        receipt.update(cgroup_metrics())
        write_json(temporary / "receipt.json", receipt)
        (temporary / "SUCCESS").write_text(f"{receipt['status']}\n", encoding="utf-8")
        artifacts = []
        for name in ("scan.csv", "summary.json", "receipt.json", "SUCCESS"):
            path = temporary / name
            artifacts.append({"path": name, "bytes": path.stat().st_size, "sha256": sha256_file(path)})
        write_json(temporary / "artifact_manifest.json", {
            "schema_version": SCHEMA,
            "channel_id": channel_id,
            "artifacts": artifacts,
        })
        os.replace(temporary, final)
    except BaseException:
        shutil.rmtree(temporary, ignore_errors=True)
        raise
    return final


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--index", required=True, type=int)
    parser.add_argument("--baseline-root", required=True, type=Path)
    parser.add_argument("--output-root", required=True, type=Path)
    parser.add_argument("--git-revision", required=True)
    args = parser.parse_args()
    result = run(args.index, args.baseline_root, args.output_root, args.git_revision)
    print(json.dumps({"status": "CHANNEL_COMPLETE", "path": str(result)}, sort_keys=True))


if __name__ == "__main__":
    main()
