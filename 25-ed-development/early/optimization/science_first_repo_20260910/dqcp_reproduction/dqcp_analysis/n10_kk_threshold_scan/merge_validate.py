#!/usr/bin/env python3
"""Fail-closed merge and independent input/result validation for nine channels."""

from __future__ import annotations

import argparse
import csv
import json
import os
import shutil
import time
from pathlib import Path

from common import (CHANNEL_IDS, SCHEMA, THRESHOLDS, cgroup_metrics, derive_channel_summary,
                    load_validated_inputs, sha256_file)

try:
    import resource
except ModuleNotFoundError:  # Windows test host; production cluster-example is Linux.
    resource = None


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def load_json(path: Path) -> object:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=lambda raw: (_ for _ in ()).throw(ValueError(raw)))


def canonical(payload: object) -> str:
    return json.dumps(payload, sort_keys=True, separators=(",", ":"), allow_nan=False)


def verify_manifest(channel_dir: Path, channel_id: str) -> None:
    manifest = load_json(channel_dir / "artifact_manifest.json")
    require(isinstance(manifest, dict), f"bad manifest: {channel_id}")
    require(manifest["schema_version"] == SCHEMA and manifest["channel_id"] == channel_id,
            f"manifest identity mismatch: {channel_id}")
    rows = manifest["artifacts"]
    require({row["path"] for row in rows} == {"scan.csv", "summary.json", "receipt.json", "SUCCESS"},
            f"manifest scope mismatch: {channel_id}")
    for row in rows:
        path = channel_dir / row["path"]
        require(path.is_file(), f"missing channel artifact: {channel_id}/{row['path']}")
        require(path.stat().st_size == row["bytes"] and sha256_file(path) == row["sha256"],
                f"channel artifact hash mismatch: {channel_id}/{row['path']}")


def merge(
    baseline_root: Path,
    output_root: Path,
    expected_hashes: dict[str, str] | None = None,
) -> Path:
    started = time.perf_counter()
    cpu_before = time.process_time()
    usage_before = resource.getrusage(resource.RUSAGE_SELF) if resource is not None else None
    diagnostics, modes, input_hashes = load_validated_inputs(baseline_root, expected_hashes)
    channels_root = output_root / "channels"
    require(channels_root.is_dir(), "missing channels directory")
    actual_dirs = {path.name for path in channels_root.iterdir() if path.is_dir() and not path.name.startswith(".")}
    require(actual_dirs == set(CHANNEL_IDS), "channel result scope is not exactly the nine-item whitelist")

    summary_rows: list[dict[str, object]] = []
    scan_rows: list[dict[str, object]] = []
    git_revisions: set[str] = set()
    for index, channel_id in enumerate(CHANNEL_IDS):
        channel_dir = channels_root / channel_id
        verify_manifest(channel_dir, channel_id)
        observed_summary = load_json(channel_dir / "summary.json")
        observed_receipt = load_json(channel_dir / "receipt.json")
        require(isinstance(observed_summary, dict) and isinstance(observed_receipt, dict),
                f"invalid JSON object: {channel_id}")
        expected_summary, expected_scan = derive_channel_summary(
            channel_id, diagnostics[channel_id], modes[channel_id])
        require(canonical(observed_summary) == canonical(expected_summary),
                f"summary recomputation mismatch: {channel_id}")
        require(observed_receipt["schema_version"] == SCHEMA and
                observed_receipt["channel_id"] == channel_id and
                observed_receipt["array_index"] == index,
                f"receipt identity mismatch: {channel_id}")
        require(observed_receipt["input_hashes"] == input_hashes,
                f"receipt input hashes mismatch: {channel_id}")
        require(observed_receipt["status"] == expected_summary["threshold_robustness_status"],
                f"receipt status mismatch: {channel_id}")
        git_revisions.add(str(observed_receipt["git_revision"]))
        with (channel_dir / "scan.csv").open("r", encoding="utf-8", newline="") as handle:
            observed_scan = list(csv.DictReader(handle))
        require(len(observed_scan) == len(THRESHOLDS), f"scan length mismatch: {channel_id}")
        for observed, expected in zip(observed_scan, expected_scan):
            require(observed["schema_version"] == expected["schema_version"] and
                    observed["model_id"] == expected["model_id"] and
                    int(observed["nm"]) == expected["nm"] and
                    observed["channel_id"] == expected["channel_id"] and
                    float(observed["threshold"]) == expected["threshold"] and
                    int(observed["primary_mode_count"]) == expected["primary_mode_count"] and
                    int(observed["delta_count_from_t0p25"]) == expected["delta_count_from_t0p25"] and
                    observed["same_as_t0p25"].lower() == str(expected["same_as_t0p25"]).lower(),
                    f"scan recomputation mismatch: {channel_id}")
        summary_rows.append(expected_summary)
        scan_rows.extend(expected_scan)
    require(len(git_revisions) == 1 and next(iter(git_revisions)), "mixed or empty git revisions")

    final = output_root / "merged"
    require(not final.exists(), f"refusing to overwrite merged result: {final}")
    temporary = output_root / f".merged.tmp.{os.getpid()}"
    if temporary.exists():
        shutil.rmtree(temporary)
    temporary.mkdir(mode=0o700)
    try:
        summary_fields = list(summary_rows[0])
        with (temporary / "channel_threshold_summary.csv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=summary_fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(summary_rows)
        scan_fields = list(scan_rows[0])
        with (temporary / "threshold_scan.csv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=scan_fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(scan_rows)
        pass_count = sum(row["threshold_robustness_status"] == "PASS" for row in summary_rows)
        warn_count = sum(row["threshold_robustness_status"] == "WARN" for row in summary_rows)
        usage_after = resource.getrusage(resource.RUSAGE_SELF) if resource is not None else None
        wall_seconds = time.perf_counter() - started
        cpu_seconds = (time.process_time() - cpu_before if usage_after is None else
                       (usage_after.ru_utime + usage_after.ru_stime) -
                       (usage_before.ru_utime + usage_before.ru_stime))
        allocated_cpus = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
        merged_summary = {
            "schema_version": SCHEMA,
            "status": "PASS" if warn_count == 0 else "PASS_WITH_WARNINGS",
            "model_id": summary_rows[0]["model_id"],
            "nm": summary_rows[0]["nm"],
            "channel_count": len(summary_rows),
            "pass_count": pass_count,
            "warn_count": warn_count,
            "fail_count": 0,
            "heavy_ed_required": False,
            "git_revision": next(iter(git_revisions)),
            "input_hashes": input_hashes,
            "scope": list(CHANNEL_IDS),
            "wall_seconds": wall_seconds,
            "cpu_seconds": cpu_seconds,
            "allocation_cpu_utilization_percent": (
                100.0 * cpu_seconds / (wall_seconds * allocated_cpus) if wall_seconds > 0 else 0.0),
            "process_peak_rss_kib": 0 if usage_after is None else usage_after.ru_maxrss,
        }
        merged_summary.update(cgroup_metrics())
        (temporary / "merge_summary.json").write_text(
            json.dumps(merged_summary, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8")
        (temporary / "SUCCESS").write_text(f"{merged_summary['status']}\n", encoding="utf-8")
        artifacts = []
        for name in ("channel_threshold_summary.csv", "threshold_scan.csv", "merge_summary.json", "SUCCESS"):
            path = temporary / name
            artifacts.append({"path": name, "bytes": path.stat().st_size, "sha256": sha256_file(path)})
        channel_manifests = [{
            "channel_id": channel_id,
            "sha256": sha256_file(channels_root / channel_id / "artifact_manifest.json"),
        } for channel_id in CHANNEL_IDS]
        (temporary / "artifact_manifest.json").write_text(json.dumps({
            "schema_version": SCHEMA,
            "artifacts": artifacts,
            "channel_manifests": channel_manifests,
        }, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        os.replace(temporary, final)
        (output_root / "SUCCESS").write_text(f"{merged_summary['status']}\n", encoding="utf-8")
    except BaseException:
        shutil.rmtree(temporary, ignore_errors=True)
        raise
    return final


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline-root", required=True, type=Path)
    parser.add_argument("--output-root", required=True, type=Path)
    args = parser.parse_args()
    result = merge(args.baseline_root, args.output_root)
    print(json.dumps({"status": "MERGE_VALIDATED", "path": str(result)}, sort_keys=True))


if __name__ == "__main__":
    main()
