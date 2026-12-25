#!/usr/bin/env python3
"""Fail-closed hard-link merger for one exact Julia-1.11.7 N10 cohort."""
import argparse
import json
import os
from pathlib import Path

import check_fitzpatrick_n10_fine_sector as sector_gate
import check_fitzpatrick_n10_fine00p_retry_resources as retry_resources
import fitzpatrick_n10_retry_contract as retry
import validate_fitzpatrick_n10_fine00p_retry_scontrol as retry_scontrol
from check_fitzpatrick_sector_shard import SECTORS
from fitzpatrick_n10_cohort_contract import (
    COHORT_CUTOFFS, COHORT_STATES, JOB_IDS, JULIA_VERSION, SECTOR_TAGS,
    create_complete_json, digest, require_cohort,
)


def parse_source(value):
    if "=" not in value:
        raise argparse.ArgumentTypeError("source must be TAG=ROOT")
    tag, root = value.split("=", 1)
    if tag not in SECTORS or not root:
        raise argparse.ArgumentTypeError("invalid cohort source")
    return tag, Path(root)


def require_small_complete(path):
    path = Path(path)
    marker = Path(str(path) + ".complete.sha256")
    if path.is_symlink() or marker.is_symlink() or not path.is_file() or not marker.is_file():
        raise ValueError(f"missing or linked immutable artifact: {path.name}")
    value = marker.read_text(encoding="ascii").strip()
    if value != digest(path):
        raise ValueError(f"completion marker mismatch: {path.name}")
    return value


def validate_source(root, cohort, tag, snapshot, replacement_authority=None):
    root = Path(root)
    snapshot = Path(snapshot).resolve(strict=True)
    if root.is_symlink() or not root.is_dir():
        raise ValueError("sector root is missing or linked")
    launch = root / "launch.meta"
    if launch.is_symlink() or not launch.is_file():
        raise ValueError("missing sector launch metadata")
    launch_text = launch.read_text(encoding="utf-8", errors="strict")
    replacement = None
    if replacement_authority is not None:
        if (cohort, tag) != ("fine", "00p"):
            raise ValueError("replacement authority is valid only for fine:00p")
        launch_job = dict(line.split("=", 1) for line in launch_text.splitlines() if "=" in line).get("job_id")
        replacement, authority_digest = retry.validate_authority(replacement_authority,
            root=root, job_id=launch_job, snapshot=snapshot)
        required_job = f"job_id={launch_job}"
    else:
        required_job = f"job_id={JOB_IDS[cohort][tag]}"
    required_launch = (
        required_job, f"cohort={cohort}", f"sector={tag}",
        f"snapshot={snapshot}",
        "julia_version=julia version 1.11.7",
        f"source_nstates={COHORT_CUTOFFS[cohort]['source']}",
        f"target_nstates={COHORT_CUTOFFS[cohort]['target']}",
        f"anchor_nstates={COHORT_CUTOFFS[cohort]['anchor']}",
        f"sector_nstates={COHORT_STATES[cohort][tag]}",
    )
    if replacement is not None:
        required_launch += (
            f"deployment={replacement['deployment']['path']}",
            f"control={replacement['control']}",
            f"authority_sha256={authority_digest}",
            f"deployment_operations_sha256={replacement['deployment']['operations_sha256']}",
            f"effective_scontrol_sha256={replacement['slurm']['effective_scontrol_sha256']}",
            f"numerical_params_sha256={replacement['numerics']['params_sha256']}",
            "optimization_shim=forbidden",
        )
    if any(item not in launch_text.splitlines() for item in required_launch):
        raise ValueError("sector launch metadata identity mismatch")
    if replacement is not None:
        runtime_scontrol = root / "effective_job.scontrol"
        runtime_gate = root / "runtime_scontrol_gate.log"
        if (runtime_scontrol.is_symlink() or runtime_gate.is_symlink()
                or not runtime_scontrol.is_file() or not runtime_gate.is_file()):
            raise ValueError("replacement runtime Slurm evidence is missing or linked")
        retry_scontrol.check(
            runtime_scontrol.read_text(encoding="utf-8"), released=True,
            snapshot=snapshot, deployment=replacement["deployment"]["path"],
            control=replacement["control"], root=root)
        if runtime_gate.read_text(encoding="utf-8").strip() != "effective_scontrol_passed=true":
            raise ValueError("replacement runtime Slurm gate did not pass")
        runtime_launch = (
            f"runtime_scontrol_sha256={digest(runtime_scontrol)}",
            f"runtime_scontrol_gate_sha256={digest(runtime_gate)}",
        )
        if any(item not in launch_text.splitlines() for item in runtime_launch):
            raise ValueError("replacement runtime Slurm digest mismatch")
    gate_path = root / f"{cohort}_sector_gate.json"
    gate_digest = require_small_complete(gate_path)
    gate = json.loads(gate_path.read_text(encoding="utf-8"))
    checked = sector_gate.shard.check(
        root, tag, snapshot, "sector/sector_receipts.csv", "sector.log",
        require_cold=True, states=COHORT_STATES[cohort][tag],
        julia_version=JULIA_VERSION,
    )
    expected_gate = dict(checked)
    expected_gate.update(
        cohort=cohort,
        scope=f"fixed-coupling N10 {cohort}-sector integrity gate only",
    )
    if gate != expected_gate:
        raise ValueError("stored sector gate does not match full recomputed payload")
    exit_meta = root / "exit.meta"
    if exit_meta.is_symlink() or not exit_meta.is_file():
        raise ValueError("missing terminal sector exit metadata")
    exit_fields = dict(
        line.split("=", 1) for line in exit_meta.read_text(encoding="utf-8").splitlines()
        if "=" in line
    )
    if (exit_fields.get("exit_code") != "0"
            or exit_fields.get("last_phase") != f"n10-{cohort}-sector-{tag}-completed"
            or exit_fields.get("physical_accepted") != "false"
            or not exit_fields.get("finished_utc")):
        raise ValueError("sector terminal exit metadata mismatch")
    if replacement is not None:
        resource = retry_resources.check(root)
        if not resource.get("resource_gate_passed"):
            raise ValueError("replacement retry resource gate is not accepted")
        resource_path = root / "retry_resource_gate.json"
        resource_digest = require_small_complete(resource_path)
        if json.loads(resource_path.read_text(encoding="utf-8")) != resource:
            raise ValueError("stored retry resource gate does not match recomputed payload")
    checked = expected_gate
    checked.update({
        "cohort": cohort, "gate_sha256": gate_digest,
        "launch_meta_sha256": digest(launch),
        "exit_meta_sha256": digest(exit_meta),
    })
    if replacement is not None:
        checked["replacement_authority_sha256"] = authority_digest
        checked["retry_resource_gate"] = resource
        checked["retry_resource_gate_sha256"] = resource_digest
    return checked


def merge(destination, snapshot, cohort, source_items, replacement_authority=None):
    destination, snapshot = Path(destination), Path(snapshot)
    require_cohort(cohort)
    sources = dict(source_items)
    if len(source_items) != 7 or set(sources) != set(SECTOR_TAGS):
        raise ValueError("merge requires each exact-seven sector once")
    if destination.exists() or destination.is_symlink():
        raise ValueError("merged cache destination already exists")
    parent = destination.parent.resolve(strict=True)
    validated = {}
    for tag in SECTOR_TAGS:
        validated[tag] = validate_source(sources[tag], cohort, tag, snapshot,
                                         replacement_authority if tag == "00p" else None)
        if Path(validated[tag]["cache_data"]).stat().st_dev != parent.stat().st_dev:
            raise ValueError("hard-link merge requires every source on destination filesystem")
    # mkdir is the final create-only reservation.  Unlike rename(2), it cannot
    # replace an empty directory that appeared after the initial preflight.
    os.mkdir(destination)
    try:
        for tag in SECTOR_TAGS:
            result = validated[tag]
            data, marker = Path(result["cache_data"]), Path(result["cache_marker"])
            linked_data, linked_marker = destination / data.name, destination / marker.name
            os.link(data, linked_data)
            os.link(marker, linked_marker)
            if (linked_data.stat().st_ino != data.stat().st_ino
                    or linked_marker.stat().st_ino != marker.stat().st_ino):
                raise ValueError("hard-link inode invariant failed")
        if (len(list(destination.glob("*.fitzec"))) != 7
                or len(list(destination.glob("*.fitzec.complete.sha256"))) != 7):
            raise ValueError("merged cache does not contain exact-seven pairs")
        payload = {
            "schema": 2, "merge_passed": True, "nm": 10, "cohort": cohort,
            "cutoff": COHORT_CUTOFFS[cohort], "state_map": COHORT_STATES[cohort],
            "julia_version": JULIA_VERSION, "snapshot": str(snapshot.resolve()),
            "merge": "validated same-filesystem hard links; exact-seven only",
            "physical_accepted": False, "sectors": validated,
        }
        # The manifest completion marker is the acceptance boundary; a failed
        # job can leave an investigable unmarked directory, never an overwrite.
        create_complete_json(destination / "merge_manifest.json", payload)
    except Exception:
        # Keep an unmarked, unique incomplete directory for post-mortem only.
        raise
    return payload


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("destination", type=Path)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("cohort", choices=sorted(COHORT_STATES))
    parser.add_argument("--source", action="append", type=parse_source, required=True)
    parser.add_argument("--replacement-authority", type=Path)
    args = parser.parse_args(argv)
    try:
        result = merge(args.destination, args.snapshot, args.cohort, args.source,
                       args.replacement_authority)
        print(json.dumps(result, sort_keys=True))
        return 0
    except (OSError, ValueError, KeyError, json.JSONDecodeError) as exc:
        print(json.dumps({"merge_passed": False, "physical_accepted": False,
                          "error": str(exc)}, sort_keys=True))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
