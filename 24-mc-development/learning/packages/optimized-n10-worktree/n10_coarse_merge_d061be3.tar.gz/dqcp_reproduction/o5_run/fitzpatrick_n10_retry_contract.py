#!/usr/bin/env python3
"""Immutable identity and replacement-authority checks for the N=10 fine 00p retry.

The old job 1002 directory is evidence, not a cache source.  A retry can only
replace it through a create-only authority record; callers never mutate or
rename the failed directory.
"""
import hashlib
import json
import re
from pathlib import Path

from fitzpatrick_n10_cohort_contract import canonical, create_complete_json, digest

SHARED = "/scratch/researcher/fuzzy_sphere_o5_paper_scale_20260829"
RUN_PARENT = f"{SHARED}/results/fitzpatrick_continuation_20260904"
FAILED_ROOT_NAME = "n10fine_f7e1013_b5d7c7f49b076610_00p"
FAILED_ROOT = f"{RUN_PARENT}/{FAILED_ROOT_NAME}"
FAILED_JOB = "1002"
PARAMS_TEXT = ("nms=10\nu1=0.197\nh1=-0.0985\nnstates=64\n"
               "target_nstates=64\nanchor_nstates=128\nscale=current\n"
               "scalar_delta_max=4.2\neig_tol=1e-8\nncv=0\nnum_th=48\n"
               "stage=sectors\nsector_select=00p\n"
               "cache_mode=cold_unique_writer\n")
PARAMS_SHA256 = hashlib.sha256(PARAMS_TEXT.encode("ascii")).hexdigest()
LOGICAL = {"cohort": "fine", "sector": "00p", "nm": 10,
           "sector_nstates": 64}
FORENSIC_FILES = ("deployment_verification.log", "exit.meta", "launch.meta",
                  "julia_runtime_preflight.log", "sector.log", "source_verification.log")
FORENSIC_SHA256 = {
    "deployment_verification.log": "37184fc4c6b9e3025390f911c11929cb77690f9109c07e8d3dac5a95cc8332f7",
    "exit.meta": "9ba26edf67d5f514c6d8a5daaafc8a2b14a446b0f25683c76c007039849c2e05",
    "julia_runtime_preflight.log": "3eb3047f17ee673839bd3a1d78970c2c6d98ee78b029377ad66538b7c5a9e790",
    "launch.meta": "70014502f2720db90e5aaef90e25414a8789e758e72f9f3c7d67ef6fb9dac631",
    "sector.log": "7730ebbaf46f6f6dfe2db70a627d277d56c51f2cac9971730e4693beab19d70c",
    "source_verification.log": "8f6510f87b47f937d1579ac0ce0d3e46db676346567ed0d199cc3b132303c0c5",
}
# These are intentionally supplied as a reviewed immutable map at deployment
# creation, rather than accepting a fresh scan as authority.  A missing map is
# a fail-closed release block; no code path can turn a changed old root into a
# valid cache source.


def _regular(path):
    path = Path(path)
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"missing or linked forensic evidence: {path.name}")
    return path


def forensic_inventory(root, expected=None):
    root = Path(root)
    if root.is_symlink() or not root.is_dir() or root.name != FAILED_ROOT_NAME:
        raise ValueError("old failed root identity mismatch")
    children = list(root.iterdir())
    if (len(children) != len(FORENSIC_FILES) or any(p.name not in FORENSIC_FILES
            or p.is_symlink() or not p.is_file() for p in children)):
        raise ValueError("old failed root is not the exact six-file forensic inventory")
    expected = FORENSIC_SHA256 if expected is None else expected
    actual = {name: digest(_regular(root / name)) for name in FORENSIC_FILES}
    if expected is not None and actual != expected:
        raise ValueError("old failed root forensic SHA256 drift")
    return actual


def validate_node_preflight(record):
    """Parse one-line scontrol node output and require the audited node shape."""
    fields = {}
    for token in record.split():
        if "=" in token:
            key, value = token.split("=", 1)
            fields[key] = value
    partitions = fields.get("Partitions", "").split(",")
    if (fields.get("NodeName") != "xeon8488c-1536-0"
            or fields.get("RealMemory") != "1547300"
            or "7day" not in partitions
            or not fields.get("State")):
        raise ValueError("retry node preflight identity/capacity/partition mismatch")
    if any(flag in fields["State"] for flag in
           ("DOWN", "DRAIN", "FAIL", "MAINT", "RESERVED")):
        raise ValueError("retry node is unavailable")
    return {"node_preflight_passed": True, "node": fields["NodeName"],
            "real_memory_mib": 1547300, "partitions": partitions,
            "state": fields["State"]}


def validate_forensic_receipt(path, failed_root):
    """Validate the create-only receipt that freezes the six-file audit."""
    path = _regular(path)
    marker = _regular(Path(str(path) + ".complete.sha256"))
    if marker.read_text(encoding="ascii").strip() != digest(path):
        raise ValueError("old-root forensic receipt marker mismatch")
    payload = json.loads(path.read_text(encoding="utf-8"))
    expected = {
        "schema": 1,
        "kind": "n10-fine00p-old-root-forensic",
        "old_root": str(Path(failed_root)),
        "files": FORENSIC_SHA256,
    }
    if payload != expected:
        raise ValueError("old-root forensic receipt payload mismatch")
    forensic_inventory(failed_root)
    return digest(path)


def authority_payload(*, failed_root, replacement_root, replacement_job, snapshot,
                      deployment, control, params_sha256, operations_sha256,
                      effective_scontrol_sha256, forensic_sha256):
    """Build the narrow authority schema.  It is intentionally fine:00p only."""
    for value, label in ((replacement_job, "replacement job"),):
        if not str(value).isdigit():
            raise ValueError(f"invalid {label}")
    failed_root, replacement_root = Path(failed_root), Path(replacement_root)
    if (failed_root.name != FAILED_ROOT_NAME or replacement_root == failed_root
            or not re.fullmatch(r"n10fine_f7e1013_retry_[0-9a-f]{16}_00p",
                                replacement_root.name)):
        raise ValueError("replacement authority root identity mismatch")
    if failed_root.as_posix().startswith("/nfs/") and str(failed_root) != FAILED_ROOT:
        raise ValueError("replacement authority old root is not the production failure root")
    snapshot = Path(snapshot).resolve(strict=True)
    deployment = Path(deployment).resolve(strict=True)
    control = Path(control).resolve(strict=True)
    forensic_receipt = control / "old_forensic_inventory.json"
    if forensic_sha256 != validate_forensic_receipt(forensic_receipt, failed_root):
        raise ValueError("old-root forensic receipt digest drift")
    if params_sha256 != PARAMS_SHA256:
        raise ValueError("retry numerical parameter digest mismatch")
    if operations_sha256 != digest(deployment / "operations.sha256"):
        raise ValueError("retry deployment operations digest mismatch")
    if effective_scontrol_sha256 != digest(control / "effective_held.scontrol"):
        raise ValueError("retry held scontrol digest mismatch")
    return {
        "schema": 1, "kind": "n10-fine00p-replacement-authority",
        "logical": LOGICAL, "supersedes": {
            "job_id": FAILED_JOB, "root": str(failed_root),
            "forensic_receipt": str(forensic_receipt),
            "forensic_receipt_sha256": forensic_sha256,
        }, "replacement": {"job_id": str(replacement_job), "root": str(replacement_root)},
        "snapshot": {"path": str(snapshot), "commit": (snapshot / "COMMIT").read_text().strip(), "manifest_sha256": digest(snapshot / "snapshot.sha256")},
        "deployment": {"path": str(deployment), "operations_sha256": operations_sha256},
        "control": str(control),
        "runtime": {"julia_version": "1.11.7", "fuzzified_version": "1.3.0",
                    "optimization_shim": "forbidden"},
        "numerics": {"params_sha256": params_sha256, "cold_start": True,
                     "cache_reuse": "forbidden", "u1": "0.197",
                     "h1": "-0.0985", "source_nstates": 64,
                     "target_nstates": 64, "anchor_nstates": 128,
                     "scale": "current", "scalar_delta_max": "4.2",
                     "eig_tol": "1e-8", "ncv": 0, "num_th": 48,
                     "stage": "sectors", "sector_select": "00p",
                     "cache_mode": "cold_unique_writer"},
        "slurm": {"effective_scontrol_sha256": effective_scontrol_sha256,
                  "operations_sha256": operations_sha256, "memory": "768G", "time": "7-00:00:00", "no_requeue": True,
                  "partition": "7day", "node": "xeon8488c-1536-0",
                  "nodes": 1, "ntasks": 1, "cpus_per_task": 48,
                  "threads_per_core": 1, "exclusive": True, "nice": 1000,
                  "dependency": None, "array": False},
        "physical_accepted": False,
    }


def create_authority(path, payload):
    if payload.get("logical") != LOGICAL or payload.get("supersedes", {}).get("job_id") != FAILED_JOB:
        raise ValueError("authority must supersede only fine:00p job 1002")
    create_complete_json(path, payload)
    return digest(path)


def validate_authority(path, *, root, job_id, snapshot, deployment=None, control=None):
    path = _regular(path)
    marker = Path(str(path) + ".complete.sha256")
    if marker.is_symlink() or not marker.is_file() or marker.read_text().strip() != digest(path):
        raise ValueError("replacement authority completion marker mismatch")
    payload = json.loads(path.read_text(encoding="utf-8"))
    snapshot_path = Path(snapshot).resolve(strict=True)
    supersedes = payload.get("supersedes", {})
    superseded_root = Path(supersedes.get("root", ""))
    replacement_root = Path(root)
    if (payload.get("schema") != 1 or payload.get("kind") != "n10-fine00p-replacement-authority"
            or payload.get("logical") != LOGICAL
            or supersedes.get("job_id") != FAILED_JOB
            or supersedes.get("root", "").endswith(FAILED_ROOT_NAME) is False
            or payload.get("replacement", {}).get("root") != str(Path(root))
            or payload.get("replacement", {}).get("job_id") != str(job_id)
            or payload.get("snapshot", {}).get("path") != str(snapshot_path)):
        raise ValueError("replacement authority identity mismatch")
    if (superseded_root.as_posix().startswith("/nfs/")
            and str(superseded_root) != FAILED_ROOT):
        raise ValueError("replacement authority production old root mismatch")
    if not re.fullmatch(r"n10fine_f7e1013_retry_[0-9a-f]{16}_00p",
                        replacement_root.name):
        raise ValueError("replacement authority result-root name mismatch")
    if (payload["snapshot"].get("commit") != (snapshot_path / "COMMIT").read_text().strip()
            or payload["snapshot"].get("manifest_sha256") != digest(snapshot_path / "snapshot.sha256")):
        raise ValueError("replacement authority snapshot provenance drift")
    if payload.get("runtime", {}).get("optimization_shim") != "forbidden":
        raise ValueError("replacement authority permits a forbidden shim")
    runtime, numerics, slurm = payload.get("runtime", {}), payload.get("numerics", {}), payload.get("slurm", {})
    if (runtime.get("julia_version") != "1.11.7" or runtime.get("fuzzified_version") != "1.3.0"
            or numerics.get("cold_start") is not True or numerics.get("cache_reuse") != "forbidden"
            or numerics.get("params_sha256") != PARAMS_SHA256
            or numerics.get("u1") != "0.197" or numerics.get("h1") != "-0.0985"
            or numerics.get("source_nstates") != 64
            or numerics.get("target_nstates") != 64
            or numerics.get("anchor_nstates") != 128
            or numerics.get("scale") != "current"
            or numerics.get("scalar_delta_max") != "4.2"
            or numerics.get("eig_tol") != "1e-8" or numerics.get("ncv") != 0
            or numerics.get("num_th") != 48
            or numerics.get("stage") != "sectors"
            or numerics.get("sector_select") != "00p"
            or numerics.get("cache_mode") != "cold_unique_writer"
            or slurm.get("node") != "xeon8488c-1536-0" or slurm.get("memory") != "768G"
            or slurm.get("cpus_per_task") != 48 or slurm.get("exclusive") is not True
            or slurm.get("nice") != 1000 or slurm.get("time") != "7-00:00:00"
            or slurm.get("no_requeue") is not True or slurm.get("partition") != "7day"
            or slurm.get("nodes") != 1 or slurm.get("ntasks") != 1
            or slurm.get("threads_per_core") != 1 or slurm.get("dependency") is not None
            or slurm.get("array") is not False):
        raise ValueError("replacement authority runtime/numerical/slurm contract mismatch")
    for field, value in (("params_sha256", numerics.get("params_sha256")),
                         ("operations_sha256", slurm.get("operations_sha256")),
                         ("effective_scontrol_sha256", slurm.get("effective_scontrol_sha256"))):
        if not isinstance(value, str) or len(value) != 64 or any(c not in "0123456789abcdef" for c in value):
            raise ValueError(f"replacement authority has invalid {field}")
    payload_deployment = Path(payload.get("deployment", {}).get("path", "")).resolve(strict=True)
    payload_control = Path(payload.get("control", "")).resolve(strict=True)
    if deployment is not None and payload_deployment != Path(deployment).resolve(strict=True):
        raise ValueError("replacement authority deployment mismatch")
    if control is not None and payload_control != Path(control).resolve(strict=True):
        raise ValueError("replacement authority control mismatch")
    operations_digest = digest(payload_deployment / "operations.sha256")
    if (payload.get("deployment", {}).get("operations_sha256") != operations_digest
            or slurm.get("operations_sha256") != operations_digest):
        raise ValueError("replacement authority operations digest drift")
    if digest(payload_control / "effective_held.scontrol") != slurm["effective_scontrol_sha256"]:
        raise ValueError("replacement authority held scontrol digest drift")
    forensic_receipt = payload_control / "old_forensic_inventory.json"
    if (supersedes.get("forensic_receipt") != str(forensic_receipt)
            or supersedes.get("forensic_receipt_sha256")
            != validate_forensic_receipt(forensic_receipt, supersedes["root"])):
        raise ValueError("replacement authority forensic receipt drift")
    if path.parent.resolve(strict=True) != payload_control or path.name != "replacement_authority.json":
        raise ValueError("replacement authority is outside its control root")
    return payload, digest(path)


def main(argv=None):
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--forensic", type=Path)
    parser.add_argument("--forensic-output", type=Path)
    parser.add_argument("--create", action="store_true")
    parser.add_argument("--node-preflight", action="store_true")
    parser.add_argument("values", nargs="*")
    args = parser.parse_args(argv)
    try:
        if args.node_preflight:
            import sys
            if args.values or args.forensic or args.create:
                raise ValueError("node preflight cannot be combined with other modes")
            print(canonical(validate_node_preflight(sys.stdin.read()))); return 0
        if args.forensic:
            payload={"schema": 1, "kind":"n10-fine00p-old-root-forensic", "old_root": str(args.forensic),
                     "files": forensic_inventory(args.forensic)}
            if args.forensic_output: create_complete_json(args.forensic_output, payload)
            print(canonical(payload)); return 0
        if args.create:
            if len(args.values) != 11: raise ValueError("authority create requires eleven values")
            path, old, root, job, snapshot, deployment, control, params, ops, effective, supplied_forensic = args.values
            forensic = validate_forensic_receipt(
                Path(control) / "old_forensic_inventory.json", old)
            if supplied_forensic != forensic:
                raise ValueError("forensic receipt digest drift")
            payload = authority_payload(failed_root=old, replacement_root=root,
                replacement_job=job, snapshot=snapshot, deployment=deployment,
                control=control, params_sha256=params, operations_sha256=ops,
                effective_scontrol_sha256=effective, forensic_sha256=forensic)
            print(create_authority(path, payload)); return 0
        if len(args.values) not in {4, 6}: raise ValueError("authority validation requires path root job snapshot [deployment control]")
        payload, value = validate_authority(args.values[0], root=args.values[1],
            job_id=args.values[2], snapshot=args.values[3],
            deployment=args.values[4] if len(args.values) == 6 else None,
            control=args.values[5] if len(args.values) == 6 else None)
        print(canonical({"authority_sha256": value, "logical": payload["logical"]})); return 0
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(canonical({"passed": False, "error": str(exc)})); return 1


if __name__ == "__main__":
    raise SystemExit(main())
