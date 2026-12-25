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
PRIOR_FAILED_JOB_IDS = ("1095", "1166")
PRIOR_FAILED_ATTEMPTS = {
    "1095": {
        "root": f"{RUN_PARENT}/n10fine_f7e1013_retry_e2ec702e9ce127ad_00p",
        "control": f"{RUN_PARENT}/n10retry_fine00p_f7e1013_e2ec702e9ce127ad_control",
        "failure_phase": "source-verification",
        "failure_classification": "srun-command-environment",
        "exit_code": 2,
        "numerical_stage_started": False,
        "root_files": {
            "authority_verification.log": "8f8781ff05e69958394dc8666d160495dd6b617cc63aaaca5e5c72699087e40b",
            "cgroup_after.meta": "107e1025acea380fb73b4b5301e0b059d2efca48f2f57a81f17802ae447a7bfa",
            "deployment_verification.log": "b507ec89dc09fd845ccfb1393a6436b637104c070faece9f83383fd4e9a7b3bc",
            "exit.meta": "0c4757e32213f20ae19dc5b0982e4c6bbdb1208dc151132f577a536d8c89948a",
            "source_verification.log": "8f6510f87b47f937d1579ac0ce0d3e46db676346567ed0d199cc3b132303c0c5",
        },
        "control_files": {
            "effective_held.gate": "0724d44377cec59dfd1160ce2d6c609f95f749557192c7a7094484b27a05b7d4",
            "effective_held.scontrol": "9b685f3ac04490942180b1407e2d83633e89f6af047e73ae5e700d37123674b4",
            "effective_released.gate": "0724d44377cec59dfd1160ce2d6c609f95f749557192c7a7094484b27a05b7d4",
            "effective_released.scontrol": "0bfa870e90020dcc18b48500b5d4de9f26b2c608e0c78c8a1900fef52c010dd0",
            "jobs.tsv": "19806e48e5372c42af9f0fcc206cf6d397ad09fb47a0f2b9b1556959817eb9a2",
            "node_preflight.scontrol": "fcf59006cd123f4f2b621ebf3635cc84f27e5e7b6a7f68fa5428c1567cb46be6",
            "old_forensic_inventory.json": "a66a9e031a59a0d8af601c6c562694468535215cb8e5141e59b5679e8c422461",
            "old_forensic_inventory.json.complete.sha256": "66e12b6c0dc4691eb654e90d747620822fae2823d0ecf06c5d443a749fa5f76e",
            "old_forensic_inventory.log": "a66a9e031a59a0d8af601c6c562694468535215cb8e5141e59b5679e8c422461",
            "partition_preflight.scontrol": "c0f04a5a4d8458a4679015af763485f24e79607fdc8b29e2c204efdf19e5caa5",
            "pre_release.sha256": "65a12aeead3f2a8985165f6b7ed37e851fea0ee3c79cf49d128321383120ca3f",
            "slurm_1095.err": "cf43f6a72760c2f37fa8d58a63b961a97ab3bcb61e787580f88d489de4e15110",
            "slurm_1095.out": "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
            "replacement_authority.json": "c815c47c16683279755c022c5ea8062436ca1af0f9f116886f35c0b4aea62ab4",
            "replacement_authority.json.complete.sha256": "80a5918abc69a5d81132c362e9c78c4635bd2cc3e2f03e18ab9bd41d0019c5e5",
            "release_receipt.sha256": "88c6401c8e3468eb86a6147f00516b697eb1ccfc7e4c4440a242013a90f6cf80",
            "submit_exit.meta": "28a451a801932698477974aa8e7d372d61cf98ce981af33ae8bbd8a598382695",
            "scheduler_test_only.log": "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
        },
    },
    "1166": {
        "root": f"{RUN_PARENT}/n10fine_f7e1013_retry_39c9721e9d4f0c1e_00p",
        "control": f"{RUN_PARENT}/n10retry_fine00p_f7e1013_39c9721e9d4f0c1e_control",
        "failure_phase": "runtime-preflight",
        "failure_classification": "srun-export-environment",
        "exit_code": 1,
        "numerical_stage_started": False,
        "root_files": {
            "authority_verification.log": "b5259b48715b2845c13b116e30b068af44e9b920df3bae1779f571dc6ad767e8",
            "cgroup_after.meta": "86298b0dca4a18049844ed91ae666e963aaf677896cfd616b308876f71e481ef",
            "cgroup_before.meta": "1c4186a1c158d72c7e57593190c053b5629fd49ebf2fcb3455f9fd6d55332a99",
            "deployment_verification.log": "b507ec89dc09fd845ccfb1393a6436b637104c070faece9f83383fd4e9a7b3bc",
            "effective_job.scontrol": "f6c639be110b17c26147f7b1b514be496ebaed9890e844766be8cc689b3a4f74",
            "exit.meta": "765692a9c15bc2bbeb7ab9af4b794f5420ea417a1f805644813433035954a7a3",
            "julia_runtime_preflight.log": "8021fa2a406396ec54b4d6c0be49d1789773ea70bcf449b9180fe860ba28a71d",
            "launch.meta": "f7b93b413233c678631267c12675703814b06c70d1faaa10ff40abd9523e75d6",
            "runtime_scontrol_gate.log": "0724d44377cec59dfd1160ce2d6c609f95f749557192c7a7094484b27a05b7d4",
            "source_verification.log": "8f6510f87b47f937d1579ac0ce0d3e46db676346567ed0d199cc3b132303c0c5",
            "topology_before.log": "df809098b91e8b7d7c18521b69cc407b3e62f68c5f655504a94847f0a3116f03",
        },
        "control_files": {
            "effective_held.gate": "0724d44377cec59dfd1160ce2d6c609f95f749557192c7a7094484b27a05b7d4",
            "effective_held.scontrol": "3290d4c6e275aec7b2e390142e4f6ceb3e04047595a5d7341b19bb175ac86ea1",
            "effective_released.gate": "0724d44377cec59dfd1160ce2d6c609f95f749557192c7a7094484b27a05b7d4",
            "effective_released.scontrol": "be089f0fa26d13d3bd08ae0c21d96cd355e1da528c7d858bba306ae259442572",
            "jobs.tsv": "17d2ce5e67015e0a864ad11658835a996413caf6cd7349f731c1eb4aa62c15c7",
            "node_preflight.scontrol": "6cb684d40e0f50d1781af04509b26b6a57775104e711779f3dd5b3bfbaa26ba9",
            "old_forensic_inventory.json": "a66a9e031a59a0d8af601c6c562694468535215cb8e5141e59b5679e8c422461",
            "old_forensic_inventory.json.complete.sha256": "66e12b6c0dc4691eb654e90d747620822fae2823d0ecf06c5d443a749fa5f76e",
            "old_forensic_inventory.log": "a66a9e031a59a0d8af601c6c562694468535215cb8e5141e59b5679e8c422461",
            "partition_preflight.scontrol": "c0f04a5a4d8458a4679015af763485f24e79607fdc8b29e2c204efdf19e5caa5",
            "pre_release.sha256": "8317c6d029c1f290d249cf328613b4a418fe2899fb6ff08844b491e9144e5656",
            "prior_failed_attempt_1095.json": "4595bcb50a8f2947011512d89e52f88af3c2b05c9692f22106d1085d9d7ce733",
            "prior_failed_attempt_1095.json.complete.sha256": "c89e265d1711b00f347214e736e28fd796ae2b832587a35aaf55ceaaa77aedad",
            "prior_failed_attempt_1095.log": "4595bcb50a8f2947011512d89e52f88af3c2b05c9692f22106d1085d9d7ce733",
            "release_receipt.sha256": "3bad63bcc8c4bbdbec1e781d828fe1fa2329451f0534a13c0249292515253e4a",
            "replacement_authority.json": "6b341abfb38d2f17d1cfae9ae65bff10cb84a0d3381a104c3cf6ea914d91e455",
            "replacement_authority.json.complete.sha256": "ca0781438ed7a1dbcbd4b79bb6aeaef5c8eac56fa92869aafff451584751c814",
            "scheduler_test_only.log": "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
            "slurm_1166.err": "e3ed3690d7ef9ecef91678aba548b9830d9f97cdfc98f7245f7e3c6f0169a73d",
            "slurm_1166.out": "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
            "submit_exit.meta": "28a451a801932698477974aa8e7d372d61cf98ce981af33ae8bbd8a598382695",
        },
    },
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


def _exact_regular_inventory(path, expected, label):
    path = Path(path)
    if path.is_symlink() or not path.is_dir():
        raise ValueError(f"{label} is missing or linked")
    children = list(path.iterdir())
    if (len(children) != len(expected) or any(p.name not in expected or p.is_symlink()
            or not p.is_file() for p in children)):
        raise ValueError(f"{label} is not the exact reviewed regular-file inventory")
    actual = {name: digest(_regular(path / name)) for name in expected}
    if actual != expected:
        raise ValueError(f"{label} SHA256 drift")
    return actual


def prior_failed_attempt_inventory(job_id, root=None, control=None):
    """Freeze one failed retry attempt; it is evidence, never a cache source."""
    job_id = str(job_id)
    if job_id not in PRIOR_FAILED_JOB_IDS or job_id not in PRIOR_FAILED_ATTEMPTS:
        raise ValueError("unknown prior failed attempt")
    spec = PRIOR_FAILED_ATTEMPTS[job_id]
    root = spec["root"] if root is None else root
    control = spec["control"] if control is None else control
    if (str(root).replace("\\", "/") != spec["root"]
            or str(control).replace("\\", "/") != spec["control"]):
        raise ValueError(f"prior failed attempt {job_id} path mismatch")
    return {
        "schema": 1,
        "kind": "n10-fine00p-prior-failed-attempt",
        "job_id": job_id,
        "root": str(root),
        "control": str(control),
        "failure_phase": spec["failure_phase"],
        "failure_classification": spec["failure_classification"],
        "exit_code": spec["exit_code"],
        "numerical_stage_started": spec["numerical_stage_started"],
        "root_files": _exact_regular_inventory(
            root, spec["root_files"], f"prior failed root {job_id}"),
        "control_files": _exact_regular_inventory(
            control, spec["control_files"], f"prior failed control {job_id}"),
        "numerical_cache_reuse": "forbidden",
    }


def validate_prior_failed_attempt_receipt(path, job_id):
    path = _regular(path)
    marker = _regular(Path(str(path) + ".complete.sha256"))
    if marker.read_text(encoding="ascii").strip() != digest(path):
        raise ValueError("prior failed attempt receipt marker mismatch")
    payload = json.loads(path.read_text(encoding="utf-8"))
    if payload != prior_failed_attempt_inventory(job_id):
        raise ValueError("prior failed attempt receipt payload mismatch")
    return digest(path)


def _prior_failed_authority_entry(control, job_id):
    receipt = Path(control) / f"prior_failed_attempt_{job_id}.json"
    receipt_sha256 = validate_prior_failed_attempt_receipt(receipt, job_id)
    payload = json.loads(receipt.read_text(encoding="utf-8"))
    return {
        "job_id": job_id,
        "root": payload["root"],
        "control": payload["control"],
        "failure_phase": payload["failure_phase"],
        "failure_classification": payload["failure_classification"],
        "exit_code": payload["exit_code"],
        "numerical_stage_started": payload["numerical_stage_started"],
        "root_files": payload["root_files"],
        "control_files": payload["control_files"],
        "receipt": str(receipt),
        "receipt_sha256": receipt_sha256,
        "numerical_cache_reuse": "forbidden",
    }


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
    prior_failed_attempts = [
        _prior_failed_authority_entry(control, job_id)
        for job_id in PRIOR_FAILED_JOB_IDS
    ]
    return {
        "schema": 3, "kind": "n10-fine00p-replacement-authority",
        "logical": LOGICAL, "supersedes": {
            "job_id": FAILED_JOB, "root": str(failed_root),
            "forensic_receipt": str(forensic_receipt),
            "forensic_receipt_sha256": forensic_sha256,
        }, "replacement": {"job_id": str(replacement_job), "root": str(replacement_root)},
        "prior_failed_attempts": prior_failed_attempts,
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
    prior_attempts = payload.get("prior_failed_attempts", [])
    if (payload.get("schema") != 3 or payload.get("logical") != LOGICAL
            or payload.get("supersedes", {}).get("job_id") != FAILED_JOB
            or [attempt.get("job_id") for attempt in prior_attempts]
            != list(PRIOR_FAILED_JOB_IDS)
            or any(attempt.get("numerical_cache_reuse") != "forbidden"
                   or attempt.get("numerical_stage_started") is not False
                   for attempt in prior_attempts)):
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
    if (payload.get("schema") != 3 or payload.get("kind") != "n10-fine00p-replacement-authority"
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
    expected_prior_attempts = [
        _prior_failed_authority_entry(payload_control, job_id)
        for job_id in PRIOR_FAILED_JOB_IDS
    ]
    if payload.get("prior_failed_attempts") != expected_prior_attempts:
        raise ValueError("replacement authority prior failed attempts drift")
    if path.parent.resolve(strict=True) != payload_control or path.name != "replacement_authority.json":
        raise ValueError("replacement authority is outside its control root")
    return payload, digest(path)


def main(argv=None):
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--forensic", type=Path)
    parser.add_argument("--forensic-output", type=Path)
    parser.add_argument("--prior-failed-attempt", choices=PRIOR_FAILED_JOB_IDS)
    parser.add_argument("--prior-failed-attempt-output", type=Path)
    parser.add_argument("--create", action="store_true")
    parser.add_argument("--node-preflight", action="store_true")
    parser.add_argument("values", nargs="*")
    args = parser.parse_args(argv)
    try:
        if args.node_preflight:
            import sys
            if (args.values or args.forensic or args.create
                    or args.prior_failed_attempt or args.prior_failed_attempt_output
                    or args.forensic_output):
                raise ValueError("node preflight cannot be combined with other modes")
            print(canonical(validate_node_preflight(sys.stdin.read()))); return 0
        if args.forensic:
            if (args.create or args.prior_failed_attempt
                    or args.prior_failed_attempt_output or args.values):
                raise ValueError("forensic mode cannot be combined with other modes")
            payload={"schema": 1, "kind":"n10-fine00p-old-root-forensic", "old_root": str(args.forensic),
                     "files": forensic_inventory(args.forensic)}
            if args.forensic_output: create_complete_json(args.forensic_output, payload)
            print(canonical(payload)); return 0
        if args.prior_failed_attempt_output or args.prior_failed_attempt:
            if args.forensic or args.create or args.values or args.forensic_output:
                raise ValueError("prior failed attempt receipt mode cannot be combined")
            if not args.prior_failed_attempt_output or not args.prior_failed_attempt:
                raise ValueError("prior failed attempt job and output are both required")
            payload = prior_failed_attempt_inventory(args.prior_failed_attempt)
            create_complete_json(args.prior_failed_attempt_output, payload)
            print(canonical(payload)); return 0
        if args.create:
            if (args.forensic_output or args.prior_failed_attempt
                    or args.prior_failed_attempt_output or args.forensic):
                raise ValueError("authority create cannot be combined with receipt modes")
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
