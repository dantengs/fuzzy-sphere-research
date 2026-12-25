#!/usr/bin/env python3
"""Fail-closed validator for a target-blind external-OPE Slurm task manifest."""

from __future__ import annotations

import argparse
import hashlib
import re
import sys
import tomllib
from pathlib import Path


REQUIRED = {
    "protocol_id", "model_id", "nm", "source_commit", "cache_bundle",
    "endpoint_sector_pair", "cache_files", "operator_contract_sha256",
    "projection_contract_sha256", "source_tree_sha256", "solver", "result_root", "deployment",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


HEX64 = re.compile(r"^[0-9a-f]{64}$")
GIT_COMMIT = re.compile(r"^[0-9a-f]{40}$")


def validate(path: Path, check_files: bool, expected_result_root: Path) -> dict:
    with path.open("rb") as handle:
        payload = tomllib.load(handle)
    missing = REQUIRED - set(payload)
    if missing:
        raise ValueError("missing manifest keys: " + ", ".join(sorted(missing)))
    if payload["protocol_id"] != "dqcp-vst-blind-comparison/v1":
        raise ValueError("wrong protocol_id")
    if payload["model_id"] != "so5_dqcp_sp4_half_filled":
        raise ValueError("wrong model_id")
    if int(payload["nm"]) not in (6, 7, 8, 9, 10):
        raise ValueError("nm must be in the registered N6--N10 branch")
    if payload["cache_bundle"] not in {"dqcp-full-spectrum-kk/v1", "dqcp-external-ope-mixed-cache/v1"}:
        raise ValueError("wrong cache_bundle schema")
    if not GIT_COMMIT.fullmatch(payload["source_commit"]):
        raise ValueError("source_commit must be a full lowercase 40-hex git revision")
    for key in ("operator_contract_sha256", "projection_contract_sha256", "source_tree_sha256"):
        if not HEX64.fullmatch(payload[key]):
            raise ValueError(f"{key} must be a lowercase SHA256")
    if not isinstance(payload["cache_files"], list) or not payload["cache_files"]:
        raise ValueError("cache_files must be a nonempty list")
    seen = set()
    for entry in payload["cache_files"]:
        if set(entry) != {"path", "sha256", "basis_sha256"}:
            raise ValueError("each cache file must contain exactly path, sha256, basis_sha256")
        if entry["path"] in seen:
            raise ValueError("duplicate cache path")
        seen.add(entry["path"])
        if not HEX64.fullmatch(entry["sha256"]) or not HEX64.fullmatch(entry["basis_sha256"]):
            raise ValueError("cache/basis SHA256 must be lowercase hex")
        if check_files:
            cache = Path(entry["path"])
            if not cache.is_file() or sha256(cache) != entry["sha256"].lower():
                raise ValueError(f"cache hash mismatch: {cache}")
    solver = payload["solver"]
    if set(solver) != {"nstates", "eig_tol", "ncv", "threads"}:
        raise ValueError("solver contract must freeze nstates/eig_tol/ncv/threads")
    if int(solver["nstates"]) < 0 or int(solver["ncv"]) < 0 or int(solver["threads"]) < 1 or float(solver["eig_tol"]) <= 0:
        raise ValueError("invalid solver contract")
    deployment = payload["deployment"]
    if set(deployment) != {"runtime_project_root", "source_root", "project_toml_sha256", "project_manifest_sha256", "kproj_source_sha256"}:
        raise ValueError("deployment contract must bind project root/Project/Manifest/K-projection source")
    if not deployment["runtime_project_root"] or not deployment["source_root"]:
        raise ValueError("deployment roots are empty")
    for key in ("project_toml_sha256", "project_manifest_sha256", "kproj_source_sha256"):
        if not HEX64.fullmatch(deployment[key]):
            raise ValueError(f"deployment {key} must be a lowercase SHA256")
    output = Path(payload["result_root"])
    if output.resolve() != expected_result_root.resolve():
        raise ValueError("--expected-result-root does not equal manifest result_root")
    if output.exists():
        raise ValueError("result_root exists; immutable producer output is create-only")
    return payload


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--check-files", action="store_true")
    parser.add_argument("--expected-result-root", type=Path, required=True)
    try:
        args = parser.parse_args(argv)
        validate(args.manifest, args.check_files, args.expected_result_root)
    except (OSError, ValueError, tomllib.TOMLDecodeError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
