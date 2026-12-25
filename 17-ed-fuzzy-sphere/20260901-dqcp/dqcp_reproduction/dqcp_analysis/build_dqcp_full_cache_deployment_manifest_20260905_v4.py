#!/usr/bin/env python3
"""Create the immutable Stage-A v4 deployment allowlist."""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

from build_dqcp_full_kk_deployment_manifest_20260905_v3 import FILES as V3_FILES

FILES = V3_FILES + (
    "dqcp_analysis/build_dqcp_cache_seed_index_20260905_v4.py",
    "dqcp_analysis/dqcp_full_spectrum_cache_seed_n6_20260905_v4.csv",
    "dqcp_analysis/validate_dqcp_full_spectrum_cache_shard_20260905_v4.py",
    "dqcp_analysis/validate_dqcp_full_spectrum_cache_shard_20260905_v4.jl",
    "dqcp_analysis/merge_dqcp_full_spectrum_cache_atlas_20260905_v4.py",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_cache_common_v4.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_cache_n6_v4.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_cache_n7_v4.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_cache_n8_v4.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_cache_merge_v4.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_submit_dqcp_full_cache_v4.sh",
    "dqcp_analysis/build_dqcp_full_cache_deployment_manifest_20260905_v4.py",
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        raise ValueError("refuse overwrite")
    lines = []
    for relative in FILES:
        path = args.project_dir / relative
        if not path.is_file() or path.is_symlink():
            raise ValueError(f"invalid source {path}")
        lines.append(f"{sha256(path)}  {relative}\n")
    args.out.write_text("".join(lines), encoding="ascii")
    print(f"status=PASS files={len(lines)}")


if __name__ == "__main__":
    main()
