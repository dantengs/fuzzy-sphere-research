#!/usr/bin/env python3
"""Create the v2 source allowlist after the compute-node depot fix."""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

from build_dqcp_full_kk_deployment_manifest_20260905_v1 import FILES as V1_FILES


V2_FILES = (
    "dqcp_analysis/build_dqcp_full_kk_deployment_manifest_20260905_v2.py",
    "dqcp_analysis/clusterseu_20260905_submit_dqcp_full_kk_v2.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_common_v2.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_n6_v2.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_n7_v2.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_n8_v2.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_n9_v2.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_n10_light_v2.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_n10_heavy_pilot_v2.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_merge_v2.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_validate_merge_v2.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_kk_postprocess_v2.slurm.sh",
)
FILES = V1_FILES + V2_FILES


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
