#!/usr/bin/env python3
"""Create the immutable Stage-A v5 recovery deployment allowlist."""
from __future__ import annotations
import argparse
import hashlib
from pathlib import Path
from build_dqcp_full_cache_deployment_manifest_20260905_v4 import FILES as V4_FILES

FILES = V4_FILES + (
    "dqcp_analysis/build_dqcp_full_cache_recovery_index_20260905_v5.py",
    "dqcp_analysis/dqcp_full_spectrum_cache_recovery_n6_20260905_v5.csv",
    "dqcp_analysis/dqcp_full_spectrum_cache_recovery_n7_20260905_v5.csv",
    "dqcp_analysis/dqcp_full_spectrum_cache_recovery_n8_20260905_v5.csv",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_cache_common_v5.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_cache_n6_v5.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_cache_n7_v5.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_cache_n8_v5.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_dqcp_full_cache_merge_v5.slurm.sh",
    "dqcp_analysis/clusterseu_20260905_submit_dqcp_full_cache_v5.sh",
    "dqcp_analysis/build_dqcp_full_cache_deployment_manifest_20260905_v5.py",
)

def sha256(path: Path) -> str:
    digest=hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda:handle.read(1024*1024),b""): digest.update(block)
    return digest.hexdigest()

def main() -> None:
    parser=argparse.ArgumentParser(); parser.add_argument("--project-dir",type=Path,required=True); parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    if args.out.exists(): raise ValueError("refuse overwrite")
    lines=[]
    for relative in FILES:
        path=args.project_dir/relative
        if not path.is_file() or path.is_symlink(): raise ValueError(f"invalid source {path}")
        lines.append(f"{sha256(path)}  {relative}\n")
    args.out.write_text("".join(lines),encoding="ascii")
    print(f"status=PASS files={len(lines)}")

if __name__=="__main__": main()
