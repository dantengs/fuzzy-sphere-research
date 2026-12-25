#!/usr/bin/env python3
"""Create the v3 allowlist for orthonormalized eigensolver caches."""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

from build_dqcp_full_kk_deployment_manifest_20260905_v2 import FILES as V2_FILES


FILES = V2_FILES + (
    "dqcp_analysis/build_dqcp_full_kk_deployment_manifest_20260905_v3.py",
    "dqcp_analysis/test_dqcp_full_spectrum_kk_contract_20260905_v1.jl",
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
