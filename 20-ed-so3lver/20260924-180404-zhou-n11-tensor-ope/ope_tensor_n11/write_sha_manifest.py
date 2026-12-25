"""Create-only deterministic SHA-256 manifests for N11 tensor receipts."""
from __future__ import annotations

import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parent / "results"


def write_manifest(directory: Path) -> None:
    output = directory / "SHA256SUMS"
    if output.exists():
        raise FileExistsError(output)
    lines = []
    for item in sorted(directory.rglob("*")):
        if item.is_file() and item != output:
            lines.append(
                f"{hashlib.sha256(item.read_bytes()).hexdigest()}  "
                f"{item.relative_to(directory).as_posix()}\n"
            )
    output.write_text("".join(lines), encoding="utf-8", newline="\n")
    print(f"{directory.name}: {len(lines)} files")


if __name__ == "__main__":
    for label in ("integer", "odd_n5", "parity", "complete"):
        directory = ROOT / label
        if directory.is_dir() and not (directory / "SHA256SUMS").exists():
            write_manifest(directory)
