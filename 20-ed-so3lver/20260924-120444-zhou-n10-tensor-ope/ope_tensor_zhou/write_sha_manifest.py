"""Write deterministic SHA-256 manifests for the archived receipts."""
from __future__ import annotations

import hashlib
from pathlib import Path


ROOT = Path(__file__).resolve().parent / "results"


def write_manifest(directory: Path) -> None:
    output = directory / "SHA256SUMS"
    if output.exists():
        raise FileExistsError(output)
    rows = []
    for path in sorted(directory.rglob("*")):
        if path.is_file() and path != output:
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            rows.append(f"{digest}  {path.relative_to(directory).as_posix()}\n")
    output.write_text("".join(rows), encoding="utf-8", newline="\n")
    print(f"{directory.name}: {len(rows)} files; manifest={hashlib.sha256(output.read_bytes()).hexdigest()}")


for label in ("low_n", "n10_pilot"):
    write_manifest(ROOT / label)
