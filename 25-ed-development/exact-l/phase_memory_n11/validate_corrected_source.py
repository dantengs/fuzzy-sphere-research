#!/usr/bin/env python3
"""Require C′ package to differ from frozen production only in seg_operator.jl."""

import argparse
import hashlib
import json
from pathlib import Path


SEG = "so3lver/core/seg_operator.jl"
COMP = "so3lver/core/comp_operator.jl"
EXPECTED_SEG = "e27ce6de01af5100233b699cad40905ba40b8ab9554f7c72dbb5d5147211cd36"
EXPECTED_COMP = "192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
EXPECTED_MANIFEST = "df350711048eb7b6151a900f2bdcc5a1b2482962b6128b0a67c8a013eac282a4"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tree(root):
    files = {p.relative_to(root).as_posix(): p for p in root.rglob("*.jl")}
    record = "\n".join(f"{name}:{sha(files[name])}" for name in sorted(files))
    return files, hashlib.sha256(record.encode()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("production", type=Path)
    parser.add_argument("corrected", type=Path)
    parser.add_argument("--expected-tree-sha", required=True)
    args = parser.parse_args()
    original, original_sha = tree(args.production / "src")
    candidate, candidate_sha = tree(args.corrected / "src")
    if set(original) != set(candidate):
        raise ValueError("Production/corrected Julia source file sets differ")
    changed = [name for name in sorted(original) if sha(original[name]) != sha(candidate[name])]
    if changed != [SEG]:
        raise ValueError(f"Expected only {SEG} to differ; got {changed}")
    if sha(candidate[SEG]) != EXPECTED_SEG:
        raise ValueError("Corrected segment builder SHA mismatch")
    if sha(candidate[COMP]) != EXPECTED_COMP or sha(original[COMP]) != EXPECTED_COMP:
        raise ValueError("Composite builder is not the production source")
    if candidate_sha != args.expected_tree_sha:
        raise ValueError("Corrected Julia source-tree SHA mismatch")
    for name in ("Project.toml", "Manifest.toml"):
        a, b = args.production / name, args.corrected / name
        if not a.is_file() or not b.is_file() or sha(a) != sha(b):
            raise ValueError(f"{name} differs or is missing")
    if sha(args.corrected / "Manifest.toml") != EXPECTED_MANIFEST:
        raise ValueError("Production Manifest SHA mismatch")
    print(json.dumps({"accepted": True, "changed_source_files": changed,
                      "production_source_tree_sha256": original_sha,
                      "corrected_source_tree_sha256": candidate_sha,
                      "seg_operator_sha256": EXPECTED_SEG,
                      "comp_operator_sha256": EXPECTED_COMP,
                      "manifest_sha256": EXPECTED_MANIFEST}, indent=2))


if __name__ == "__main__":
    main()
