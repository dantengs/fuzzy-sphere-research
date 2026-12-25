"""Check the accepted v0.0.5 physical source; emit a reproducibility receipt."""
import argparse
import hashlib
import json
from pathlib import Path

EXPECTED_TREE = "673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1"
EXPECTED_COMP = "93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600"
EXPECTED_SEG = "a02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6"

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    p = argparse.ArgumentParser()
    p.add_argument("root", type=Path)
    p.add_argument("--output", required=True, type=Path)
    a = p.parse_args()
    pkg = a.root / "FuzzifiED.jl"
    hashes = {f.relative_to(pkg / "src").as_posix(): sha(f)
              for f in (pkg / "src").rglob("*.jl")}
    digest = hashlib.sha256("\n".join(f"{n}:{hashes[n]}" for n in sorted(hashes)).encode()).hexdigest()
    if digest != EXPECTED_TREE:
        raise RuntimeError(f"Stable package mismatch: {digest}")
    if hashes["so3lver/core/comp_operator.jl"] != EXPECTED_COMP or hashes["so3lver/core/seg_operator.jl"] != EXPECTED_SEG:
        raise RuntimeError("Stable physical kernels differ")
    benchmark = a.root / "inputs/stable_benchmark_verification.json"
    release = a.root / "inputs/stable_release_profile.json"
    evidence = json.loads(benchmark.read_text())
    for size in ("N8", "N10"):
        if evidence["benchmark"][size]["accepted"] is not True:
            raise RuntimeError("Upstream stable release was not accepted")
    receipt = dict(status="accepted_stable_v005_source_pinned", source_branch="codex/zhou-v0.0.5",
                   source_commit="8a1b3e3", physical_source_tree_sha256=digest,
                   comp_operator_sha256=EXPECTED_COMP, segment_operator_sha256=EXPECTED_SEG,
                   stable_benchmark_sha256=sha(benchmark), stable_release_profile_sha256=sha(release),
                   project_sha256=sha(pkg / "Project.toml"), manifest_sha256=sha(pkg / "Manifest.toml"),
                   limitation="Upstream performance was measured on Xeon; EPYC stage policies require on-node checks.")
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(receipt, indent=2)+"\n")
    print(json.dumps(receipt))

if __name__ == "__main__":
    main()
