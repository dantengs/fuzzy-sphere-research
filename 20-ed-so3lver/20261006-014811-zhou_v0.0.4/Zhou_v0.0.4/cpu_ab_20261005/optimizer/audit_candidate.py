"""Audit the isolated C-prime candidate against the frozen package, without edits."""
from pathlib import Path
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2] / "n12_kk_ope_20261002" / "vendor" / "FuzzifiED.jl"
CANDIDATE = HERE / "FuzzifiED.jl"
if len(sys.argv) == 3:
    BASE, CANDIDATE = map(Path, sys.argv[1:])

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def tree(root):
    hashes = {p.relative_to(root).as_posix(): sha(p) for p in root.rglob("*.jl")}
    text = "\n".join(f"{name}:{hashes[name]}" for name in sorted(hashes))
    return hashes, hashlib.sha256(text.encode()).hexdigest()

a, ah = tree(BASE / "src")
b, bh = tree(CANDIDATE / "src")
assert a.keys() == b.keys(), "Source file set differs"
changed = [key for key in sorted(a) if a[key] != b[key]]
assert ah == "5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b"
assert changed == ["so3lver/core/seg_operator.jl"], changed
assert b["so3lver/core/seg_operator.jl"] == "e27ce6de01af5100233b699cad40905ba40b8ab9554f7c72dbb5d5147211cd36"
assert b["so3lver/core/comp_operator.jl"] == a["so3lver/core/comp_operator.jl"] == "192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da"
assert sha(BASE / "Project.toml") == sha(CANDIDATE / "Project.toml")
assert sha(HERE / "historical_cprime_seg_operator.jl") == b["so3lver/core/seg_operator.jl"]
receipt = dict(accepted=True, baseline=str(BASE), candidate=str(CANDIDATE),
    baseline_source_sha256=ah, candidate_source_sha256=bh,
    changed_files=changed, baseline_segment_sha256=a[changed[0]],
    candidate_segment_sha256=b[changed[0]],
    composite_sha256=b["so3lver/core/comp_operator.jl"],
    project_sha256=sha(CANDIDATE / "Project.toml"),
    environment_scope="Package source only; test harness separately pins Manifest and dependencies",
    thread_api="BuildSegOperators(...; num_th=n, tile_width=32); no environment control added")
(HERE / "source_audit.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
print(json.dumps(receipt, indent=2))
