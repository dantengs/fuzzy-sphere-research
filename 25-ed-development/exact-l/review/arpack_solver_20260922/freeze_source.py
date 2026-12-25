"""Freeze a tested runtime tree, binding successful evidence by content hash.

Run only after reviewing the evidence; this script does not infer physics from files.
"""
import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

p = argparse.ArgumentParser()
p.add_argument("source", type=Path)
p.add_argument("--acceleration", required=True, type=Path)
p.add_argument("--e2e", required=True, type=Path)
p.add_argument("--n4", required=True, type=Path)
p.add_argument("--freeze", action="store_true")
a = p.parse_args()
root = a.source.resolve()
assert json.loads(a.acceleration.read_text(encoding="utf-8"))["passed"] is True
import tomllib
assert tomllib.loads(a.e2e.read_text(encoding="utf-8"))["status"] == "PASS_SMALL_N_TARGET_ARPACK_E2E"
assert tomllib.loads(a.n4.read_text(encoding="utf-8"))["status"] == "PASS_SMALL_N_FULL_PHYSICAL_ORACLE"

def rec(path):
    return dict(path=str(path), sha256=hashlib.sha256(path.read_bytes()).hexdigest())

suffixes = {".jl", ".py", ".toml", ".json", ".sbatch", ".sh"}
dirs = ["packages", "models", "experiments", "scripts", "cluster", "solver_env",
        "research/N10_group_theory_20260921", "research/so5_local_exactl_20260921",
        "research/so5_exactl_reduction_20260921", "research/N10_arpack_target_20260922",
        "research/so5_cft_e2e_20260922", "research/N11_N12_group_theory_20260922"]
paths = {root / name for name in ("Project.toml", "VERSION", "RELEASE_NOTES.md", "RELEASE_STATUS.json")}
if (root / "Manifest.toml").is_file():
    paths.add(root / "Manifest.toml")
for folder in dirs:
    candidates = (root / folder).glob("*") if folder.startswith("research/") else (root / folder).rglob("*")
    paths.update(x for x in candidates if x.is_file() and x.suffix in suffixes
                 and not any(y in x.parts for y in ("__pycache__", "results", "output"))
                 and not any(y.endswith("_reports") for y in x.parts))
assert all(x.is_file() for x in paths)
files = [dict(path=x.relative_to(root).as_posix(), sha256=rec(x)["sha256"])
         for x in sorted(paths)]
result = dict(version="beta_v0.3.3", frozen=a.freeze,
              created_utc=datetime.now(timezone.utc).isoformat(), files=files,
              evidence={"acceleration": rec(a.acceleration), "N6_E2E": rec(a.e2e), "N4_algebra": rec(a.n4)},
              scope="Source freeze only; full N10 target readiness gates precede CFT submission and final physical acceptance follows computation.")
dest = root / ("FROZEN_SOURCE_MANIFEST.json" if a.freeze else "CANDIDATE_SOURCE_MANIFEST.json")
if dest.exists() and a.freeze:
    raise RuntimeError("Refusing to overwrite an existing immutable release manifest")
dest.write_text(json.dumps(result, indent=2), encoding="utf-8")
print(dest)
