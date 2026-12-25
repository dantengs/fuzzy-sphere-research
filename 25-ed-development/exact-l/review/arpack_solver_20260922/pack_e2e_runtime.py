"""Complete source-only E2E archive; excludes numerical outputs and Python caches."""
from pathlib import Path
import hashlib
import json
import sys
import tarfile

repo = Path(__file__).resolve().parents[2] / "beta_v0.3.3"
out = Path(__file__).resolve().parent / (sys.argv[1] if len(sys.argv) > 1 else "e2e_runtime_v4.tar.gz")
files = set()
for name in ("packages", "models", "experiments", "scripts"):
    for path in (repo / name).rglob("*"):
        if path.is_file() and path.suffix in {".jl", ".toml"} and not any(x in path.parts for x in ("results", "output", "__pycache__")):
            files.add(path)
for name in ("N10_arpack_target_20260922", "N10_group_theory_20260921", "so5_local_exactl_20260921",
             "so5_exactl_reduction_20260921", "so5_cft_e2e_20260922", "N11_N12_group_theory_20260922"):
    # Only code/config directly in the research directory, never nested output snapshots.
    for path in (repo / "research" / name).iterdir():
        if path.is_file() and (path.suffix in {".jl", ".py", ".sbatch"} or path.name=="README.md"):
            files.add(path)
for name in ("Project.toml", "solver_env/Project.toml", "cluster/measure.py", "VERSION", "RELEASE_NOTES.md", "RELEASE_STATUS.json",
             "research/N11_N12_group_theory_20260922/expected_root_traces.toml",
             "research/N10_group_theory_20260921/local_branching.json",
             "research/N10_group_theory_20260921/sector_contract.json",
             "research/N10_group_theory_20260921/projector_spectrum_audit.json"):
    files.add(repo / name)
required = ("experiments/n8_pipeline.jl", "experiments/n8_reuse.jl", "experiments/raw_helpers.jl",
            "experiments/raw_coordinates.jl", "experiments/dqcp_sector_pipeline.jl",
            "models/O5Vector/src/O5Vector.jl", "models/SO5DQCP/src/SO5DQCP.jl",
            "packages/FuzzySphereCore/src/FuzzySphereCore.jl")
assert all(repo / path in files for path in required)
rows = []
with tarfile.open(out, "w:gz") as tar:
    for path in sorted(files):
        relative = path.relative_to(repo).as_posix()
        tar.add(path, arcname=relative, recursive=False)
        rows.append({"path": relative, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
manifest = out.with_suffix("").with_suffix(".manifest.json")
manifest.write_text(json.dumps({"frozen": False, "scope": "source-only integration-test archive", "files": rows}, indent=2), encoding="utf-8")
print(json.dumps({"archive": str(out), "sha256": hashlib.sha256(out.read_bytes()).hexdigest(), "files": len(rows), "manifest": str(manifest)}))
