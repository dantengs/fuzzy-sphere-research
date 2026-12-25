"""Create an isolated, checksum-bound Linux release; no network side effects."""
from pathlib import Path
import hashlib
import json
import tarfile
import tomllib
import uuid

HERE = Path(__file__).resolve().parent
REPO = HERE.parent


def main():
    tag = "O5LowLRawOPE_v006_20261006_" + uuid.uuid4().hex[:8]
    out = HERE / "deployment" / tag
    out.mkdir(parents=True)
    remote = "/nfs/work/researcher/" + tag
    files = []
    for version, names in {
        "o5_v0.0.2": ["run_so3lver.jl", "basis_222.jl", "model_222.jl", "prepared_action.jl"],
        "o5_v0.0.4": ["basis_pruned.jl", "threaded_action.jl", "couplings.toml", "coupling_audit.json"],
    }.items():
        files.extend(REPO / version / name for name in names)
    runtime = REPO / "o5_v0.0.2/runtime"
    files.extend(p for p in runtime.rglob("*") if p.is_file() and
                 "__pycache__" not in p.parts and ".git" not in p.parts)
    files.extend(p for p in HERE.iterdir() if p.is_file() and p.suffix in (".jl", ".py", ".json", ".toml", ".md"))
    files.extend((HERE / "configs").glob("*.toml"))
    checks = {}
    with tarfile.open(out / "source.tar.gz", "w:gz") as archive:
        for path in sorted(set(files)):
            relative = "code/" + path.relative_to(REPO).as_posix()
            archive.add(path, arcname=relative, recursive=False)
            checks[relative] = hashlib.sha256(path.read_bytes()).hexdigest()
    (out / "source.sha256").write_text("".join(f"{sha}  {name}\n" for name, sha in checks.items()), encoding="utf-8", newline="\n")
    # Pure package source caches are platform-independent. JLL binary artifacts
    # must still be present/downloaded for Linux; never ship Windows DLL caches.
    dependencies = tomllib.loads((runtime / "Manifest.toml").read_text())["deps"]
    with tarfile.open(out / "packages.tar.gz", "w:gz") as archive:
        for name, entries in dependencies.items():
            if "git-tree-sha1" not in entries[0]:
                continue
            path = REPO / ".julia-depot/packages" / name
            if not path.is_dir():
                raise FileNotFoundError(f"pinned local package cache missing: {name}")
            archive.add(path, arcname="packages/" + name)
    julia = "/cluster/releases/current/software/julia/1.11.7/bin/julia"
    python = "/cluster/releases/current/software/python/3.13.15/bin/python3"
    for n, threads, mem, guard, limit, constraint in (
        (4, 4, "16G", 12, "01:00:00", "epyc7j13"),
        (10, 64, "300G", 270, "2-00:00:00", "epyc9755"),
    ):
        name = "preflight" if n == 4 else "production"
        script = f'''#!/bin/bash
#SBATCH --job-name=O5v006_N{n}_{tag[-8:]}
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task={threads}
#SBATCH --hint=nomultithread
#SBATCH --constraint={constraint}
#SBATCH --mem={mem}
#SBATCH --time={limit}
#SBATCH --output={remote}/slurm-%j.out
#SBATCH --error={remote}/slurm-%j.err
set -euo pipefail
cd '{remote}'
sha256sum --check --quiet source.sha256
tar -xzf packages.tar.gz -C depot
export JULIA_DEPOT_PATH='{remote}/depot:/nfs/work/researcher/LockedSO5Test_20261002/depot:/nfs/work/researcher/ZhouN12KKOPE_20261002/depot:/nfs/work/researcher/ZhouN12FreezePilot_20261001_retry2/depot:/nfs/work/researcher/Zhou_v0.0.1/depot'
export JULIA_PKG_PRECOMPILE_AUTO=0 OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS={threads} OMP_NUM_THREADS={threads}
export PYTHONUNBUFFERED=1
'''
        if n == 4:
            script += f"'{julia}' --startup-file=no --threads=1 --project=code/o5_v0.0.2/runtime -e 'using Pkg; Pkg.instantiate(;update_registry=false,allow_autoprecomp=false)'\n"
            script += "sha256sum --check --quiet source.sha256\n"
            script += f"srun --cpu-bind=cores '{python}' -m unittest discover -s code/o5_v0.0.6 -p 'test_serial_controller.py' -v\n"
        script += f"srun --cpu-bind=cores '{python}' code/o5_v0.0.6/serial_controller.py --julia '{julia}' --project '{remote}/code/o5_v0.0.2/runtime' --code-root '{remote}/code/o5_v0.0.6' --output '{remote}/results_n{n}' --plan '{remote}/code/o5_v0.0.6/plan_n{n}.json' --threads {threads} --memory-gib {guard} --seconds-per-phase {1800 if n == 4 else 21600} " + ("--require-epyc9755" if n == 10 else "") + "\n"
        if n == 4:
            script += f"'{python}' code/o5_v0.0.6/verify_preflight.py '{remote}/results_n4'\n"
        script += "sha256sum --check --quiet source.sha256\n"
        (out / (name + ".sbatch")).write_text(script, encoding="utf-8", newline="\n")
    launcher = f'''#!/bin/bash
set -euo pipefail
cd '{remote}'
exec 9>submission.lock
flock -n 9 || {{ echo 'another submitter holds this release lock' >&2; exit 2; }}
sha256sum --check --quiet source.sha256
bash -n preflight.sbatch
bash -n production.sbatch
if [[ ! -s preflight.jobid ]]; then
    sbatch --parsable preflight.sbatch > preflight.jobid
fi
preflight=$(cat preflight.jobid)
[[ "$preflight" =~ ^[0-9]+$ ]] || exit 3
if [[ ! -s production.jobid ]]; then
    sbatch --parsable --dependency=afterok:$preflight production.sbatch > production.jobid
fi
production=$(cat production.jobid)
[[ "$production" =~ ^[0-9]+$ ]] || exit 4
echo "PREFLIGHT_JOB_ID=$preflight"
echo "PRODUCTION_JOB_ID=$production"
squeue -j "$preflight,$production" -o '%.18i %.28j %.10T %.30R'
'''
    (out / "submit.sh").write_text(launcher, encoding="utf-8", newline="\n")
    metadata = {"tag": tag, "remote_root": remote, "local_bundle": str(out),
                "files": len(checks), "archive_sha256": hashlib.sha256((out / "source.tar.gz").read_bytes()).hexdigest()}
    (out / "deployment.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    (HERE / "deployment/latest.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(metadata))


if __name__ == "__main__":
    main()
