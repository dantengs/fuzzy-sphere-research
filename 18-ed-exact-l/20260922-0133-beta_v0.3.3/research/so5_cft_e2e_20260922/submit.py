"""Fail-closed planned DAG; default is dry-run. Parent supplies reviewed gate JSON.

Gate schema is documented in README.md. No baseline directory or job is changed.
"""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

RANKS = {"scalar": 8270, "stress": 38579, "descendant": 23138, "vector": 22242}


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def checked_file(record, root=None):
    path = Path(record["path"])
    if root is not None:
        if path.is_absolute() or ".." in path.parts:
            raise ValueError("Frozen manifest paths must stay inside deployment")
        path = root / path
    if not path.is_file() or digest(path) != record["sha256"]:
        raise ValueError(f"Missing or changed gate artifact: {path}")
    return path


def validate(a):
    gate = json.loads(a.gate.read_text(encoding="utf-8"))
    if gate.get("schema") != 1 or gate.get("N") != 10 or gate.get("coupling") != -0.9437:
        raise ValueError("Wrong gate schema/N/coupling")
    if gate.get("status") != "APPROVED_FOR_CONDITIONAL_E2E_SUBMISSION":
        raise ValueError("Gate has not been approved")
    acceleration = gate["acceleration"]
    if acceleration.get("passed") is not True or acceleration.get("matched_query") is not True:
        raise ValueError("Matched N10 acceleration gate missing")
    checked_file(acceleration["evidence"])
    if "6" not in gate["small_n"]:
        raise ValueError("N6 full-four-sector E2E gate is required")
    for n, entry in gate["small_n"].items():
        if entry.get("passed") is not True:
            raise ValueError(f"N{n} E2E gate failed")
        checked_file(entry["evidence"])
    if gate["n4_algebra"].get("passed") is not True:
        raise ValueError("N4 algebra/physical oracle gate is required")
    checked_file(gate["n4_algebra"]["evidence"])
    if set(gate["four_targets"]) != set(RANKS):
        raise ValueError("All four target builds are required")
    for sector, entry in gate["four_targets"].items():
        if entry.get("passed") is not True or entry.get("rank") != RANKS[sector]:
            raise ValueError(f"Incomplete/wrong target rank: {sector}")
        expected_names = {"reduced.jls", "source_coordinates.jls", "lift_payload.jls", "report.toml"}
        if {Path(x["path"]).name for x in entry["files"]} != expected_names:
            raise ValueError(f"Incomplete target artifact manifest: {sector}")
        for item in entry["files"]:
            p = checked_file(item).resolve()
            if p.parent != (a.targets / sector).resolve():
                raise ValueError("Gate targets differ from submitted targets")
    checked_file(gate["four_target_validation"])
    tower = checked_file(gate["shared_tower"])
    if tower.resolve() != (a.targets / "basis.jls").resolve():
        raise ValueError("Wrong shared Tower")
    checked_file(gate["cold_build_ledger"])
    manifest_path = checked_file(gate["frozen_source_manifest"])
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("frozen") is not True or not manifest.get("files"):
        raise ValueError("Source manifest is not frozen")
    required = {
        "research/so5_cft_e2e_20260922/pipeline.jl",
        "research/so5_cft_e2e_20260922/run_stage.sbatch",
        "research/so5_cft_e2e_20260922/submit.py",
        "research/N10_arpack_target_20260922/pipeline.jl",
        "research/N10_arpack_target_20260922/vector_gram.jl",
        "research/so5_exactl_reduction_20260921/arpack_adapter.jl",
        "experiments/dqcp_sector_pipeline.jl", "experiments/n8_pipeline.jl",
        "experiments/n8_reuse.jl", "experiments/raw_coordinates.jl",
        "experiments/raw_helpers.jl", "Project.toml", "solver_env/Project.toml",
        "cluster/measure.py", "experiments/dqcp_initial_budget.toml",
    }
    for directory in ("packages", "models", "research/N10_group_theory_20260921",
                      "research/so5_local_exactl_20260921", "research/so5_exactl_reduction_20260921",
                      "research/N10_arpack_target_20260922", "research/so5_cft_e2e_20260922"):
        required.update(str(x.relative_to(a.deploy)).replace("\\", "/")
                        for x in (a.deploy / directory).rglob("*.jl"))
    paths = {x["path"].replace("\\", "/") for x in manifest["files"]}
    if not required <= paths:
        raise ValueError(f"Frozen source manifest missing: {sorted(required-paths)}")
    for item in manifest["files"]:
        checked_file(item, a.deploy)
    runtime_root = Path(gate["runtime"]["root"]).resolve()
    runtime_manifest = json.loads(checked_file(gate["runtime"]["manifest"]).read_text(encoding="utf-8"))
    if not (runtime_root / "vendor").is_dir() or not (runtime_root / "depot").is_dir():
        raise ValueError("The tested ARPACK vendor/depot runtime is missing")
    if not runtime_manifest.get("files"):
        raise ValueError("Runtime manifest must bind the tested environment")
    for item in runtime_manifest["files"]:
        checked_file(item, runtime_root)
    if not a.history.is_file():
        raise ValueError("Prediction history missing")
    if a.output.exists():
        raise ValueError("A new versioned output directory is required")
    return gate


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("deploy", type=Path)
    p.add_argument("targets", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--gate", type=Path, required=True)
    p.add_argument("--history", type=Path, required=True)
    p.add_argument("--cpus", type=int, default=32)
    p.add_argument("--analysis-cpus", type=int, default=96)
    p.add_argument("--constraint", default="intel")
    p.add_argument("--analysis-constraint", default="intel")
    p.add_argument("--memory", default="0")
    p.add_argument("--submit", action="store_true")
    a = p.parse_args()
    a.deploy, a.targets, a.output = a.deploy.resolve(), a.targets.resolve(), a.output.resolve()
    if a.cpus < 1 or a.analysis_cpus < 1:
        raise ValueError("Physical core counts must be positive")
    gate = validate(a)
    jobs, planned = {}, []
    receipt = {"schema": 1, "N": 10, "coupling": -0.9437,
        "scope": "selected SO5 targets + ARPACK; all four CFT stage routes; other original C2 irreps omitted",
        "target_directory": str(a.targets), "output": str(a.output), "jobs": jobs,
        "gate_sha256": digest(a.gate), "frozen_source_manifest": gate["frozen_source_manifest"],
        "cold_build_ledger": gate["cold_build_ledger"], "history_sha256": digest(a.history),
        "runtime": gate["runtime"],
        "timing_scope": "This DAG consumes completed targets. Cold total must additionally include the target construction ledger.",
        "commands": planned}
    if a.submit:
        a.output.mkdir(parents=True, exist_ok=False)
        (a.output / "submission_gate.json").write_text(json.dumps(gate, indent=2), encoding="utf-8")

    def submit(stage, predecessors=()):
        cores = a.analysis_cpus if stage == "analysis" else a.cpus
        constraint = a.analysis_constraint if stage == "analysis" else a.constraint
        command = ["sbatch", "--parsable", "--exclusive", "--hint=nomultithread",
                   "--export=ALL,ARPACK_RUNTIME_ROOT=" + str(Path(gate["runtime"]["root"]).resolve()),
                   "--kill-on-invalid-dep=yes", f"--cpus-per-task={cores}", f"--mem={a.memory}",
                   f"--constraint={constraint}", f"--job-name=b033-so5-n10-{stage}",
                   f"--output={a.output}/slurm-{stage}-%j.out"]
        if predecessors:
            command += ["--dependency=afterok:" + ":".join(jobs[s] for s in dict.fromkeys(predecessors))]
        command += [str(a.deploy / "research/so5_cft_e2e_20260922/run_stage.sbatch"),
                    str(a.deploy), str(a.targets), str(a.output), stage, "10", "-0.9437", str(a.history.resolve())]
        job = subprocess.check_output(command, text=True).strip().split(";")[0] if a.submit else f"dry-{len(jobs)+1}"
        jobs[stage] = job
        planned.append({"stage": stage, "predecessors": list(predecessors), "command": command})
        if a.submit:
            (a.output / "submission.json").write_text(json.dumps(receipt, indent=2), encoding="utf-8")

    submit("basis")
    for s in RANKS:
        submit(s + "_initial", ["basis"])
    submit("scalar_prefetch", ["scalar_initial"])
    for s in RANKS:
        submit(s + "_predicted", [s + "_initial", "scalar_initial"] + (["scalar_prefetch"] if s == "scalar" else []))
    for s in RANKS:
        submit(s + "_window", [s + "_predicted", "scalar_initial", "stress_initial"])
    submit("analysis", [s + "_window" for s in RANKS])
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    main()
