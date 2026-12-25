"""External, fail-closed coordinator for the user-authorized conditional N10 DAG.

Run afterok:2727:2720:2721:2722. It never changes frozen code or producer data.
Default prepares and dry-runs the frozen submitter; --submit hands off once.
Python 3.9 uses the separately vendored tomli package via PYTHONPATH.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

RANKS = {"scalar": 8270, "stress": 38579, "descendant": 23138, "vector": 22242}
SECTORS = {"scalar": (0, 0, 1, 1), "stress": (2, 0, 1, 1),
           "descendant": (1, 0, -1, 1), "vector": (0, 2, -1, -1)}


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(4 << 20), b""):
            h.update(block)
    return h.hexdigest()


def record(path):
    path = Path(path).resolve()
    return {"path": str(path), "sha256": sha(path)}


def checked(record_):
    path = Path(record_["path"])
    if not path.is_file() or sha(path) != record_["sha256"]:
        raise ValueError(f"Missing/changed approved input: {path}")
    return path


def toml(path):
    with Path(path).open("rb") as stream:
        return tomllib.load(stream)


def bound(values, tolerance, label, allow_empty=False):
    if isinstance(values, (int, float)):
        values = [values]
    if not values and not allow_empty:
        raise ValueError(f"Missing numerical witness: {label}")
    if any(not math.isfinite(float(v)) or abs(float(v)) > tolerance for v in values):
        raise ValueError(f"Numerical witness failed: {label}")


def write_json(path, value):
    path = Path(path);path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False), encoding="utf-8")
    temporary.replace(path)


def validate_acceleration(path):
    d = toml(path)
    if d.get("N") != 10 or d.get("theta") != -.9437 or not d.get("coordinate_order_verified"):
        raise ValueError("Wrong matched N10 experiment")
    trials = []
    for i in (1, 2):
        a, b, c = (d[f"trial{i}_{name}"] for name in ("arpack", "block_ritz", "comparison"))
        if a["status"] != "solver_returned" or b["status"] != "solver_returned":
            raise ValueError("Matched solver did not complete")
        if a["requested_nev"] != b["requested_nev"] or a["returned_states"] != b["returned_states"] or a["returned_states"] != a["requested_nev"]:
            raise ValueError("Unmatched eigenstate request")
        if a["capacity"] != b["capacity"]:
            raise ValueError("Unmatched solver subspace capacities")
        for result in (a, b):
            if not result["independent_gate_pass"] or not result["absolute_residual_gate_pass"]:
                raise ValueError("Independent matched-solver residual gate failed")
            bound(result["independent_max_absolute_residual"], 2e-8, "matched solver residual")
            bound(result["orthogonality_defect"], 1e-8, "matched solver orthogonality")
        if not c["both_independent_residual_gates"] or not c["matched_eigenvalues"] or not c["full_subspace_match"]:
            raise ValueError("Matched physical subspace check failed")
        bound(c["maximum_eigenvalue_difference"], 3e-7, "matched eigenvalues")
        if not math.isfinite(c["full_subspace_min_singular_value"]) or c["full_subspace_min_singular_value"] < 1-2e-6:
            raise ValueError("Matched subspace incomplete")
        if not 0 < a["elapsed_seconds"] < b["elapsed_seconds"]:
            raise ValueError("N10 solver acceleration was not observed in both orders")
        ratio = b["elapsed_seconds"] / a["elapsed_seconds"]
        bound(c["block_over_arpack_wall_ratio"]-ratio, 1e-9, "reported acceleration ratio")
        trials.append({"trial": i, "ratio": ratio, "energy_error": c["maximum_eigenvalue_difference"],
                       "minimum_principal_overlap": c["full_subspace_min_singular_value"]})
    return {"passed": True, "matched_query": True, "evidence": record(path), "trials": trials,
            "scope": "Original exact-L scalar, matched H/state request and two solver orders; solver-only, not cold target construction or end-to-end acceleration"}


def validate_n4(path):
    r = toml(path)
    if r.get("N") != 4 or r.get("status") != "PASS_SMALL_N_FULL_PHYSICAL_ORACLE":
        raise ValueError("N4 physical-oracle evidence missing")
    bound(r["full_ordered_spectrum_oracle_error"], 2e-8, "N4 full spectrum")
    if not r["independent_basis_constructed"] or not r["Hamiltonian_constructed"]:
        raise ValueError("N4 basis/H gate missing")
    return {"passed": True, "evidence": record(path)}


def validate_n6(path):
    r = toml(path)
    if r.get("N") != 6 or r.get("status") != "PASS_SMALL_N_TARGET_ARPACK_E2E" or r.get("coupling") != -.8904:
        raise ValueError("N6 full E2E evidence missing")
    c = r["checks"]
    for name in ("scalar", "stress", "descendant", "vector", "scalar_expanded", "descendant_expanded"):
        if c[name]["states"] <= 0 or not math.isfinite(c[name]["minimum_principal_overlap"]) or c[name]["minimum_principal_overlap"] < 1-2e-6:
            raise ValueError(f"N6 target subspace failed: {name}")
        bound(c[name]["max_energy_error"], 3e-7, "N6 energies")
    for name in ("vacuum_energy", "alpha", "delta_s", "ope_original", "ope_raw_projected",
                 "ope_expanded_target", "ope_expanded_source", "raw_calibration", "K2_eigenvalue_max_error"):
        bound(c[name], 1e-5, "N6 " + name)
    return {"passed": True, "evidence": record(path)}


def validate_target(sector, directory, tower_hash, hash_payloads=True):
    directory = Path(directory).resolve();r = toml(directory / "report.toml")
    L, c2, C, X = SECTORS[sector]
    if r.get("status") != "PASS_COMPLETE_TARGET_ASSEMBLY_AND_SOLVE" or r.get("N") != 10 or r.get("coupling") != -.9437:
        raise ValueError(f"Target is not complete: {sector}")
    if (r["rank"], r["target_rank"], r["L"], r["C2"], r["C"], r["X"], r["sector"]) != (RANKS[sector], RANKS[sector], L, c2, C, X, sector):
        raise ValueError(f"Target quantum-number/rank mismatch: {sector}")
    q = 1 if sector == "vector" else 0
    if r["q1"] != q or r["q2"] != q or r["group_tower_sha256"] != tower_hash:
        raise ValueError(f"Target gauge/charge mismatch: {sector}")
    for key in ("independent_basis_constructed", "Hamiltonian_constructed", "complete_target_basis", "component_validation_passed"):
        if r.get(key) is not True:
            raise ValueError(f"Target acceptance flag absent: {sector}/{key}")
    bound(r["orthogonality_frobenius"], 2e-8, sector + " basis orthogonality")
    if not r["checks"] or r["checks"][-1]["rank"] != RANKS[sector]:
        raise ValueError("Incomplete basis batch witness")
    for batch in r["checks"]:
        bound(batch["root_max"], 2e-8, sector + " uncompressed root")
    for name in ("Hd", "Hp"):
        for value in r[name + "_checks"].values():
            bound(value, 2e-8, sector + " compressed " + name)
        bound(r["original_exactL_component_witness"][name], 2e-8, sector + " physical " + name)
    bound(r["original_exactL_H_residuals"], 2e-8, sector + " physical eigenstate H")
    bound(r["original_exactL_lift_norm_errors"], 2e-8, sector + " physical normalization")
    if sector == "scalar":
        bound(r["bridge_raw_norm_errors"], 2e-8, "scalar bridge norm")
        bound(r["bridge_compact_closure_errors"], 2e-8, "scalar bridge U closure")
    files = [record(directory / name) for name in ("reduced.jls", "source_coordinates.jls", "lift_payload.jls", "report.toml")] if hash_payloads else []
    return r, {"passed": True, "rank": RANKS[sector], "files": files}


def stage_targets(config, reports):
    common = Path(config["common_target_directory"]).resolve()
    common.mkdir(parents=True, exist_ok=True)
    permitted = {"basis.jls", *RANKS}
    if any(p.name not in permitted for p in common.iterdir()):
        raise ValueError("Common target directory contains unexpected files")
    tower = checked(config["shared_tower"])
    saved = common / "basis.jls"
    if saved.exists():
        if sha(saved) != config["shared_tower"]["sha256"]:
            raise ValueError("Existing staged Tower differs")
    else:
        shutil.copyfile(tower, saved)
    for sector in RANKS:
        source = Path(config["targets"][sector]["directory"]).resolve()
        link = common / sector
        if link.exists() or link.is_symlink():
            if not link.is_symlink() or link.resolve() != source:
                raise ValueError("Existing target staging link differs")
        else:
            link.symlink_to(source, target_is_directory=True)
    return common


def resource_ledger(config, reports, out):
    rows = {}
    for sector, report in reports.items():
        fields = {key: report[key] for key in ("elapsed_seconds", "projection_seconds", "orthogonalization_seconds",
                  "H_assembly_seconds", "maxrss_bytes", "preflight", "original_component_witness_scope", "repair") if key in report}
        rows[sector] = {"producer": config["targets"][sector], "report": record(Path(config["targets"][sector]["directory"]) / "report.toml"),
                        "reported_measurements": fields}
    resources = []
    for i, item in enumerate(config.get("resource_evidence", [])):
        path = Path(item["path"])
        if path.is_file():
            snapshot = out / "resource_snapshots" / (str(i) + "_" + path.name)
            snapshot.parent.mkdir(parents=True, exist_ok=True)
            snapshot.write_bytes(path.read_bytes())
            last_sample = None
            last_cpu_sample = None
            measured_resource = None
            if snapshot.suffix == ".jsonl":
                for line in snapshot.read_text(encoding="utf-8").splitlines():
                    try:
                        last_sample = json.loads(line)
                        if isinstance(last_sample.get("cpu_seconds"), (int, float)):
                            last_cpu_sample = last_sample
                    except json.JSONDecodeError:
                        continue
            elif snapshot.suffix == ".json":
                measured_resource = json.loads(snapshot.read_text(encoding="utf-8"))
            resources.append({"kind": item["kind"], "producer_job": item.get("producer_job"), **record(snapshot),
                              "original_path": str(path), "last_valid_sample": last_sample,
                              "last_cpu_sample": last_cpu_sample, "measured_resource": measured_resource,
                              "scope": "Preserved source evidence: sampled monitor CPU/RSS are lower bounds; completed process measurements keep their declared CPU/wall/HWM scopes. Include failed builds and recovery separately."})
        else:
            resources.append({"path": str(path), "kind": item["kind"], "status": "unavailable", "value": None})
    jobs = sorted({str(x["builder_job"]) for x in config["targets"].values()} | set(map(str, config.get("additional_cold_jobs", []))))
    command = ["sacct", "--noheader", "--parsable2", "--jobs=" + ",".join(jobs),
               "--format=JobIDRaw,JobName,State,ExitCode,ElapsedRaw,TotalCPU,AllocCPUS,MaxRSS,Start,End,NodeList"]
    result = subprocess.run(command, capture_output=True, text=True)
    accounting = out / "builder_sacct.txt";accounting.write_text(result.stdout + result.stderr, encoding="utf-8")
    ledger = {"created_utc": datetime.now(timezone.utc).isoformat(), "targets": rows, "resource_evidence": resources,
              "scheduler_accounting": {**record(accounting), "returncode": result.returncode, "command": command},
              "preexisting_group_foundation": config.get("group_foundation_evidence", {"status": "not measured in this target-build ledger"}),
              "scope": "Target construction and bridge provenance plus existing measurement evidence. Do not sum overlapping job wall times or equate sampled RSS with true peak. Warm CFT DAG timing excludes these costs; no complete cold speedup claimed when group-foundation costs are unavailable."}
    path = out / "cold_build_ledger.json";write_json(path, ledger);return record(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", type=Path);parser.add_argument("--submit", action="store_true")
    parser.add_argument("--preflight-only", action="store_true", help="Validate fixed evidence and report target readiness without hashing/loading large target payloads or submitting")
    a = parser.parse_args();config = json.loads(a.config.read_text(encoding="utf-8"))
    if config.get("schema") != 1 or config.get("N") != 10 or config.get("coupling") != -.9437:
        raise ValueError("Wrong coordinator configuration")
    if set(config["targets"]) != set(RANKS):
        raise ValueError("Four explicit target sources are required")
    if a.preflight_only:
        if a.submit:
            raise ValueError("Preflight cannot submit")
        for item in config["evidence"].values():
            checked(item)
        evidence = {"n4": validate_n4(config["evidence"]["n4"]["path"]),
                    "n6": validate_n6(config["evidence"]["n6"]["path"]),
                    "acceleration": validate_acceleration(config["evidence"]["acceleration"]["path"])}
        for item in (config["frozen_source_manifest"], config["runtime"]["manifest"], config["history"],
                     config["baseline_summary"], config["post_analysis_sbatch"]):
            checked(item)
        pending = {}
        for sector in RANKS:
            try:
                validate_target(sector, config["targets"][sector]["directory"], config["shared_tower"]["sha256"], hash_payloads=False)
            except (FileNotFoundError, ValueError, KeyError) as error:
                pending[sector] = str(error)
        print(json.dumps({"status": "FIXED_EVIDENCE_PASS_TARGET_REPORTS_PENDING" if pending else "FIXED_EVIDENCE_AND_TARGET_REPORTS_PASS",
                          "evidence": evidence, "pending_targets": pending,
                          "scope": "No large target payload read, staging directory creation, Julia validation or submission"}, indent=2))
        return
    out = Path(config["coordinator_directory"]).resolve();out.mkdir(parents=True, exist_ok=True)
    statepath = out / "coordinator_state.json"
    if statepath.exists() and json.loads(statepath.read_text())["status"] in ("SUBMITTING", "SUBMITTED", "SUBMISSION_UNCERTAIN", "DAG_SUBMITTED_POST_COMPARE_FAILED"):
        raise RuntimeError("Prior submission attempt exists; inspect its receipt rather than risk duplicate jobs")
    if Path(config["output_directory"]).exists():
        raise RuntimeError("New CFT output directory already exists; manual review required")
    deploy = Path(config["deploy"]).resolve();frozen = checked(config["frozen_source_manifest"])
    manifest = json.loads(frozen.read_text(encoding="utf-8"))
    if manifest.get("frozen") is not True:
        raise ValueError("Source is not frozen")
    for item in manifest["files"]:
        p = Path(item["path"])
        if p.is_absolute() or ".." in p.parts:
            raise ValueError("Frozen manifest escapes deployment")
        checked({"path": str(deploy / p), "sha256": item["sha256"]})
    for item in config["evidence"].values():
        checked(item)
    if "baseline_summary" in config:
        checked(config["baseline_summary"])
    if "post_analysis_sbatch" in config:
        checked(config["post_analysis_sbatch"])
    acceleration = validate_acceleration(config["evidence"]["acceleration"]["path"])
    n4 = validate_n4(config["evidence"]["n4"]["path"]);n6 = validate_n6(config["evidence"]["n6"]["path"])
    checked(config["shared_tower"]);checked(config["history"])
    reports, targets = {}, {}
    # Refuse any incomplete report before reading any large W/H payload.
    for sector in RANKS:
        validate_target(sector, config["targets"][sector]["directory"], config["shared_tower"]["sha256"], hash_payloads=False)
    for sector in RANKS:
        reports[sector], targets[sector] = validate_target(sector, config["targets"][sector]["directory"], config["shared_tower"]["sha256"])
    common = stage_targets(config, reports)
    runtime_root = Path(config["runtime"]["root"]).resolve()
    runtime_manifest = json.loads(checked(config["runtime"]["manifest"]).read_text(encoding="utf-8"))
    for item in runtime_manifest["files"]:
        path = Path(item["path"])
        if path.is_absolute() or ".." in path.parts:
            raise ValueError("Runtime manifest escapes runtime root")
        checked({"path": str(runtime_root / path), "sha256": item["sha256"]})
    env = os.environ.copy();env["JULIA_LOAD_PATH"] = str(runtime_root / "vendor") + ":@:@stdlib"
    env["JULIA_DEPOT_PATH"] = str(runtime_root / "depot") + ":/home/researcher/.julia"
    env["OPENBLAS_NUM_THREADS"] = env["OMP_NUM_THREADS"] = "1"
    readiness = out / "four_target_validation.toml"
    command = [config["julia"], "--startup-file=no", "--compiled-modules=no", "--heap-size-hint=128G", "--project=" + str(deploy),
               "--threads=" + str(config.get("validation_threads", 8)),
               str(deploy / "research/so5_cft_e2e_20260922/validate_payloads.jl"), str(common), str(readiness)]
    with (out / "four_target_validation.log").open("w") as log:
        subprocess.run(command, env=env, stdout=log, stderr=subprocess.STDOUT, check=True)
    if toml(readiness).get("status") != "PASS_COMPLETE_FOUR_TARGET_PAYLOADS":
        raise ValueError("Actual serialized target readiness failed")
    gate = {"schema": 1, "N": 10, "coupling": -.9437, "status": "APPROVED_FOR_CONDITIONAL_E2E_SUBMISSION",
            "acceleration": acceleration, "small_n": {"6": n6}, "n4_algebra": n4, "four_targets": targets,
            "four_target_validation": record(readiness), "shared_tower": record(common / "basis.jls"),
            "cold_build_ledger": resource_ledger(config, reports, out),
            "frozen_source_manifest": config["frozen_source_manifest"], "runtime": config["runtime"],
            "coordinator_config": record(a.config)}
    gatefile = out / "submission_gate.json";write_json(gatefile, gate)
    submit = [sys.executable, str(deploy / "research/so5_cft_e2e_20260922/submit.py"), str(deploy),
              str(common), config["output_directory"], "--gate", str(gatefile), "--history", config["history"]["path"]]
    for key, value in config.get("profile", {}).items():
        if key not in {"cpus", "analysis_cpus", "constraint", "analysis_constraint", "memory"}:
            raise ValueError("Unknown submission profile field")
        submit += ["--" + key.replace("_", "-"), str(value)]
    # Always perform the frozen submitter's full validation/dry run first.
    preview = subprocess.run(submit, env=env, capture_output=True, text=True, check=True)
    (out / "dag_preview.json").write_text(preview.stdout, encoding="utf-8")
    state = {"status": "PREPARED", "created_utc": datetime.now(timezone.utc).isoformat(), "gate": record(gatefile)}
    write_json(statepath, state)
    if a.submit:
        state["status"] = "SUBMITTING";write_json(statepath, state)
        try:
            result = subprocess.run(submit + ["--submit"], env=env, capture_output=True, text=True, check=True)
        except BaseException as error:
            (out / "submission_error.txt").write_text(str(error) + "\n" + str(getattr(error, "stdout", "")) + "\n" + str(getattr(error, "stderr", "")), encoding="utf-8")
            state["status"] = "SUBMISSION_UNCERTAIN";write_json(statepath, state);raise
        receipt = json.loads(result.stdout);state["status"] = "SUBMITTED";state["jobs"] = receipt["jobs"]
        write_json(out / "dag_receipt.json", receipt);write_json(statepath, state)
        if "post_analysis_sbatch" in config:
            post_command = ["sbatch", "--parsable", "--kill-on-invalid-dep=yes",
                            "--dependency=afterok:" + str(receipt["jobs"]["analysis"]),
                            config["post_analysis_sbatch"]["path"], config["output_directory"]]
            try:
                post_job = subprocess.check_output(post_command, env=env, text=True).strip().split(";")[0]
            except BaseException:
                state["status"] = "DAG_SUBMITTED_POST_COMPARE_FAILED";write_json(statepath, state);raise
            state["post_analysis_job"] = post_job
            write_json(out / "post_analysis_receipt.json", {"job": post_job, "command": post_command,
                       "script": config["post_analysis_sbatch"], "baseline_summary": config.get("baseline_summary")})
            write_json(statepath, state)
    print(json.dumps(state, indent=2))


if __name__ == "__main__":
    main()
