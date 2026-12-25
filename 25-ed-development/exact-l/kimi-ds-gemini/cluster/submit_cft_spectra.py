#!/usr/bin/env python3
"""Plan, submit, and collect grouped CFT spectrum tasks using Python's stdlib."""
import argparse
import csv
import datetime as dt
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import uuid


SCRIPT_PROJECT = Path(__file__).resolve().parents[1]
DEFAULT_EXCLUDE = ["example-node-384-0", "example-node-384-1"]
CHARACTER_KEYS = ("C", "X1", "X2", "X")


def _reject_unknown_keys(mapping, allowed, label, guidance=None):
    unknown = sorted(set(mapping) - set(allowed))
    if unknown:
        message = label + " contains unsupported key(s): " + ", ".join(unknown)
        if guidance:
            message += "; " + guidance
        raise ValueError(message)


def _is_int(value):
    return isinstance(value, int) and not isinstance(value, bool)


def _positive_int(value, label, minimum=1):
    if not _is_int(value) or value < minimum:
        raise ValueError(label + " must be an integer >= " + str(minimum))
    return value


def _finite_number(value, label):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(label + " must be a finite number")
    value = float(value)
    if not math.isfinite(value):
        raise ValueError(label + " must be a finite number")
    return value


def _safe_token(value, label):
    if not isinstance(value, str) or not value or not re.fullmatch(r"[A-Za-z0-9_.+-]+", value):
        raise ValueError(label + " must be a non-empty Slurm-safe token")
    return value


def normalize_config(raw):
    if not isinstance(raw, dict):
        raise ValueError("configuration root must be a JSON object")
    _reject_unknown_keys(raw, {"N", "theta", "solver", "spectra", "slurm"}, "configuration")
    n = raw.get("N")
    if not _is_int(n) or not 2 <= n <= 15:
        raise ValueError("N must be an integer from 2 through 15")
    theta = _finite_number(raw.get("theta"), "theta")

    solver_raw = raw.get("solver")
    if not isinstance(solver_raw, dict):
        raise ValueError("solver must be an object")
    _reject_unknown_keys(
        solver_raw,
        {"backend", "tol", "atol", "maxiter", "max_states", "save_vectors", "blocksize", "maxspace"},
        "solver",
    )
    backend = solver_raw.get("backend")
    if backend not in ("block_ritz", "krylovkit"):
        raise ValueError("solver.backend must be block_ritz or krylovkit")
    solver = {
        "backend": backend,
        "tol": _finite_number(solver_raw.get("tol", 1e-10), "solver.tol"),
        "atol": _finite_number(solver_raw.get("atol", 1e-9), "solver.atol"),
        "maxiter": _positive_int(solver_raw.get("maxiter", 1200), "solver.maxiter"),
        "max_states": _positive_int(solver_raw.get("max_states", 160), "solver.max_states"),
        "save_vectors": solver_raw.get("save_vectors", False),
    }
    if solver["tol"] <= 0 or solver["atol"] <= 0:
        raise ValueError("solver.tol and solver.atol must be positive")
    if not isinstance(solver["save_vectors"], bool):
        raise ValueError("solver.save_vectors must be boolean")
    for key in ("blocksize", "maxspace"):
        if key in solver_raw:
            solver[key] = _positive_int(solver_raw[key], "solver." + key)

    spectra = raw.get("spectra")
    if not isinstance(spectra, list) or not spectra:
        raise ValueError("spectra must be a non-empty array")
    merged = {}
    for index, item in enumerate(spectra):
        label = "spectra[" + str(index) + "]"
        if not isinstance(item, dict):
            raise ValueError(label + " must be an object")
        _reject_unknown_keys(
            item, {"L", "q1", "q2", "states", "characters"}, label,
            "these spectrum filters are not currently supported",
        )
        l_value = item.get("L")
        if not _is_int(l_value) or l_value < 0:
            raise ValueError(label + ".L must be an integer >= 0")
        q1 = item.get("q1", 0)
        q2 = item.get("q2", 0)
        if not _is_int(q1) or not _is_int(q2):
            raise ValueError(label + ".q1 and q2 must be integers")
        states = _positive_int(item.get("states"), label + ".states")
        chars = item.get("characters")
        normalized_chars = None
        if chars is not None and chars != {}:
            if not isinstance(chars, dict):
                raise ValueError(label + ".characters must be an object")
            if any(key not in CHARACTER_KEYS for key in chars):
                raise ValueError(label + ".characters keys must be C, X1, X2, or X")
            normalized_chars = {}
            for key in CHARACTER_KEYS:
                if key in chars:
                    value = chars[key]
                    if not _is_int(value) or value not in (-1, 1):
                        raise ValueError(label + ".characters." + key + " must be -1 or 1")
                    normalized_chars[key] = value
            if "X1" in normalized_chars and q1 != 0:
                raise ValueError(label + ".characters.X1 requires q1 = 0")
            if "X2" in normalized_chars and q2 != 0:
                raise ValueError(label + ".characters.X2 requires q2 = 0")
            if "X" in normalized_chars and q1 != q2:
                raise ValueError(label + ".characters.X requires q1 = q2")
        char_key = None if normalized_chars is None else tuple(sorted(normalized_chars.items()))
        key = (l_value, q1, q2, char_key)
        previous = merged.get(key)
        if previous is None or states > previous["states"]:
            merged[key] = {
                "L": l_value, "q1": q1, "q2": q2, "states": states,
                "characters": normalized_chars,
            }

    by_l = {}
    for branch in merged.values():
        by_l.setdefault(branch["L"], []).append(branch)
    tasks = []
    for l_value in sorted(by_l):
        branches = sorted(
            by_l[l_value],
            key=lambda b: (b["q1"], b["q2"], tuple(sorted((b["characters"] or {}).items()))),
        )
        for i, branch in enumerate(branches):
            branch["id"] = "b" + str(i).zfill(3)
        tasks.append({"id": "L" + str(l_value).zfill(2), "L": l_value, "branches": branches})

    slurm_raw = raw.get("slurm", {})
    if not isinstance(slurm_raw, dict):
        raise ValueError("slurm must be an object")
    _reject_unknown_keys(
        slurm_raw,
        {"partition", "cpus", "memory", "time", "nodes", "exclude", "julia", "depot", "exclusive"},
        "slurm",
    )
    partition = _safe_token(slurm_raw.get("partition", "normal"), "slurm.partition")
    cpus = _positive_int(slurm_raw.get("cpus", 8), "slurm.cpus")
    memory = slurm_raw.get("memory", "64G")
    if not isinstance(memory, str) or not re.fullmatch(r"(?:0|[1-9][0-9]*(?:[KMGTP](?:B)?)?)", memory, re.IGNORECASE):
        raise ValueError("slurm.memory must be a Slurm memory value such as 64G")
    wall_time = slurm_raw.get("time", "02:00:00")
    if not isinstance(wall_time, str) or not re.fullmatch(r"(?:[0-9]+-)?[0-9]+:[0-9]{2}:[0-9]{2}", wall_time):
        raise ValueError("slurm.time must use HH:MM:SS or D-HH:MM:SS")
    julia = slurm_raw.get("julia")
    if not isinstance(julia, str) or not julia:
        raise ValueError("slurm.julia must be a Julia executable path")
    depot = slurm_raw.get("depot")
    if depot is not None and (not isinstance(depot, str) or not depot):
        raise ValueError("slurm.depot must be a non-empty string when supplied")
    exclusive = slurm_raw.get("exclusive", False)
    if not isinstance(exclusive, bool):
        raise ValueError("slurm.exclusive must be boolean")

    nodes = slurm_raw.get("nodes")
    if nodes is not None:
        if not isinstance(nodes, list) or not nodes:
            raise ValueError("slurm.nodes must be a non-empty array when supplied")
        nodes = [_safe_token(value, "slurm.nodes entry") for value in nodes]
        if len(set(nodes)) != len(nodes):
            raise ValueError("slurm.nodes must not contain duplicates")
    exclude = slurm_raw.get("exclude", DEFAULT_EXCLUDE)
    if not isinstance(exclude, list):
        raise ValueError("slurm.exclude must be an array")
    exclude = [_safe_token(value, "slurm.exclude entry") for value in exclude]
    if len(set(exclude)) != len(exclude):
        raise ValueError("slurm.exclude must not contain duplicates")
    if nodes is not None and set(nodes).intersection(exclude):
        raise ValueError("slurm.nodes and slurm.exclude must not overlap")
    slurm = {
        "partition": partition, "cpus": cpus, "memory": memory, "time": wall_time,
        "nodes": nodes, "exclude": exclude, "julia": julia, "depot": depot,
        "exclusive": exclusive,
    }
    for index, task in enumerate(tasks):
        task["node"] = nodes[index % len(nodes)] if nodes else None
    return {"N": n, "theta": theta, "solver": solver, "slurm": slurm, "tasks": tasks}


def _toml_scalar(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        return json.dumps(value, ensure_ascii=False)
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError("TOML values must be finite")
        return repr(value)
    raise TypeError("unsupported TOML value: " + type(value).__name__)


def task_toml(config, task):
    lines = [
        "N = " + _toml_scalar(config["N"]),
        "theta = " + _toml_scalar(config["theta"]),
        "L = " + _toml_scalar(task["L"]),
        "",
        "[solver]",
    ]
    for key, value in config["solver"].items():
        lines.append(key + " = " + _toml_scalar(value))
    for branch in task["branches"]:
        lines.extend([
            "",
            "[[branches]]",
            "id = " + _toml_scalar(branch["id"]),
            "q1 = " + _toml_scalar(branch["q1"]),
            "q2 = " + _toml_scalar(branch["q2"]),
            "states = " + _toml_scalar(branch["states"]),
        ])
        if branch["characters"] is not None:
            lines.extend(["", "[branches.characters]"])
            for key, value in branch["characters"].items():
                lines.append(key + " = " + _toml_scalar(value))
    return "\n".join(lines) + "\n"


def atomic_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + ".tmp")
    temp.write_text(json.dumps(value, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    temp.replace(path)


def plan_campaign(config_path, output_dir, project=None):
    config_path = Path(config_path).resolve()
    output_dir = Path(output_dir).resolve()
    project = Path(project).resolve() if project is not None else SCRIPT_PROJECT
    if not config_path.is_file():
        raise ValueError("configuration file does not exist: " + str(config_path))
    if not project.is_dir():
        raise ValueError("project directory does not exist: " + str(project))
    campaign_path = output_dir / "campaign.json"
    if campaign_path.exists():
        raise ValueError("campaign already exists; choose a new output directory or re-plan elsewhere")
    with config_path.open(encoding="utf-8") as stream:
        config = normalize_config(json.load(stream))
    campaign_id = uuid.uuid4().hex[:12]
    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "scheduler").mkdir(exist_ok=True)
    manifest_tasks = []
    job_tasks = {}
    for task in config["tasks"]:
        task_rel = Path("tasks") / task["id"] / "task.toml"
        result_rel = Path("tasks") / task["id"] / "results"
        task_path = output_dir / task_rel
        task_path.parent.mkdir(parents=True, exist_ok=True)
        (output_dir / result_rel).mkdir(parents=True, exist_ok=True)
        task_path.write_text(task_toml(config, task), encoding="utf-8")
        manifest_tasks.append({
            "id": task["id"], "L": task["L"], "node": task["node"],
            "task_toml": task_rel.as_posix(), "results_dir": result_rel.as_posix(),
            "branches": task["branches"],
        })
        job_tasks[task["id"]] = {"state": "pending", "job_id": None}
    manifest = {
        "schema": 1, "campaign_id": campaign_id,
        "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "project": str(project), "output_dir": str(output_dir),
        "config": {key: config[key] for key in ("N", "theta", "solver", "slurm")},
        "tasks": manifest_tasks,
    }
    atomic_json(campaign_path, manifest)
    atomic_json(output_dir / "jobs.json", {"schema": 1, "campaign_id": campaign_id, "tasks": job_tasks})
    return manifest


def _sbatch_argv(manifest, output_dir, task):
    cfg = manifest["config"]
    slurm = cfg["slurm"]
    project = Path(manifest["project"])
    task_toml_path = output_dir / task["task_toml"]
    result_path = output_dir / task["results_dir"]
    argv = [
        "sbatch", "--parsable", "--nodes=1", "--ntasks=1",
        "--partition=" + slurm["partition"],
        "--cpus-per-task=" + str(slurm["cpus"]),
        "--mem=" + slurm["memory"], "--time=" + slurm["time"],
        "--hint=nomultithread", "--threads-per-core=1",
        "--job-name=cft-n" + str(cfg["N"]) + "-L" + str(task["L"]).zfill(2) + "-" + manifest["campaign_id"][:6],
        "--output", str(output_dir / "scheduler" / (task["id"] + "-%j.out")),
        "--error", str(output_dir / "scheduler" / (task["id"] + "-%j.err")),
    ]
    if slurm["exclusive"]:
        argv.append("--exclusive")
    if task.get("node"):
        argv.append("--nodelist=" + task["node"])
    if slurm["exclude"]:
        argv.append("--exclude=" + ",".join(slurm["exclude"]))
    argv.extend([
        str(project / "cluster" / "dqcp_spectrum.sbatch"),
        str(project), str(task_toml_path), str(result_path), slurm["julia"], slurm.get("depot") or "",
    ])
    return argv


def _job_id(stdout):
    match = re.fullmatch(r"\s*(\d+)(?:;[^\s;]+)?\s*", stdout or "")
    return match.group(1) if match else None


def submit_campaign(output_dir, runner=None):
    runner = runner or subprocess.run
    output_dir = Path(output_dir).resolve()
    campaign_path = output_dir / "campaign.json"
    jobs_path = output_dir / "jobs.json"
    if not campaign_path.is_file() or not jobs_path.is_file():
        raise ValueError("run plan before submit; campaign.json or jobs.json is missing")
    manifest = json.loads(campaign_path.read_text(encoding="utf-8"))
    receipt = json.loads(jobs_path.read_text(encoding="utf-8"))
    if receipt.get("campaign_id") != manifest.get("campaign_id"):
        raise ValueError("jobs.json does not match campaign.json")
    for task in manifest["tasks"]:
        record = receipt["tasks"][task["id"]]
        state = record.get("state")
        if state == "submitted" and record.get("job_id"):
            continue
        if state in ("unknown", "submitting"):
            if state == "submitting":
                record["state"] = "unknown"
                record["note"] = "previous submit ended without a recorded result; inspect Slurm before retrying"
                atomic_json(jobs_path, receipt)
            raise RuntimeError("submission state for " + task["id"] + " is unknown; inspect Slurm before retrying")
        record["state"] = "submitting"
        record.pop("note", None)
        atomic_json(jobs_path, receipt)
        argv = _sbatch_argv(manifest, output_dir, task)
        try:
            result = runner(argv, capture_output=True, text=True, check=False)
        except Exception as exc:
            record["state"] = "unknown"
            record["note"] = "sbatch invocation raised " + type(exc).__name__ + ": " + str(exc)
            atomic_json(jobs_path, receipt)
            raise RuntimeError("sbatch result is unknown for " + task["id"]) from exc
        stdout = getattr(result, "stdout", "") or ""
        stderr = getattr(result, "stderr", "") or ""
        code = getattr(result, "returncode", 1)
        if code != 0:
            record["state"] = "failed"
            record["returncode"] = code
            record["stdout"] = stdout
            record["stderr"] = stderr
            atomic_json(jobs_path, receipt)
            raise RuntimeError("sbatch failed for " + task["id"] + " (exit " + str(code) + ")")
        job_id = _job_id(stdout)
        if job_id is None:
            record["state"] = "unknown"
            record["stdout"] = stdout
            record["stderr"] = stderr
            record["note"] = "sbatch succeeded but did not return a parseable job id"
            atomic_json(jobs_path, receipt)
            raise RuntimeError("sbatch result is unknown for " + task["id"] + "; refusing silent retry")
        record.clear()
        record.update({"state": "submitted", "job_id": job_id, "stdout": stdout.strip()})
        atomic_json(jobs_path, receipt)
    return receipt


def _read_csv(path):
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None:
            return [], []
        return list(reader), list(reader.fieldnames)


def collect_campaign(output_dir):
    output_dir = Path(output_dir).resolve()
    campaign_path = output_dir / "campaign.json"
    if not campaign_path.is_file():
        raise ValueError("campaign.json is missing; cannot collect")
    manifest = json.loads(campaign_path.read_text(encoding="utf-8"))
    spectra_rows = []
    spectra_fields = ["task_id", "task_L"]
    status_rows = []
    status_fields = [
        "task_id", "task_L", "branch_id", "status", "requested", "published", "reason",
        "spectrum_csv_present", "collection_note",
    ]
    for task in manifest["tasks"]:
        results = output_dir / task["results_dir"]
        spectrum_path = results / "spectrum.csv"
        status_path = results / "branch_status.csv"
        spectrum_present = spectrum_path.is_file()
        if spectrum_present:
            rows, fields = _read_csv(spectrum_path)
            for row in rows:
                spectra_rows.append({**row, "task_id": task["id"], "task_L": str(task["L"])})
            for field in fields:
                if field not in spectra_fields:
                    spectra_fields.append(field)

        present_status_ids = set()
        if status_path.is_file():
            rows, fields = _read_csv(status_path)
            for row in rows:
                branch_id = row.get("branch_id", "")
                if branch_id:
                    present_status_ids.add(str(branch_id))
                status_rows.append({
                    **row,
                    "task_id": task["id"], "task_L": str(task["L"]),
                    "spectrum_csv_present": str(spectrum_present).lower(),
                    "collection_note": "" if spectrum_present else "missing_spectrum_csv",
                })
                for field in fields:
                    if field not in status_fields:
                        status_fields.append(field)
        for branch in task["branches"]:
            if branch["id"] not in present_status_ids:
                missing_status = "missing_branch_status_row" if status_path.is_file() else "missing_branch_status_csv"
                status_rows.append({
                    "task_id": task["id"], "task_L": str(task["L"]),
                    "branch_id": branch["id"], "status": missing_status,
                    "requested": str(branch["states"]), "published": "", "reason": missing_status,
                    "spectrum_csv_present": str(spectrum_present).lower(),
                    "collection_note": (
                        "empty_branch_status_csv" if status_path.is_file() and not rows else
                        ("" if status_path.is_file() else "missing_branch_status_csv")
                    ),
                })

    def write_csv(path, fields, rows):
        with path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)

    write_csv(output_dir / "spectra.csv", spectra_fields, spectra_rows)
    write_csv(output_dir / "branch_status.csv", status_fields, status_rows)
    return {"spectra_rows": len(spectra_rows), "status_rows": len(status_rows)}


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    plan = subparsers.add_parser("plan", help="normalize JSON and write task files; never submits")
    plan.add_argument("config", type=Path)
    plan.add_argument("--output-dir", required=True, type=Path)
    plan.add_argument("--project", type=Path, help="project root; default is the repository containing this script")
    submit = subparsers.add_parser("submit", help="submit planned tasks from a Slurm login node")
    submit.add_argument("--output-dir", required=True, type=Path)
    collect = subparsers.add_parser("collect", help="aggregate task CSV results")
    collect.add_argument("--output-dir", required=True, type=Path)
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        if args.command == "plan":
            manifest = plan_campaign(args.config, args.output_dir, args.project)
            print("Planned", len(manifest["tasks"]), "tasks in", manifest["output_dir"])
        elif args.command == "submit":
            receipt = submit_campaign(args.output_dir)
            count = sum(1 for item in receipt["tasks"].values() if item.get("state") == "submitted")
            print("Submitted/tracked", count, "tasks in", str(args.output_dir.resolve()))
        else:
            result = collect_campaign(args.output_dir)
            print("Collected", result["spectra_rows"], "spectrum rows and", result["status_rows"], "branch-status rows")
    except (OSError, ValueError, RuntimeError, json.JSONDecodeError) as exc:
        print("error:", exc, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
