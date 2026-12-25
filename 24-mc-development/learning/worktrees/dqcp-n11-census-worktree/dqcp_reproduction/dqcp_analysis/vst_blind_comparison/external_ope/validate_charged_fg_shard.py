#!/usr/bin/env python3
"""Independently validate one immutable charged F/V producer shard.

The Julia producer is never allowed to write this validator's JSON/SUCCESS
sidecars.  Scientific payload hashes, signed-complex K2 tables and scheduler
telemetry are checked from read-only inputs after `/usr/bin/time -v` exits.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import tomllib
from pathlib import Path

TIME_FIELDS = {
    "User time (seconds)": "user_seconds",
    "System time (seconds)": "system_seconds",
    "Percent of CPU this job got": "cpu_percent",
    "Elapsed (wall clock) time (h:mm:ss or m:ss)": "elapsed",
    "Maximum resident set size (kbytes)": "max_rss_kb",
    "Exit status": "exit_status",
}
K2_COLUMNS = {
    "nm", "channel_id", "mode_index", "k2", "energy", "energy_variance",
    "raw_state_indices", "coefficient_real", "coefficient_imag",
}
PROVENANCE_COLUMNS = {
    "protocol_id", "nm", "endpoint_pair", "source_commit", "source_tree_sha256",
    "operator_contract_sha256", "generator_contract_sha256", "manifest_sha256",
    "result_root", "runtime_project_root", "source_root", "project_toml_sha256",
    "project_manifest_sha256", "kproj_source_sha256", "worker_sha256",
    "solver_threads", "julia_threads", "julia_version", "fuzzified_version",
    "hostname", "slurm_job_id", "producer_pid",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def parse_time_v(path: Path) -> dict[str, object]:
    values: dict[str, object] = {}
    for raw in path.read_text(encoding="utf-8", errors="strict").splitlines():
        line = raw.strip()
        for label, key in TIME_FIELDS.items():
            prefix = label + ":"
            if line.startswith(prefix):
                value = line[len(prefix):].strip()
                if key in {"user_seconds", "system_seconds"}:
                    values[key] = float(value)
                elif key in {"max_rss_kb", "exit_status"}:
                    values[key] = int(value)
                elif key == "cpu_percent":
                    values[key] = float(value.removesuffix("%"))
                else:
                    values[key] = value
    missing = set(TIME_FIELDS.values()) - set(values)
    if missing:
        raise ValueError("time-v missing fields: " + ",".join(sorted(missing)))
    if values["exit_status"] != 0 or values["max_rss_kb"] <= 0:
        raise ValueError("time-v reports failure/invalid RSS")
    for key in ("user_seconds", "system_seconds", "cpu_percent"):
        if not math.isfinite(values[key]) or values[key] < 0:
            raise ValueError("time-v reports non-finite/negative resource data")
    if values["cpu_percent"] <= 0:
        raise ValueError("time-v reports zero CPU utilization")
    return values


def elapsed_seconds(value: str) -> float:
    parts = value.split(":")
    if len(parts) == 2:
        result = float(parts[0]) * 60 + float(parts[1])
    elif len(parts) == 3:
        result = float(parts[0]) * 3600 + float(parts[1]) * 60 + float(parts[2])
    else:
        raise ValueError("unrecognized elapsed time")
    if not math.isfinite(result) or result <= 0:
        raise ValueError("invalid elapsed time")
    return result


def parse_key_values(path: Path) -> dict[str, str]:
    rows: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            rows[key] = value
    return rows


def one_csv(path: Path, columns: set[str]) -> dict[str, str]:
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if set(reader.fieldnames or ()) != columns:
            raise ValueError(f"CSV schema mismatch: {path.name}")
        rows = list(reader)
    if len(rows) != 1:
        raise ValueError(f"expected one CSV row: {path.name}")
    return rows[0]


def positive_int(rows: dict[str, str], key: str) -> int:
    if key not in rows or not re.fullmatch(r"[0-9]+", rows[key]):
        raise ValueError(f"missing/malformed telemetry field: {key}")
    value = int(rows[key])
    if value <= 0:
        raise ValueError(f"non-positive telemetry field: {key}")
    return value


def affinity_cardinality(value: str) -> int:
    spec=value.rsplit(":",1)[-1].strip()
    cpus=set()
    for token in spec.split(","):
        token=token.strip()
        if re.fullmatch(r"\d+",token):
            cpus.add(int(token))
        elif re.fullmatch(r"\d+-\d+",token):
            lo,hi=(int(x) for x in token.split("-",1))
            if hi<lo:raise ValueError("reversed CPU affinity range")
            cpus.update(range(lo,hi+1))
        else:
            raise ValueError("malformed CPU affinity")
    if not cpus:raise ValueError("empty CPU affinity")
    return len(cpus)


def validate_k2(path: Path, nm: int, prefix: str) -> int:
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        if set(reader.fieldnames or ()) != K2_COLUMNS:
            raise ValueError("signed K2 schema mismatch")
        rows = list(reader)
    if not rows:
        raise ValueError("signed K2 table is empty")
    for row in rows:
        if int(row["nm"]) != nm or not row["channel_id"].startswith(prefix + "_C2_"):
            raise ValueError("signed K2 N/channel mismatch")
        scalars = [float(row[key]) for key in ("k2", "energy", "energy_variance")]
        if not all(math.isfinite(x) for x in scalars) or scalars[2] < 0:
            raise ValueError("non-finite/negative signed K2 scalar")
        indices = row["raw_state_indices"].split(";")
        real = row["coefficient_real"].split(";")
        imag = row["coefficient_imag"].split(";")
        if not indices or len(indices) != len(real) or len(real) != len(imag):
            raise ValueError("signed K2 coefficient binding mismatch")
        coeff = [complex(float(x), float(y)) for x, y in zip(real, imag)]
        if not all(math.isfinite(z.real) and math.isfinite(z.imag) for z in coeff):
            raise ValueError("non-finite signed K2 coefficient")
        pivot = max(range(len(coeff)), key=lambda i: abs(coeff[i]) ** 2)
        if abs(coeff[pivot].imag) > 1e-10 or coeff[pivot].real < -1e-12:
            raise ValueError("signed K2 phase gauge mismatch")
    return len(rows)


def validate(args: argparse.Namespace) -> dict[str, object]:
    output = args.output.resolve()
    with args.manifest.open("rb") as stream:
        manifest = tomllib.load(stream)
    if Path(manifest["result_root"]).resolve() != output:
        raise ValueError("manifest/result root mismatch")
    nm = int(manifest["nm"])
    endpoint = manifest["endpoint_pair"]
    if endpoint == "F_01_02":
        cache_files = {"F_source_states.jls", "F_target_states.jls"}
        prefix = "F"
    elif endpoint == "V_07_08":
        cache_files = {"V_source_states.jls", "V_target_states.jls"}
        prefix = "V"
    else:
        raise ValueError("unregistered endpoint")
    scientific = cache_files | {"signed_k2_modes.csv", "resource_telemetry.jls", "provenance.jls", "provenance.csv"}
    expected = scientific | {"SHA256SUMS", "SHARD_READY"}
    actual = {path.name for path in output.iterdir() if path.is_file()}
    if actual != expected:
        raise ValueError(f"shard file set mismatch: expected={sorted(expected)} actual={sorted(actual)}")
    if (output / "SHARD_READY").read_text(encoding="utf-8") != "PASS\n":
        raise ValueError("producer readiness marker is not PASS")
    checksums: dict[str, str] = {}
    for line in (output / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        name, digest = line.split(",", 1)
        if name in checksums or not re.fullmatch(r"[0-9a-f]{64}", digest):
            raise ValueError("malformed/duplicate producer checksum")
        checksums[name] = digest
    if set(checksums) != scientific:
        raise ValueError("producer checksum set mismatch")
    output_hashes = {name: sha256(output / name) for name in sorted(scientific)}
    if output_hashes != checksums:
        raise ValueError("producer checksum verification failed")
    mode_count = validate_k2(output / "signed_k2_modes.csv", nm, prefix)
    provenance = one_csv(output / "provenance.csv", PROVENANCE_COLUMNS)
    deployment = manifest["deployment"]
    expected_provenance = {
        "protocol_id": manifest["protocol_id"], "nm": str(nm), "endpoint_pair": endpoint,
        "source_commit": manifest["source_commit"], "source_tree_sha256": manifest["source_tree_sha256"],
        "operator_contract_sha256": manifest["operator_contract_sha256"],
        "generator_contract_sha256": manifest["generator_contract_sha256"],
        "manifest_sha256": sha256(args.manifest), "result_root": manifest["result_root"],
        "runtime_project_root": deployment["runtime_project_root"], "source_root": deployment["source_root"],
        "project_toml_sha256": deployment["project_toml_sha256"],
        "project_manifest_sha256": deployment["project_manifest_sha256"],
        "kproj_source_sha256": deployment["kproj_source_sha256"],
        "worker_sha256": manifest["operator_contract_sha256"],
        "solver_threads": str(manifest["solver"]["threads"]),
        "julia_threads": str(manifest["solver"]["threads"]),
    }
    if any(provenance.get(key) != value for key, value in expected_provenance.items()):
        raise ValueError("provenance/manifest identity mismatch")
    if not re.fullmatch(r"1\.11\.\d+", provenance["julia_version"]) or provenance["fuzzified_version"] != "1.3.0":
        raise ValueError("runtime version mismatch")
    if provenance["hostname"] in {"", "unknown"} or not provenance["slurm_job_id"].isdigit() or int(provenance["producer_pid"]) <= 0:
        raise ValueError("runtime provenance incomplete")
    time_v = parse_time_v(args.time_v)
    elapsed = elapsed_seconds(str(time_v["elapsed"]))
    start = parse_key_values(args.pilot_start)
    end = parse_key_values(args.pilot_end)
    if start.get("threads") != str(manifest["solver"]["threads"]):
        raise ValueError("telemetry/manifest thread mismatch")
    if (start.get("cpus") != start.get("threads") or start.get("node") != provenance["hostname"] or
            start.get("job_id") != provenance["slurm_job_id"]):
        raise ValueError("telemetry CPU/node provenance mismatch")
    if not start.get("cpu_affinity") or not start.get("cgroup_root") or not start.get("started") or not end.get("ended"):
        raise ValueError("cgroup/affinity telemetry incomplete")
    cgroup_peak = positive_int(end, "memory_peak")
    for key in ("memory_current", "memory_swap", "memory_swap_peak"):
        if key not in end or not re.fullmatch(r"[0-9]+", end[key]):
            raise ValueError(f"missing/malformed cgroup telemetry: {key}")
    if int(end["memory_swap"]) != 0 or int(end["memory_swap_peak"]) != 0:
        raise ValueError("cgroup swap use recorded")
    if cgroup_peak > int(0.85 * args.allocated_mem_bytes) or int(time_v["max_rss_kb"]) * 1024 > int(0.85 * args.allocated_mem_bytes):
        raise ValueError("pilot memory headroom below 15 percent")
    threads = int(manifest["solver"]["threads"])
    if affinity_cardinality(start["cpu_affinity"])!=threads:
        raise ValueError("CPU affinity cardinality differs from frozen threads")
    if float(time_v["cpu_percent"]) > 125.0 * threads:
        raise ValueError("CPU utilization exceeds allocated-thread bound")
    if elapsed > 0.85 * args.allocated_time_seconds:
        raise ValueError("pilot wall-time headroom below 15 percent")
    events = {k: int(v) for k, v in re.findall(r"([a-z_]+)\s+(\d+)", end["memory_events"])}
    if not {"oom", "oom_kill"} <= set(events):
        raise ValueError("cgroup memory events incomplete")
    if any(events.get(key, 0) for key in ("oom", "oom_kill", "oom_group_kill")):
        raise ValueError("cgroup OOM event recorded")
    return {
        "schema_version": 1,
        "status": "PASS",
        "protocol_id": manifest["protocol_id"],
        "nm": nm,
        "endpoint_pair": endpoint,
        "source_commit": manifest["source_commit"],
        "source_tree_sha256": manifest["source_tree_sha256"],
        "operator_contract_sha256": manifest["operator_contract_sha256"],
        "generator_contract_sha256": manifest["generator_contract_sha256"],
        "deployment": deployment,
        "runtime_provenance": {
            "hostname": provenance["hostname"], "slurm_job_id": provenance["slurm_job_id"],
            "producer_pid": int(provenance["producer_pid"]), "julia_version": provenance["julia_version"],
            "fuzzified_version": provenance["fuzzified_version"], "julia_threads": int(provenance["julia_threads"]),
        },
        "manifest_sha256": sha256(args.manifest),
        "scientific_output_sha256": output_hashes,
        "signed_k2_mode_count": mode_count,
        "time_v": {**time_v, "elapsed_seconds": elapsed,
                   "cpu_efficiency": float(time_v["cpu_percent"]) / (100.0 * threads)},
        "cgroup_peak_bytes": cgroup_peak,
        "allocated_mem_bytes": args.allocated_mem_bytes,
        "allocated_time_seconds": args.allocated_time_seconds,
        "pilot_start": start,
        "pilot_end": end,
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--time-v", type=Path, required=True)
    parser.add_argument("--pilot-start", type=Path, required=True)
    parser.add_argument("--pilot-end", type=Path, required=True)
    parser.add_argument("--allocated-mem-bytes", type=int, required=True)
    parser.add_argument("--allocated-time-seconds", type=int, required=True)
    args = parser.parse_args(argv)
    if args.allocated_mem_bytes <= 0 or args.allocated_time_seconds <= 0:
        parser.error("allocated memory/time must be positive")
    report = args.output.with_name(args.output.name + ".validation.json")
    success = args.output.with_name(args.output.name + ".SUCCESS")
    if report.exists() or success.exists():
        print("ERROR: create-only validation output exists")
        return 2
    try:
        payload = validate(args)
    except (OSError, KeyError, ValueError, tomllib.TOMLDecodeError) as exc:
        payload = {"schema_version": 1, "status": "FAIL", "error": str(exc)}
        report.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"ERROR: {exc}")
        return 2
    report.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    success.write_text("PASS\n", encoding="utf-8")
    print(f"PASS N={payload['nm']} endpoint={payload['endpoint_pair']} modes={payload['signed_k2_mode_count']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
