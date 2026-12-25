#!/usr/bin/env python3
from __future__ import annotations
import argparse
import pathlib
import re
import sys


SCHEMA = "dqcp-n10-heavy-runtime-memory-benchmark/20260906-v2"
PROFILES = {
    "single48": (1, 48),
    "single128": (1, 128),
    "single256": (1, 256),
    "dual128": (2, 128),
}


def parse_metadata(path: pathlib.Path) -> dict[str, str]:
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or lines[0] != "key\tvalue":
        raise ValueError(f"invalid metadata header: {path}")
    result: dict[str, str] = {}
    for line in lines[1:]:
        key, value = line.split("\t", 1)
        if key in result:
            raise ValueError(f"duplicate metadata key {key}: {path}")
        result[key] = value
    return result


def expand_cpu_list(value: str) -> set[int]:
    result: set[int] = set()
    for item in value.replace(" ", ",").split(","):
        if not item:
            continue
        if "-" in item:
            start, end = (int(part) for part in item.split("-", 1))
            if start > end:
                raise ValueError(f"invalid range: {item}")
            result.update(range(start, end + 1))
        else:
            result.add(int(item))
    return result


def parse_topology(path: pathlib.Path) -> dict[int, tuple[int, int]]:
    lines = [line.split() for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    if not lines or lines[0][:3] != ["CPU", "CORE", "SOCKET"]:
        raise ValueError(f"invalid lscpu topology header: {path}")
    result: dict[int, tuple[int, int]] = {}
    for fields in lines[1:]:
        if len(fields) < 3 or not all(re.fullmatch(r"-?\d+", field) for field in fields[:3]):
            raise ValueError(f"invalid lscpu topology row: {fields}")
        cpu, core, socket = map(int, fields[:3])
        if cpu in result:
            raise ValueError(f"duplicate logical CPU in topology: {cpu}")
        result[cpu] = (socket, core)
    if not result:
        raise ValueError("empty lscpu topology")
    return result


def require_equal(metadata: dict[str, str], key: str, expected: str, path: pathlib.Path) -> None:
    if metadata.get(key) != expected:
        raise ValueError(f"{path}: {key}={metadata.get(key)!r}, expected {expected!r}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-root", required=True)
    parser.add_argument("--profile", choices=sorted(PROFILES), required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    run_root = pathlib.Path(args.run_root).resolve(strict=True)
    output = pathlib.Path(args.out).resolve(strict=False)
    if output.exists() or run_root not in output.parents:
        raise ValueError("postrun output must be a new path below run root")
    expected_processes, expected_threads = PROFILES[args.profile]
    topology = parse_topology(run_root / "lscpu_topology.txt")
    metadata_paths = sorted(run_root.glob("workers/*/runtime_metadata.tsv"))
    if len(metadata_paths) != expected_processes:
        raise ValueError(f"expected {expected_processes} worker metadata files, found {len(metadata_paths)}")

    rows: list[tuple[pathlib.Path, dict[str, str], set[tuple[int, int]]]] = []
    ranks: set[int] = set()
    for path in metadata_paths:
        metadata = parse_metadata(path)
        require_equal(metadata, "schema", SCHEMA, path)
        require_equal(metadata, "profile", args.profile, path)
        require_equal(metadata, "process_count", str(expected_processes), path)
        require_equal(metadata, "omp_threads_per_process", str(expected_threads), path)
        require_equal(metadata, "julia_threads", "1", path)
        require_equal(metadata, "blas_threads_runtime", "1", path)
        require_equal(metadata, "fuzzified_threads_runtime", str(expected_threads), path)
        require_equal(metadata, "OMP_NUM_THREADS", str(expected_threads), path)
        require_equal(metadata, "OPENBLAS_NUM_THREADS", "1", path)
        require_equal(metadata, "MKL_NUM_THREADS", "1", path)
        require_equal(metadata, "OMP_PROC_BIND", "spread", path)
        require_equal(metadata, "OMP_PLACES", "cores", path)
        require_equal(metadata, "OMP_MAX_ACTIVE_LEVELS", "1", path)
        rank = int(metadata["rank"])
        ranks.add(rank)
        if not (path.parent / "WORKER_COMPLETE").is_file():
            raise ValueError(f"missing WORKER_COMPLETE beside {path}")
        cpu_allowed = expand_cpu_list(metadata.get("Cpus_allowed_list", ""))
        unknown_cpus = cpu_allowed - topology.keys()
        if unknown_cpus:
            raise ValueError(f"{path}: allowed CPUs absent from topology: {sorted(unknown_cpus)}")
        physical_cores = {topology[cpu] for cpu in cpu_allowed}
        if len(physical_cores) < expected_threads:
            raise ValueError(f"{path}: fewer unique physical cores than OpenMP threads")
        if not metadata.get("Mems_allowed_list", ""):
            raise ValueError(f"{path}: missing memory-node affinity")
        rows.append((path, metadata, physical_cores))
    if ranks != set(range(expected_processes)):
        raise ValueError(f"worker ranks are not contiguous: {sorted(ranks)}")

    if args.profile == "dual128":
        by_rank = {int(row["rank"]): (row, cores) for _, row, cores in rows}
        metadata0, cores0 = by_rank[0]
        metadata1, cores1 = by_rank[1]
        if cores0 & cores1:
            raise ValueError("dual128 physical-core affinity overlaps across ranks")
        membind0 = expand_cpu_list(metadata0.get("numactl_membind", ""))
        membind1 = expand_cpu_list(metadata1.get("numactl_membind", ""))
        if not membind0 or not membind1 or membind0 & membind1:
            raise ValueError("dual128 numactl memory binding is missing or overlaps across ranks")
        if metadata0["sector"] != "-1" or metadata1["sector"] != "+1":
            raise ValueError("dual128 rank-to-sector assignment mismatch")

    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("x", encoding="utf-8", newline="\n") as handle:
        handle.write("schema\trecord\tprofile\trank\tphysical_core_count\tphysical_cores\tmembind\tstatus\n")
        handle.write(f"{SCHEMA}\tsummary\t{args.profile}\t\t\t\t\tPASS\n")
        for _, metadata, cores in sorted(rows, key=lambda item: int(item[1]["rank"])):
            core_text = ",".join(f"{socket}:{core}" for socket, core in sorted(cores))
            handle.write(f"{SCHEMA}\trank\t{args.profile}\t{metadata['rank']}\t{len(cores)}\t"
                         f"{core_text}\t{metadata.get('numactl_membind', '')}\tPASS\n")
    (output.parent / "POSTRUN_GATE_PASS").write_text(SCHEMA + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"postrun gate failed: {exc}", file=sys.stderr)
        raise SystemExit(2)
