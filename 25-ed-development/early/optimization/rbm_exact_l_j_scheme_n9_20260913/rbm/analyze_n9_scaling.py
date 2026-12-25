#!/usr/bin/env python3
"""Summarize the immutable c1/c2/c4/c5 N=9 exact-L scaling results."""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
import re
import statistics
import sys
import tomllib
from dataclasses import dataclass
from pathlib import Path


VARIANTS = ("c1", "c2", "c4", "c5")
REPLICATES = ("r1", "r2", "r3")
EXPECTED_CONCURRENCY = {"c1": 1, "c2": 2, "c4": 4, "c5": 5}
EXPECTED_REQUESTED_GIB = {"c1": 6.0, "c2": 8.0, "c4": 12.0, "c5": 12.0}
CAMPAIGN = "dqcp_exactl_n9_scaling_20260914_v1"
IMPLEMENTATION_COMMIT = "8d961efa34028d2b11c929dbce3fd794d81a4e55"
# These are the immutable *executed deployment* hashes.  The checkout wrapper
# may later gain receipt-only fixes without retroactively changing this run.
EXPECTED_SOURCE_SHA256 = {
    "clusterseu_exact_l_n9_scaling.slurm.sh":
        "f382396855966dd3ef3bb18c2cdd901286822945028096b7f121497a5d2dd2dc",
    "rbm/exact_l_n9_minimal_ec.jl":
        "46da8699ae445d34370ea802051fb48e9ae802ce4804becf84f1e5f1ee952b60",
    "rbm/FourTowerCompactRBMAdapter.jl":
        "7bd4dee4295211240dd7009fecd810c5a88cd1137a723a020c7993eff3439332",
    "rbm/FourTowerRBMAdapter.jl":
        "628edd449dece5c69fb255bad64db92e0c18b14d193213bc5d5b30dcf3406cf5",
    "rbm/RBMCore.jl":
        "723d662d8192f9573cea61987329b788481dd6784b936cb721a77ccc77fecb38",
    "exact_l_backend/FourTowerDQCP.jl":
        "7612ae121dc5135ea7b97ac74e5875722c1a7082b87043db374305a04a3b896b",
    "exact_l_backend/FourTowerCD8.jl":
        "fbf3f31b2d5afedc543d3997d5faa6771fb3a07ad2764030070b708e3a495f54",
    "exact_l_backend/CD8_STATUS.md":
        "1a1c47e483dea5370a3852a2bea56c95025a10ff39339d2d9fbbd1ab131da4f5",
    "project/Project.toml":
        "906491b9a4c59e98a52164d177d81881e83320708455fa296b5aaa621e6d3514",
    "project/Manifest.toml":
        "228112484b05f8c6b640bcd55a760b326263a76f82f3c331d4fae4af5e79a92d",
}


@dataclass(frozen=True)
class Row:
    variant: str
    replicate: str
    job_id: str
    node: str
    concurrency: int
    physics_pass: bool
    backend_build_s: float
    runner_wall_s: float
    workload_wall_s: float
    exact_phase_wall_s: float
    exact_wall_sum_s: float
    process_cpu_s: float
    workload_cpu_s: float
    phase_cpu_to_wall: float
    peak_rss_bytes: int
    backend_native_bytes: int
    warmed_matvec_allocated_bytes: int
    requested_gib: float
    max_energy_error: float
    worst_residual: float
    subspace_fidelity: float
    path: Path

    @property
    def workload_cpu_utilization(self) -> float:
        return self.workload_cpu_s / (self.workload_wall_s * self.concurrency)

    @property
    def peak_gib(self) -> float:
        return self.peak_rss_bytes / 2**30

    @property
    def memory_request_utilization(self) -> float:
        return self.peak_gib / self.requested_gib


def require(table: dict, section: str, key: str):
    try:
        return table[section][key]
    except KeyError as exc:
        raise ValueError(f"missing [{section}] {key}") from exc


def parse_key_values(path: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            result[key.strip()] = value.strip()
    return result


def receipt(result_dir: Path, suffix: str) -> Path:
    matches = sorted(result_dir.glob(f"*{suffix}"))
    if len(matches) != 1:
        raise ValueError(
            f"{result_dir}: expected one *{suffix} receipt, found {len(matches)}"
        )
    return matches[0]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_result_hashes(result_dir: Path) -> None:
    manifest = result_dir / "SHA256SUMS"
    entries = manifest.read_text(encoding="utf-8").splitlines()
    if len(entries) != 4:
        raise ValueError(f"{manifest}: expected four result hashes")
    for line in entries:
        digest, name = line.split(maxsplit=1)
        target = result_dir / name.lstrip(" *")
        if sha256(target) != digest:
            raise ValueError(f"{target}: result hash mismatch")


def verify_control_hashes(path: Path) -> str:
    entries: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        digest, name = line.split(maxsplit=1)
        normalized = name.lstrip(" *").replace("\\", "/")
        entries[normalized] = digest
    for suffix, expected in EXPECTED_SOURCE_SHA256.items():
        matches = [digest for name, digest in entries.items() if name.endswith(suffix)]
        if matches != [expected]:
            raise ValueError(f"{path}: missing or wrong source hash for {suffix}")
    if len(entries) != len(EXPECTED_SOURCE_SHA256):
        raise ValueError(f"{path}: unexpected control-manifest entry count")
    return sha256(path)


def raw_collection_files(root: Path) -> list[Path]:
    files: list[Path] = []
    for variant in VARIANTS:
        for replicate in REPLICATES:
            files.extend(
                path for path in (root / f"{variant}_{replicate}").iterdir()
                if path.is_file()
            )
    return sorted(files, key=lambda path: path.relative_to(root).as_posix())


def verify_collection_manifest(root: Path, manifest: Path) -> None:
    recorded: dict[str, str] = {}
    for line in manifest.read_text(encoding="utf-8").splitlines():
        digest, name = line.split(maxsplit=1)
        recorded[name.lstrip(" *")] = digest
    current = {
        path.relative_to(root).as_posix(): sha256(path)
        for path in raw_collection_files(root)
    }
    if recorded != current:
        raise ValueError(f"{manifest}: raw collection manifest mismatch")


def write_collection_manifest(root: Path, manifest: Path) -> None:
    lines = [
        f"{sha256(path)}  {path.relative_to(root).as_posix()}"
        for path in raw_collection_files(root)
    ]
    manifest.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_scontrol(path: Path) -> tuple[str, str, int, float]:
    text = path.read_text(encoding="utf-8")
    job = re.search(r"\bJobId=(\d+)\b", text)
    node = re.search(r"\bNodeList=(\S+)", text)
    request = re.search(r"\bReqTRES=.*?cpu=(\d+),mem=([0-9.]+)([KMGTP])", text)
    if not (job and node and request):
        raise ValueError(f"{path}: incomplete Slurm identity/resource receipt")
    scale = {"K": 2**-20, "M": 2**-10, "G": 1.0, "T": 2**10, "P": 2**20}
    requested_gib = float(request.group(2)) * scale[request.group(3)]
    return job.group(1), node.group(1), int(request.group(1)), requested_gib


def load_row(root: Path, variant: str, replicate: str) -> tuple[Row, str]:
    result_dir = root / f"{variant}_{replicate}"
    path = result_dir / "summary.toml"
    with path.open("rb") as stream:
        data = tomllib.load(stream)
    verify_result_hashes(result_dir)
    control_path = receipt(result_dir, ".control.sha256")
    environment_path = receipt(result_dir, ".environment.txt")
    scontrol_path = receipt(result_dir, ".scontrol.txt")
    stdout_path = receipt(result_dir, ".out")
    stderr_path = receipt(result_dir, ".err")
    control_digest = verify_control_hashes(control_path)
    environment = parse_key_values(environment_path)
    job_id, node, requested_cpus, requested_gib = parse_scontrol(
        scontrol_path
    )
    expected_concurrency = EXPECTED_CONCURRENCY[variant]
    expected_environment = {
        "branch": "codex/dqcp-fuzzy-sphere-extensions-n9-memory",
        "implementation_commit": IMPLEMENTATION_COMMIT,
        "campaign": CAMPAIGN,
        "variant": variant,
        "replicate": replicate,
        "slurm_job_id": job_id,
        "allocated_cpus": str(expected_concurrency),
        "effective_julia_threads": str(expected_concurrency),
        "effective_blas_threads": "1",
        "max_concurrent_solves": str(expected_concurrency),
    }
    for key, expected in expected_environment.items():
        if environment.get(key) != expected:
            raise ValueError(
                f"{environment_path}: {key}={environment.get(key)!r}, "
                f"expected {expected!r}"
            )
    if requested_cpus != expected_concurrency:
        raise ValueError(f"{result_dir}: Slurm requested {requested_cpus} CPUs")
    if requested_gib != EXPECTED_REQUESTED_GIB[variant]:
        raise ValueError(f"{result_dir}: Slurm requested {requested_gib} GiB")
    stdout = stdout_path.read_text(encoding="utf-8")
    expected_pass = (
        f"PASS variant={variant} replicate={replicate} "
        f"concurrency={expected_concurrency}"
    )
    if expected_pass not in stdout:
        raise ValueError(f"{stdout_path}: missing PASS receipt")
    if stderr_path.read_bytes():
        raise ValueError(f"{stderr_path}: non-empty stderr")
    schema = require(data, "identity", "schema_version")
    if schema != "exact-l-n9-compact-rbm-ec-v6":
        raise ValueError(f"{path}: unexpected schema {schema!r}")
    concurrency = int(require(data, "solve_parallelism", "configured_max_concurrent_tasks"))
    if concurrency != expected_concurrency:
        raise ValueError(
            f"{path}: concurrency {concurrency} != {expected_concurrency}"
        )
    if int(require(data, "identity", "basis_dimension")) != 14_238:
        raise ValueError(f"{path}: wrong compact dimension")
    physics_pass = bool(require(data, "gates", "physics_pass"))
    return Row(
        variant=variant,
        replicate=replicate,
        job_id=job_id,
        node=node,
        concurrency=concurrency,
        physics_pass=physics_pass,
        backend_build_s=float(require(data, "timing_seconds", "backend_build_wall")),
        runner_wall_s=float(require(data, "timing_seconds", "total_runner_wall_from_script_entry")),
        workload_wall_s=float(require(data, "timing_seconds", "total_workload_wall")),
        exact_phase_wall_s=float(require(data, "timing_seconds", "exact_solve_concurrent_phase_wall")),
        exact_wall_sum_s=float(require(data, "timing_seconds", "exact_solve_attempts_wall_sum")),
        process_cpu_s=float(require(data, "resources", "process_cpu_seconds_from_process_start")),
        workload_cpu_s=float(require(data, "resources", "workload_process_cpu_seconds")),
        phase_cpu_to_wall=float(require(data, "timing_seconds", "exact_solve_phase_cpu_to_wall_ratio")),
        peak_rss_bytes=int(require(data, "memory_bytes", "peak_rss_final")),
        backend_native_bytes=int(require(data, "memory_bytes", "backend_native_summarysize")),
        warmed_matvec_allocated_bytes=int(
            require(data, "memory_bytes", "warmed_affine_matvec_allocated_bytes")
        ),
        requested_gib=requested_gib,
        max_energy_error=float(require(data, "diagnostics", "query_max_energy_absolute_error")),
        worst_residual=float(require(data, "diagnostics", "query_ec_worst_direct_normalized_residual")),
        subspace_fidelity=float(require(data, "diagnostics", "four_state_subspace_fidelity")),
        path=path,
    ), control_digest


def validate(rows: list[Row], control_digests: list[str]) -> None:
    if len({row.job_id for row in rows}) != len(rows):
        raise ValueError("Slurm job ids are not unique")
    if len({row.node for row in rows}) != 1:
        raise ValueError("performance campaign is not on one matched node")
    if len(set(control_digests)) != 1:
        raise ValueError("control manifests differ across campaign jobs")
    if not all(row.physics_pass for row in rows):
        failed = ", ".join(row.variant for row in rows if not row.physics_pass)
        raise ValueError(f"physics gate failed for {failed}")
    if max(row.max_energy_error for row in rows) > 1.0e-7:
        raise ValueError("energy-error gate failed")
    if max(row.worst_residual for row in rows) > 1.0e-8:
        raise ValueError("residual gate failed")
    if min(row.subspace_fidelity for row in rows) < 1.0 - 1.0e-8:
        raise ValueError("subspace-fidelity gate failed")
    for row in rows:
        values = (
            row.runner_wall_s,
            row.backend_build_s,
            row.workload_wall_s,
            row.exact_phase_wall_s,
            row.exact_wall_sum_s,
            row.process_cpu_s,
            row.workload_cpu_s,
            row.phase_cpu_to_wall,
            row.peak_gib,
            float(row.backend_native_bytes),
            float(row.warmed_matvec_allocated_bytes),
        )
        if not all(math.isfinite(value) and value > 0 for value in values):
            raise ValueError(f"{row.path}: non-positive or non-finite telemetry")


def write_csv(path: Path, rows: list[Row]) -> None:
    baseline_runner = statistics.median(
        row.runner_wall_s for row in rows if row.variant == "c1"
    )
    baseline_phase = statistics.median(
        row.exact_phase_wall_s for row in rows if row.variant == "c1"
    )
    baseline_rss = statistics.median(
        row.peak_gib for row in rows if row.variant == "c1"
    )
    fields = (
        "variant",
        "replicate",
        "job_id",
        "node",
        "concurrency",
        "backend_build_s",
        "runner_wall_s",
        "runner_speedup_vs_c1",
        "exact_phase_wall_s",
        "exact_phase_speedup_vs_c1",
        "exact_phase_cpu_to_wall",
        "exact_phase_cpu_utilization",
        "process_cpu_s",
        "workload_cpu_utilization",
        "peak_rss_gib",
        "backend_native_gib",
        "warmed_matvec_allocated_gib",
        "peak_rss_ratio_vs_c1",
        "requested_memory_gib",
        "memory_request_utilization",
        "max_energy_error",
        "worst_ec_residual",
        "subspace_fidelity",
        "physics_pass",
    )
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    "variant": row.variant,
                    "replicate": row.replicate,
                    "job_id": row.job_id,
                    "node": row.node,
                    "concurrency": row.concurrency,
                    "backend_build_s": row.backend_build_s,
                    "runner_wall_s": row.runner_wall_s,
                    "runner_speedup_vs_c1": baseline_runner / row.runner_wall_s,
                    "exact_phase_wall_s": row.exact_phase_wall_s,
                    "exact_phase_speedup_vs_c1": baseline_phase / row.exact_phase_wall_s,
                    "exact_phase_cpu_to_wall": row.phase_cpu_to_wall,
                    "exact_phase_cpu_utilization":
                        row.phase_cpu_to_wall / row.concurrency,
                    "process_cpu_s": row.process_cpu_s,
                    "workload_cpu_utilization": row.workload_cpu_utilization,
                    "peak_rss_gib": row.peak_gib,
                    "backend_native_gib": row.backend_native_bytes / 2**30,
                    "warmed_matvec_allocated_gib":
                        row.warmed_matvec_allocated_bytes / 2**30,
                    "peak_rss_ratio_vs_c1": row.peak_gib / baseline_rss,
                    "requested_memory_gib": row.requested_gib,
                    "memory_request_utilization": row.memory_request_utilization,
                    "max_energy_error": row.max_energy_error,
                    "worst_ec_residual": row.worst_residual,
                    "subspace_fidelity": row.subspace_fidelity,
                    "physics_pass": row.physics_pass,
                }
            )


def write_markdown(path: Path, rows: list[Row]) -> None:
    grouped = {
        variant: [row for row in rows if row.variant == variant]
        for variant in VARIANTS
    }
    baseline_runner = statistics.median(
        row.runner_wall_s for row in grouped["c1"]
    )
    baseline_phase = statistics.median(
        row.exact_phase_wall_s for row in grouped["c1"]
    )
    baseline_rss = statistics.median(row.peak_gib for row in grouped["c1"])
    def interval(values: list[float], digits: int = 3) -> str:
        middle = statistics.median(values)
        return f"{middle:.{digits}f} [{min(values):.{digits}f}, {max(values):.{digits}f}]"

    lines = [
        "# N=9 exact-L bounded-concurrency scaling",
        "",
        "All rows use the same 14,238-dimensional `C+ W+++`, `q1=q2=0`, "
        "`L=0` calculation and must pass the saved physics gates.",
        "",
        "Values are median `[min, max]` over three independent processes.",
        "",
        "| Variant | CPUs / concurrency | Runner wall (s) | Speedup | Exact phase (s) | Phase speedup | Peak RSS (GiB) | RSS ratio | CPU allocation use | Memory request use |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for variant in VARIANTS:
        group = grouped[variant]
        concurrency = group[0].concurrency
        runner_wall = statistics.median(row.runner_wall_s for row in group)
        phase_wall = statistics.median(row.exact_phase_wall_s for row in group)
        peak_rss = statistics.median(row.peak_gib for row in group)
        cpu_use = statistics.median(row.workload_cpu_utilization for row in group)
        memory_use = statistics.median(
            row.memory_request_utilization for row in group
        )
        lines.append(
            "| {variant} | {c} | {wall} | {speed:.3f}x | "
            "{phase} | {phase_speed:.3f}x | {rss} | {rss_ratio:.3f}x | "
            "{cpu:.1%} | {memory:.1%} |".format(
                variant=variant,
                c=concurrency,
                wall=interval([row.runner_wall_s for row in group]),
                speed=baseline_runner / runner_wall,
                phase=interval([row.exact_phase_wall_s for row in group]),
                phase_speed=baseline_phase / phase_wall,
                rss=interval([row.peak_gib for row in group]),
                rss_ratio=peak_rss / baseline_rss,
                cpu=cpu_use,
                memory=memory_use,
            )
        )
    lines.extend(
        [
            "",
            "`CPU allocation use` is workload process CPU divided by the matched workload wall "
            "and requested CPUs. It includes the currently serial backend-build phase. "
            "`Memory request use` uses Slurm `ReqTRES` and `Sys.maxrss`; it is not a "
            "replacement for scheduler MaxRSS when accounting is available.",
            "All twelve jobs ran on `{}` with one authenticated source-control manifest.".format(
                rows[0].node
            ),
            "Backend-build wall across all jobs: `{}` s. Retained native backend: `{}` GiB. "
            "One warmed affine matvec still allocates `{}` GiB; this identifies grouped "
            "BlockLazy plus compact lift/restrict workspace reuse as remaining work.".format(
                interval([row.backend_build_s for row in rows]),
                interval([row.backend_native_bytes / 2**30 for row in rows]),
                interval([row.warmed_matvec_allocated_bytes / 2**30 for row in rows]),
            ),
            "For c5, the exact phase process-CPU/wall ratio is `{:.3f}` "
            "({:.1%} of five requested CPUs); whole-workload allocation use falls to "
            "about 39% because backend construction is serial.".format(
                statistics.median(row.phase_cpu_to_wall for row in grouped["c5"]),
                statistics.median(row.phase_cpu_to_wall for row in grouped["c5"]) / 5,
            ),
            "",
            "Physics envelope: maximum energy error `{:.3e}`, maximum EC residual `{:.3e}`, "
            "minimum four-state fidelity `{:.16f}`.".format(
                max(row.max_energy_error for row in rows),
                max(row.worst_residual for row in rows),
                min(row.subspace_fidelity for row in rows),
            ),
        ]
    )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args(argv: list[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "root",
        type=Path,
        help="directory containing c1/c2/c4/c5 result subdirectories",
    )
    parser.add_argument("--csv", type=Path, default=None)
    parser.add_argument("--markdown", type=Path, default=None)
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(sys.argv[1:] if argv is None else argv)
    manifest_path = args.root / "COLLECTION_SHA256SUMS"
    if manifest_path.exists():
        verify_collection_manifest(args.root, manifest_path)
    loaded = [
        load_row(args.root, variant, replicate)
        for variant in VARIANTS
        for replicate in REPLICATES
    ]
    rows = [item[0] for item in loaded]
    control_digests = [item[1] for item in loaded]
    validate(rows, control_digests)
    write_collection_manifest(args.root, manifest_path)
    csv_path = args.csv or args.root / "scaling_summary.csv"
    markdown_path = args.markdown or args.root / "SCALING_REPORT.md"
    write_csv(csv_path, rows)
    write_markdown(markdown_path, rows)
    print(
        f"PASS manifest={manifest_path} csv={csv_path} markdown={markdown_path}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
