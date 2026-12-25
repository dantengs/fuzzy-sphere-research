#!/usr/bin/env python3
"""Frozen contract for the N=10 K-dagger-K threshold robustness scan."""

from __future__ import annotations

import csv
import hashlib
import math
from pathlib import Path

MODEL_ID = "so5_dqcp_sp4_half_filled"
NM = 10
SCHEMA = "dqcp-n10-kk-threshold-scan/v1"
COUNT_EPS = 1.0e-12
BASELINE_THRESHOLD = 0.25
LOCAL_HALF_WIDTH = 0.05
THRESHOLDS = (
    0.001, 0.005, 0.01, 0.025, 0.05, 0.075, 0.10, 0.125, 0.15,
    0.175, 0.20, 0.225, 0.25, 0.275, 0.30, 0.325, 0.35, 0.40,
    0.45, 0.50, 0.60, 0.75, 1.00,
)
EXPECTED_HASHES = {
    "channel_diagnostics.csv": "a4bf854125287fa06ce04a98677d9397da1dc55ee77440c062a1c1d462492a71",
    "k2_modes.csv": "e390a26f6b360d3094fe8019b744e4231644a1a246f0efd90affe4037458277d",
}
CHANNELS = (
    ("n10_ch_0012", "n10_pair_17_18"),
    ("n10_ch_0017", "n10_pair_15_16"),
    ("n10_ch_0022", "n10_pair_13_14"),
    ("n10_ch_0024", "n10_pair_13_14"),
    ("n10_ch_0025", "n10_pair_13_14"),
    ("n10_ch_0030", "n10_pair_09_10"),
    ("n10_ch_0039", "n10_pair_07_08"),
    ("n10_ch_0041", "n10_pair_07_08"),
    ("n10_ch_0061", "n10_pair_01_02"),
)
CHANNEL_IDS = tuple(item[0] for item in CHANNELS)
SHARD_BY_CHANNEL = dict(CHANNELS)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def cgroup_metrics() -> dict[str, object]:
    """Read cgroup-v2 memory/swap/OOM evidence without external commands."""
    result: dict[str, object] = {
        "cgroup_available": False,
        "cgroup_memory_current_bytes": None,
        "cgroup_memory_peak_bytes": None,
        "cgroup_swap_current_bytes": None,
        "cgroup_swap_peak_bytes": None,
        "cgroup_oom_events": None,
        "cgroup_oom_kill_events": None,
    }
    try:
        relative = None
        for line in Path("/proc/self/cgroup").read_text(encoding="utf-8").splitlines():
            parts = line.split(":", 2)
            if len(parts) == 3 and parts[0] == "0":
                relative = parts[2]
                break
        if not relative or relative == "/":
            return result
        root = Path("/sys/fs/cgroup") / relative.lstrip("/")

        def read_int(name: str) -> int | None:
            path = root / name
            if not path.is_file():
                return None
            raw = path.read_text(encoding="ascii").strip()
            return int(raw) if raw.isdigit() else None

        events: dict[str, int] = {}
        events_path = root / "memory.events"
        if events_path.is_file():
            for line in events_path.read_text(encoding="ascii").splitlines():
                key, value = line.split()
                events[key] = int(value)
        result.update({
            "cgroup_available": (root / "memory.current").is_file(),
            "cgroup_memory_current_bytes": read_int("memory.current"),
            "cgroup_memory_peak_bytes": read_int("memory.peak"),
            "cgroup_swap_current_bytes": read_int("memory.swap.current"),
            "cgroup_swap_peak_bytes": read_int("memory.swap.peak"),
            "cgroup_oom_events": events.get("oom"),
            "cgroup_oom_kill_events": events.get("oom_kill"),
        })
    except (OSError, UnicodeError, ValueError):
        return result
    return result


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def as_bool(raw: str) -> bool:
    return str(raw).strip().lower() == "true"


def count_at(values: list[float], threshold: float) -> int:
    # This is exactly the production contract:
    # count(value -> value <= threshold + 1e-12, values).
    return sum(value <= threshold + COUNT_EPS for value in values)


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def _expected_gap(values: list[float]) -> float:
    below = [value for value in values if value <= BASELINE_THRESHOLD + COUNT_EPS]
    above = [value for value in values if value > BASELINE_THRESHOLD + COUNT_EPS]
    if not above:
        return math.inf
    return min(above) - (max(below) if below else 0.0)


def load_validated_inputs(
    baseline_root: Path,
    expected_hashes: dict[str, str] | None = None,
) -> tuple[dict[str, dict[str, str]], dict[str, list[dict[str, str]]], dict[str, str]]:
    merged = baseline_root / "merged"
    paths = {
        "channel_diagnostics.csv": merged / "channel_diagnostics.csv",
        "k2_modes.csv": merged / "k2_modes.csv",
    }
    expected = EXPECTED_HASHES if expected_hashes is None else expected_hashes
    actual: dict[str, str] = {}
    for name, path in paths.items():
        _require(path.is_file(), f"missing frozen input: {path}")
        actual[name] = sha256_file(path)
        _require(actual[name] == expected[name], f"input hash mismatch: {name}")

    diagnostics_all = read_csv(paths["channel_diagnostics.csv"])
    diagnostics_n10 = [row for row in diagnostics_all if int(row["nm"]) == NM]
    _require(len(diagnostics_n10) == 61, "N=10 diagnostic row count is not 61")
    _require(len({row["channel_id"] for row in diagnostics_n10}) == 61,
             "duplicate N=10 diagnostic channel")
    sensitive = {row["channel_id"] for row in diagnostics_n10
                 if as_bool(row["threshold_sensitive"])}
    _require(sensitive == set(CHANNEL_IDS), "threshold-sensitive whitelist mismatch")
    diagnostics = {row["channel_id"]: row for row in diagnostics_n10
                   if row["channel_id"] in sensitive}

    for channel_id in CHANNEL_IDS:
        row = diagnostics[channel_id]
        _require(row["model_id"] == MODEL_ID, f"model mismatch: {channel_id}")
        _require(row["shard_id"] == SHARD_BY_CHANNEL[channel_id],
                 f"shard mismatch: {channel_id}")
        _require(row["status"] == "PASS", f"diagnostic not PASS: {channel_id}")
        _require(as_bool(row["cutoff_closed"]), f"cutoff open: {channel_id}")
        _require(not as_bool(row["eigensolver_cutoff_sensitive"]),
                 f"eigensolver cutoff sensitive: {channel_id}")
        _require(int(row["nested50_missing_source_count"]) == 0,
                 f"nested50 missing source: {channel_id}")
        _require(float(row["nested50_max_projector_weight_difference"]) <= 1.0e-12,
                 f"nested50 projector drift: {channel_id}")

    modes_all = read_csv(paths["k2_modes.csv"])
    modes: dict[str, list[dict[str, str]]] = {channel_id: [] for channel_id in CHANNEL_IDS}
    for row in modes_all:
        if int(row["nm"]) == NM and row["channel_id"] in modes:
            modes[row["channel_id"]].append(row)

    for channel_id in CHANNEL_IDS:
        rows = sorted(modes[channel_id], key=lambda row: int(row["mode_index"]))
        modes[channel_id] = rows
        values = [float(row["k2"]) for row in rows]
        diag = diagnostics[channel_id]
        _require(len(rows) == int(diag["source_state_count"]),
                 f"K2 mode/source-state mismatch: {channel_id}")
        _require([int(row["mode_index"]) for row in rows] == list(range(1, len(rows) + 1)),
                 f"non-contiguous mode indices: {channel_id}")
        _require(all(row["model_id"] == MODEL_ID and int(row["nm"]) == NM
                     and row["shard_id"] == SHARD_BY_CHANNEL[channel_id] for row in rows),
                 f"K2 mode identity mismatch: {channel_id}")
        _require(all(math.isfinite(value) for value in values),
                 f"nonfinite K2 mode: {channel_id}")
        _require(min(values, default=0.0) >= -1.0e-10,
                 f"negative K2 mode: {channel_id}")
        _require(values == sorted(values), f"unsorted K2 modes: {channel_id}")
        for label, threshold in (("t0p10", 0.10), ("t0p25", 0.25), ("t0p50", 0.50)):
            _require(count_at(values, threshold) == int(diag[f"threshold_count_{label}"]),
                     f"production threshold count mismatch: {channel_id}/{label}")
        observed_gap = float(diag["threshold_gap_t0p25"])
        expected_gap = _expected_gap(values)
        _require((math.isinf(observed_gap) and math.isinf(expected_gap)) or
                 math.isclose(observed_gap, expected_gap, rel_tol=1.0e-12, abs_tol=1.0e-12),
                 f"production threshold gap mismatch: {channel_id}")
    return diagnostics, modes, actual


def derive_channel_summary(
    channel_id: str,
    diagnostic: dict[str, str],
    mode_rows: list[dict[str, str]],
) -> tuple[dict[str, object], list[dict[str, object]]]:
    values = [float(row["k2"]) for row in mode_rows]
    baseline_count = count_at(values, BASELINE_THRESHOLD)
    below = [value for value in values if value <= BASELINE_THRESHOLD + COUNT_EPS]
    above = [value for value in values if value > BASELINE_THRESHOLD + COUNT_EPS]
    lower = max(below) if below else 0.0
    upper = min(above) if above else None
    lower_margin = BASELINE_THRESHOLD - lower
    upper_margin = None if upper is None else upper - BASELINE_THRESHOLD
    nearest_margin = lower_margin if upper_margin is None else min(lower_margin, upper_margin)
    local_counts = [count_at(values, threshold) for threshold in (0.20, 0.25, 0.30)]
    local_robust = nearest_margin + COUNT_EPS >= LOCAL_HALF_WIDTH and len(set(local_counts)) == 1
    status = "PASS" if local_robust else "WARN"
    disposition = "local_threshold_plateau" if local_robust else "threshold_policy_sensitive"
    summary: dict[str, object] = {
        "schema_version": SCHEMA,
        "model_id": MODEL_ID,
        "nm": NM,
        "channel_id": channel_id,
        "shard_id": diagnostic["shard_id"],
        "so5_rep": int(diagnostic["so5_rep"]),
        "spin": int(diagnostic["spin"]),
        "parity": diagnostic["parity"],
        "source_state_count": int(diagnostic["source_state_count"]),
        "target_state_count": int(diagnostic["target_state_count"]),
        "baseline_threshold": BASELINE_THRESHOLD,
        "baseline_count": baseline_count,
        "plateau_lower_breakpoint": lower,
        "plateau_upper_breakpoint": upper,
        "plateau_upper_unbounded": upper is None,
        "lower_margin": lower_margin,
        "upper_margin": upper_margin,
        "nearest_breakpoint_margin": nearest_margin,
        "local_window_lower": BASELINE_THRESHOLD - LOCAL_HALF_WIDTH,
        "local_window_upper": BASELINE_THRESHOLD + LOCAL_HALF_WIDTH,
        "local_window_counts": local_counts,
        "eigensolver_convergence": "converged",
        "threshold_robustness_status": status,
        "scientific_disposition": disposition,
        "wide_threshold_sensitive": True,
        "heavy_ed_required": False,
    }
    scan = []
    for threshold in THRESHOLDS:
        count = count_at(values, threshold)
        scan.append({
            "schema_version": SCHEMA,
            "model_id": MODEL_ID,
            "nm": NM,
            "channel_id": channel_id,
            "threshold": threshold,
            "primary_mode_count": count,
            "delta_count_from_t0p25": count - baseline_count,
            "same_as_t0p25": count == baseline_count,
        })
    return summary, scan
