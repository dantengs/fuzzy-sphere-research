#!/usr/bin/env python3
"""Fail-closed plan/shard validation for the finite DQCP full-spectrum KK batch."""

from __future__ import annotations
import argparse, csv, hashlib, math, re
from collections import defaultdict
from pathlib import Path

PLAN_SCHEMA = "dqcp-full-spectrum-kk-plan/v1"
RUN_SCHEMA = "dqcp-full-spectrum-kk/v1"
MODEL = "so5_dqcp_sp4_half_filled"
THRESHOLDS = (0.1, 0.25, 0.5)


def rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        result = list(csv.DictReader(handle))
    if not result:
        raise ValueError(f"empty table: {path}")
    return result


def sha(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def finite(raw: str) -> float:
    value = float(raw)
    if not math.isfinite(value):
        raise ValueError(f"nonfinite numeric value: {raw}")
    return value


def truth(raw: str) -> bool:
    if raw.lower() not in {"true", "false"}:
        raise ValueError(f"invalid Boolean: {raw}")
    return raw.lower() == "true"


def meta(path: Path) -> dict[str, str]:
    result = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        key, sep, value = line.partition("=")
        if not sep or key in result:
            raise ValueError(f"malformed metadata: {path}")
        result[key] = value
    return result


def validate_plan(directory: Path) -> dict[str, int]:
    channel = rows(directory / "channel_plan.csv")
    ledger = rows(directory / "level_ledger.csv")
    shards = rows(directory / "shard_plan.csv")
    membership = rows(directory / "physical_multiplet_membership.csv")
    summary = rows(directory / "plan_summary.csv")
    provenance = rows(directory / "input_provenance.csv")
    if len(summary) != 1 or summary[0]["status"] != "READY":
        raise ValueError("plan summary not uniquely READY")
    nm = int(summary[0]["nm"])
    if any(row["schema_version"] != PLAN_SCHEMA or row["model_id"] != MODEL or int(row["nm"]) != nm
           for table in (channel, ledger, shards, membership) for row in table):
        raise ValueError("plan identity mismatch")
    channel_ids = [row["channel_id"] for row in channel]
    if len(channel_ids) != len(set(channel_ids)):
        raise ValueError("duplicate channel id")
    keys = [(row["so5_rep"], int(row["spin"]), row["parity"]) for row in channel]
    if len(keys) != len(set(keys)) or any(p not in {"+", "-"} or not 0 <= s <= 4 for _, s, p in keys):
        raise ValueError("channel coverage is not exact rep/spin/parity")
    shard_ids = [row["shard_id"] for row in shards]
    if len(shard_ids) != len(set(shard_ids)):
        raise ValueError("duplicate shard")
    expected_pairs = {(i, i + 1) for i in range(1, 20, 2)}
    actual_pairs = {(int(row["sector_index_plus"]), int(row["sector_index_minus"])) for row in shards}
    if nm in {9, 10} and actual_pairs != expected_pairs:
        raise ValueError("N9/N10 must preserve canonical ten undirected sector pairs")
    if sorted(int(row["shard_index"]) for row in shards) != list(range(1, len(shards) + 1)):
        raise ValueError("shard indices are not unique contiguous")
    by_channel = {row["channel_id"]: row for row in channel}
    for row in channel:
        mode = row["execution_mode"]
        if mode not in {"compute_gap", "reuse_existing_classified"}:
            raise ValueError("invalid execution mode")
        if mode == "compute_gap" and row["shard_id"] not in shard_ids:
            raise ValueError("computed channel lacks shard")
        if mode == "reuse_existing_classified" and (row["shard_id"] or not row["existing_channel_id"]):
            raise ValueError("reuse channel binding invalid")
        if int(row["target_level_count"]) <= 0:
            raise ValueError("empty planned channel")
        if int(row["explicit_source_copy_count"]) != int(row["target_level_count"]) or \
                abs(finite(row["explicit_source_copy_fraction"]) - 1) > 1e-15:
            raise ValueError("channel does not have a complete common physical-multiplet copy")
    for row in shards:
        selected = [item for item in channel if item["execution_mode"] == "compute_gap" and
                    item["shard_id"] == row["shard_id"]]
        if int(row["channel_count"]) != len(selected) or int(row["target_level_count"]) != sum(
                int(item["target_level_count"]) for item in selected):
            raise ValueError("shard/channel counts disagree")
        heavy = nm == 10 and (int(row["sector_index_plus"]), int(row["sector_index_minus"])) in {
            (5, 6), (15, 16)}
        expected_resource = ("N10_intel_450G" if heavy else "N10_amd_360G" if nm == 10 else
                             "N9_amd_320G" if nm == 9 else
                             {5: "N5_not_in_allowlist", 6: "N6_amd_16G", 7: "N7_amd_48G",
                              8: "N8_amd_192G"}[nm])
        if row["resource_class"] != expected_resource:
            raise ValueError("resource class does not match audited Slurm allocation")
    raw_keys = [row["raw_key"] for row in membership]
    if len(raw_keys) != len(set(raw_keys)):
        raise ValueError("raw_key membership is not unique")
    member_ids = {row["physical_multiplet_id"] for row in membership}
    if member_ids != {row["target_id"] for row in ledger}:
        raise ValueError("membership/ledger physical multiplets differ")
    if len(ledger) != len({row["target_id"] for row in ledger}):
        raise ValueError("duplicate physical target ledger row")
    members_by_id = defaultdict(list)
    for row in membership:
        members_by_id[row["physical_multiplet_id"]].append(row)
    for row in membership:
        if finite(row["energy_spread"]) >= 2e-7 + 1e-18:
            raise ValueError("energy spread gate failed")
        if finite(row["l2_spread"]) >= 8e-4 + 1e-18 or finite(row["c2_spread"]) >= 8e-4 + 1e-18:
            raise ValueError("quantum-number spread gate failed")
    if any(row["kk_status"] == "missing_opposite_Ry_sector_pair" for row in ledger):
        raise ValueError("unreachable saved-window target")
    status_counts = defaultdict(int)
    ledger_per_channel = defaultdict(int)
    for row in ledger:
        status_counts[row["kk_status"]] += 1
        delta, spin = finite(row["delta"]), int(row["spin"])
        in_scope = delta <= 5.5 and spin <= 4
        if in_scope:
            if row["kk_status"] not in {"scheduled_comparable_spin0_4", "reuse_existing_classified"}:
                raise ValueError("comparable saved-window target is not covered")
            if row["channel_id"] not in by_channel:
                raise ValueError("covered target lacks channel")
            bound = by_channel[row["channel_id"]]
            if (row["so5_rep"], spin, row["parity"]) != (
                    bound["so5_rep"], int(bound["spin"]), bound["parity"]):
                raise ValueError("target/channel exact-label mismatch")
            wanted_mode = "compute_gap" if row["kk_status"].startswith("scheduled") else "reuse_existing_classified"
            if bound["execution_mode"] != wanted_mode:
                raise ValueError("target/channel execution-mode mismatch")
            labels = tuple(bound[name] for name in
                           ("particle_hole","cartan_x1","cartan_x2","exchange_x","rotation_y"))
            copy_count = sum(tuple(member[name] for name in
                    ("particle_hole","cartan_x1","cartan_x2","exchange_x","rotation_y")) == labels
                    for member in members_by_id[row["target_id"]])
            if copy_count != 1:
                raise ValueError("target does not have exactly one strict common source-sector copy")
            ledger_per_channel[row["channel_id"]] += 1
        elif delta <= 5.5:
            if row["kk_status"] != "no_lambda19_root_spin_gt4" or row["channel_id"]:
                raise ValueError("spin>4 disposition mismatch")
        elif row["kk_status"] != "out_of_saved_window_Delta_gt_5p5" or row["channel_id"]:
            raise ValueError("out-of-window disposition mismatch")
        if set(filter(None,row["raw_ids"].split(";"))) != {
                member["raw_key"] for member in members_by_id[row["target_id"]]}:
            raise ValueError("ledger/raw membership binding mismatch")
    if set(ledger_per_channel) != set(channel_ids) or any(
            ledger_per_channel[key] != int(by_channel[key]["target_level_count"]) for key in channel_ids):
        raise ValueError("channel target count does not exactly cover ledger")
    roles = [row["role"] for row in provenance]
    if len(roles) != len(set(roles)) or set(roles) not in ({"normalized", "sector_states", "cache_index"},
            {"normalized", "sector_states", "cache_index", "existing_classified"}):
        raise ValueError("input provenance role set mismatch")
    for row in provenance:
        if row["path"] == "none" or row["sha256"] == "none":
            if row["role"] != "cache_index" or (row["path"], row["sha256"]) != ("none", "none"):
                raise ValueError("invalid absent provenance record")
        elif sha(Path(row["path"])) != row["sha256"]:
            raise ValueError("plan input provenance hash mismatch")
    expected = {"channel_count": len(channel), "shard_count": len(shards),
                "saved_level_count": sum(float(row["delta"]) <= 5.5 for row in ledger),
                "scheduled_level_count": status_counts["scheduled_comparable_spin0_4"],
                "reused_level_count": status_counts["reuse_existing_classified"],
                "no_lambda19_root_count": status_counts["no_lambda19_root_spin_gt4"],
                "out_of_saved_window_count": status_counts["out_of_saved_window_Delta_gt_5p5"],
                "blocked_level_count": status_counts["missing_opposite_Ry_sector_pair"],
                "computed_channel_count": sum(row["execution_mode"] == "compute_gap" for row in channel),
                "reused_channel_count": sum(row["execution_mode"] == "reuse_existing_classified" for row in channel)}
    if any(int(summary[0][key]) != value for key, value in expected.items()):
        raise ValueError("plan summary count mismatch")
    return {"nm": nm, "channels": len(channel), "shards": len(shards), "members": len(member_ids)}


def validate_shard(plan_dir: Path, shard_id: str, run_dir: Path, publish: bool = False) -> dict[str, int]:
    validate_plan(plan_dir)
    shard = [row for row in rows(plan_dir / "shard_plan.csv") if row["shard_id"] == shard_id]
    if len(shard) != 1:
        raise ValueError("shard plan row missing or duplicated")
    planned = [row for row in rows(plan_dir / "channel_plan.csv")
               if row["shard_id"] == shard_id and row["execution_mode"] == "compute_gap"]
    provenance = rows(run_dir / "run_provenance.csv")
    if len(provenance) != 1 or provenance[0]["schema_version"] != RUN_SCHEMA:
        raise ValueError("run provenance identity mismatch")
    p = provenance[0]
    if p["shard_id"] != shard_id or p["model_id"] != MODEL:
        raise ValueError("run identity mismatch")
    if sha(Path(p["plan_path"])) != p["plan_sha256"] or sha(Path(p["shard_plan_path"])) != p["shard_plan_sha256"]:
        raise ValueError("plan provenance hash mismatch")
    if sha(Path(p["deployment_manifest_path"])) != p["deployment_manifest_sha256"]:
        raise ValueError("deployment manifest provenance mismatch")
    if sha(Path(p["generator_dir"]) / "summary.csv") != p["generator_summary_sha256"] or \
            sha(Path(p["generator_dir"]) / "generator_coefficients.csv") != p["generator_coefficients_sha256"]:
        raise ValueError("generator artifact provenance mismatch")
    launch = meta(run_dir / "launch.meta")
    if launch.get("model_id") != MODEL or launch.get("nm") != p["nm"] or launch.get("shard_id") != shard_id:
        raise ValueError("launch/run identity mismatch")
    if launch.get("plan_sha256") != p["plan_sha256"] or launch.get("shard_plan_sha256") != p["shard_plan_sha256"] or \
            launch.get("deployment_manifest_sha256") != p["deployment_manifest_sha256"]:
        raise ValueError("launch/run provenance binding mismatch")
    cache = rows(run_dir / "cache_provenance.csv")
    if len(cache) != 2 or {int(row["rotation_y"]) for row in cache} != {-1, 1}:
        raise ValueError("sector-pair cache coverage mismatch")
    for row in cache:
        if row["model_id"] != MODEL or row["shard_id"] != shard_id:
            raise ValueError("cache provenance identity mismatch")
        if sha(Path(row["state_path"])) != row["state_sha256"] or sha(Path(row["metadata_path"])) != row["metadata_sha256"]:
            raise ValueError("cache hash mismatch")
        if finite(row["max_energy"]) <= finite(p["energy_ceiling"]) + 1e-8:
            raise ValueError("cache does not close requested energy window")
        for name, limit in (("max_h_residual", 5e-7), ("max_l2_residual", 5e-7),
                            ("max_c2_residual", 5e-7), ("max_state_norm_error", 1e-8),
                            ("state_orthogonality_error", 1e-8)):
            if not 0 <= finite(row[name]) <= limit:
                raise ValueError(f"cache {name} numerical gate failed")
    if not planned:
        marker = run_dir / "EMPTY_SCIENTIFIC_SHARD"
        if not marker.is_file() or marker.stat().st_size == 0:
            raise ValueError("empty shard marker missing")
        counts = {"channels": 0, "modes": 0, "raw": 0}
    else:
        diagnostics = rows(run_dir / "channel_diagnostics.csv")
        modes = rows(run_dir / "k2_modes.csv")
        raw = rows(run_dir / "raw_level_metrics.csv")
        wanted = {row["channel_id"] for row in planned}
        if {row["channel_id"] for row in diagnostics} != wanted or len(diagnostics) != len(wanted):
            raise ValueError("missing/duplicate channel diagnostics")
        by_mode: dict[str, list[dict[str, str]]] = defaultdict(list)
        for row in modes:
            by_mode[row["channel_id"]].append(row)
        by_raw: dict[str, list[dict[str, str]]] = defaultdict(list)
        for row in raw:
            by_raw[row["channel_id"]].append(row)
        if set(by_mode) != wanted or set(by_raw) != wanted:
            raise ValueError("mode/raw channel coverage mismatch")
        for diag in diagnostics:
            channel_id = diag["channel_id"]
            if diag["status"] != "PASS" or not truth(diag["cutoff_closed"]):
                raise ValueError("channel not fail-closed PASS")
            if finite(diag["hermiticity_error"]) > 1e-10:
                raise ValueError("Hermiticity gate failed")
            selected = by_mode[channel_id]
            plan_row = next(row for row in planned if row["channel_id"] == channel_id)
            if int(diag["source_state_count"]) != int(plan_row["target_level_count"]):
                raise ValueError("source rows are not one-to-one with planned physical levels")
            target_counts = dict((int(piece.split(":", 1)[0]), int(piece.split(":", 1)[1]))
                                 for piece in diag["target_spin_counts"].split(";"))
            if int(diag["spin"]) == 4 and (target_counts.get(3, 0) <= 0 or target_counts.get(5, 0) <= 0):
                raise ValueError("spin-4 channel lacks simultaneous spin-3/spin-5 targets")
            indices = sorted(int(row["mode_index"]) for row in selected)
            if indices != list(range(1, len(indices) + 1)):
                raise ValueError("mode_index is not unique contiguous")
            values = [finite(row["k2"]) for row in selected]
            if min(values) < -1e-10:
                raise ValueError("negative K2")
            raw_state_indices = [[int(value) for value in row["raw_state_indices"].split(";")]
                                 for row in selected]
            if any(value != raw_state_indices[0] for value in raw_state_indices) or \
                    len(raw_state_indices[0]) != len(selected) or \
                    len(set(raw_state_indices[0])) != len(raw_state_indices[0]):
                raise ValueError("mode coefficient basis mismatch")
            coefficients = []
            for row in selected:
                real = [finite(value) for value in row["coefficient_real"].split(";")]
                imag = [finite(value) for value in row["coefficient_imag"].split(";")]
                if len(real) != len(raw_state_indices[0]) or len(imag) != len(real):
                    raise ValueError("signed/complex coefficient length mismatch")
                vector = [complex(x, y) for x, y in zip(real, imag)]
                if abs(sum(abs(value) ** 2 for value in vector) - 1) > 1e-10:
                    raise ValueError("mode coefficient normalization failure")
                coefficients.append(vector)
            gram_error = max(abs(sum(coefficients[i][k].conjugate() * coefficients[j][k]
                                     for k in range(len(coefficients[i]))) - (1 if i == j else 0))
                             for i in range(len(coefficients)) for j in range(len(coefficients)))
            if gram_error > 1e-10:
                raise ValueError("signed/complex KK transformation is not unitary")
            expected = [sum(value <= threshold + 1e-12 for value in values) for threshold in THRESHOLDS]
            actual = [int(diag[f"threshold_count_t0p{suffix}"]) for suffix in ("10", "25", "50")]
            if actual != expected:
                raise ValueError("threshold count mismatch")
            raw_indices = sorted(int(row["raw_index"]) for row in by_raw[channel_id])
            if raw_indices != list(range(1, len(raw_indices) + 1)):
                raise ValueError("raw_index is not unique contiguous")
            if len(by_raw[channel_id]) != int(diag["source_state_count"]) or len({
                    int(row["raw_state_index"]) for row in by_raw[channel_id]}) != len(by_raw[channel_id]):
                raise ValueError("raw source-state identity is not one-to-one")
            for item in by_raw[channel_id]:
                weights = [finite(item[f"primary_weight_t0p{suffix}"]) for suffix in ("10", "25", "50")]
                if not (0 <= weights[0] <= weights[1] <= weights[2] <= 1 + 1e-10):
                    raise ValueError("invalid projector weights")
                threshold_sensitive = truth(item["threshold_sensitive"])
                eigensolver_sensitive = truth(item["eigensolver_cutoff_sensitive"])
                if truth(item["cutoff_sensitive"]) != (threshold_sensitive or eigensolver_sensitive):
                    raise ValueError("cutoff sensitivity fields disagree")
                nested_available = truth(item["nested50_available"])
                if nested_available:
                    nested = [finite(item[f"primary_weight_t0p{suffix}_w50"]) for suffix in ("10", "25", "50")]
                    difference = finite(item["nested_weight_max_difference"])
                    if abs(difference - max(abs(a - b) for a, b in zip(weights, nested))) > 1e-12:
                        raise ValueError("nested-window sensitivity diagnostic mismatch")
                elif not eigensolver_sensitive or any(item[f"primary_weight_t0p{suffix}_w50"] for suffix in ("10", "25", "50")):
                    raise ValueError("missing nested-window row is not fail-closed sensitive")
                if eigensolver_sensitive and item["classification"] != "K_eigensolver_cutoff_sensitive_or_mixed":
                    raise ValueError("eigensolver sensitivity did not downgrade classification")
                if item["classification"] not in {"K_primary_subspace_supported", "K_descendant_dominated",
                        "K_mixed", "K_threshold_sensitive_or_mixed", "K_eigensolver_cutoff_sensitive_or_mixed"}:
                    raise ValueError("invalid classification")
            if truth(diag["threshold_sensitive"]) != any(truth(item["threshold_sensitive"]) for item in by_raw[channel_id]) or \
                    truth(diag["eigensolver_cutoff_sensitive"]) != any(
                        truth(item["eigensolver_cutoff_sensitive"]) for item in by_raw[channel_id]):
                raise ValueError("channel/raw sensitivity summaries disagree")
        counts = {"channels": len(diagnostics), "modes": len(modes), "raw": len(raw)}
    outputs = ["launch.meta", "run_provenance.csv", "cache_provenance.csv"] + (
        ["EMPTY_SCIENTIFIC_SHARD"] if not planned else
        ["channel_diagnostics.csv", "k2_modes.csv", "raw_level_metrics.csv"])
    if publish:
        manifest = run_dir / "sha256.txt"
        validated = run_dir / "VALIDATED"
        if manifest.exists() or validated.exists():
            raise ValueError("validation publication would overwrite")
        manifest.write_text("".join(f"{sha(run_dir / name)}  {name}\n" for name in outputs), encoding="ascii")
        validated.write_text(f"status=PASS\nmanifest_sha256={sha(manifest)}\n", encoding="ascii")
    else:
        manifest, validated, success = run_dir / "sha256.txt", run_dir / "VALIDATED", run_dir / "SUCCESS"
        if validated.read_bytes() != success.read_bytes():
            raise ValueError("validated/success markers differ")
        marker = meta(success)
        if marker.get("status") != "PASS" or marker.get("manifest_sha256") != sha(manifest):
            raise ValueError("shard success marker is not bound to manifest")
        manifest_bytes = manifest.read_bytes()
        pattern = re.compile(rb"([0-9a-f]{64})  ([A-Za-z0-9][A-Za-z0-9_.-]*)\n")
        matches = list(pattern.finditer(manifest_bytes))
        if b"".join(match.group(0) for match in matches) != manifest_bytes or \
                [match.group(2).decode("ascii") for match in matches] != outputs:
            raise ValueError("shard manifest is malformed or has wrong payload set/order")
        if any(sha(run_dir / match.group(2).decode("ascii")) != match.group(1).decode("ascii")
               for match in matches):
            raise ValueError("shard manifest payload hash mismatch")
    return counts


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--plan-dir", type=Path, required=True)
    parser.add_argument("--shard-id")
    parser.add_argument("--run-dir", type=Path)
    parser.add_argument("--publish", action="store_true")
    args = parser.parse_args()
    result = validate_plan(args.plan_dir) if args.shard_id is None else validate_shard(
        args.plan_dir, args.shard_id, args.run_dir, args.publish)
    print("status=PASS " + " ".join(f"{key}={value}" for key, value in result.items()))


if __name__ == "__main__":
    main()
