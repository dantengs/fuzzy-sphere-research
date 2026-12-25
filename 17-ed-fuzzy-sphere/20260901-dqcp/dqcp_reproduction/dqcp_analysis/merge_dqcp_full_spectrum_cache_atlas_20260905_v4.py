#!/usr/bin/env python3
"""Build an atomic, lossless DQCP spectrum atlas from validated new and legacy data."""
from __future__ import annotations

import argparse
import csv
import hashlib
import math
import os
import shutil
import tempfile
from collections import defaultdict
from pathlib import Path

MODEL = "so5_dqcp_sp4_half_filled"
SCHEMA = "dqcp-full-spectrum-cache-atlas/v4"
LABELS = ("particle_hole", "cartan_x1", "cartan_x2", "exchange_x", "rotation_y")
CASIMIR_REP = {0: "1", 2: "5", 3: "10", 5: "14", 6: "35", 8: "35prime",
               9: "30", 10: "81", 14: "55", 20: "91"}
LEGACY = {
    6: ("n6_spectrum_sector_states.csv", 12, False),
    7: ("n7_spectrum_sector_states.csv", 10, False),
    8: ("n8_spectrum_sector_states.csv", 12, False),
    9: ("so5_nm9_full_spectrum_sector_states.csv", 50, True),
    10: ("nm10_spectrum_normalized_lossless.csv", 50, True),
}


def read(path: Path) -> list[dict[str, str]]:
    if not path.is_file() or path.is_symlink():
        raise ValueError(f"invalid input {path}")
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise ValueError(f"empty input {path}")
    return rows


def write(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows or path.exists():
        raise ValueError(f"refuse empty/existing output {path}")
    with path.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_marker(path: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in path.read_text(encoding="ascii").splitlines():
        key, separator, value = line.partition("=")
        if not separator or not key or key in result:
            raise ValueError(f"malformed marker {path}")
        result[key] = value
    return result


def parse_manifest(path: Path) -> dict[str, str]:
    result: dict[str, str] = {}
    for line in path.read_text(encoding="ascii").splitlines():
        digest, separator, name = line.partition("  ")
        if not separator or len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest) or name in result:
            raise ValueError(f"malformed manifest {path}")
        result[name] = digest
    return result


def identity(row: dict[str, object]) -> tuple[int, ...]:
    return tuple(int(row[name]) for name in LABELS)


def sector_indices() -> dict[tuple[int, ...], int]:
    middles = ((1, 1, 1), (1, 1, -1), (1, -1, 0), (-1, -1, 1), (-1, -1, -1))
    return {labels: index for index, labels in enumerate(
        ((p, *middle, ry) for p in (1, -1) for middle in middles for ry in (1, -1)), 1)}


def so5_rep(c2: float) -> str:
    nearest = round(c2)
    if nearest in CASIMIR_REP and abs(c2 - nearest) < 8e-4:
        return CASIMIR_REP[nearest]
    return f"C2={c2:.8g}"


def validate_numeric(row: dict[str, object], *, require_symmetry_residuals: bool) -> None:
    names = ["energy", "l2", "c2", "h_residual"]
    if require_symmetry_residuals:
        names += ["l2_residual", "c2_residual"]
    if any(not math.isfinite(float(row[name])) for name in names):
        raise ValueError("nonfinite spectrum row")
    if float(row["h_residual"]) > 5e-7:
        raise ValueError("H residual gate failed")
    if require_symmetry_residuals and max(float(row["l2_residual"]), float(row["c2_residual"])) > 5e-7:
        raise ValueError("symmetry residual gate failed")


def legacy_rows(legacy_root: Path, nm: int) -> tuple[list[dict[str, str]], Path, int, bool]:
    filename, count, complete = LEGACY[nm]
    path = legacy_root / filename
    rows = read(path)
    groups: dict[tuple[int, ...], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        if "nm" in row and int(row["nm"]) != nm:
            raise ValueError(f"legacy N mismatch in {path}")
        groups[identity(row)].append(row)
    if set(groups) != set(sector_indices()) or any(len(group) != count for group in groups.values()):
        raise ValueError(f"N={nm} legacy coverage is not 20x{count}")
    if complete and any(max(float(row["delta"]) for row in group) <= 5.5 + 1e-8 for group in groups.values()):
        raise ValueError(f"N={nm} legacy 50-state window is not closed")
    return rows, path, count, complete


def validate_shard(shard: Path, nm: int) -> tuple[list[dict[str, str]], list[dict[str, object]], dict[str, object]]:
    success, validated, manifest = shard / "SUCCESS", shard / "VALIDATED", shard / "sha256.txt"
    status = parse_marker(success)
    if status != parse_marker(validated) or status.get("status") != "PASS" or \
            status.get("validator") != "independent-julia-v4" or status.get("manifest_sha256") != sha256(manifest):
        raise ValueError(f"unbound independent validation {shard}")
    expected = ("cache_provenance.csv", "sector_levels.csv", "run_provenance.csv", "launch.meta")
    entries = parse_manifest(manifest)
    if set(entries) != set(expected) or any(entries[name] != sha256(shard / name) for name in expected):
        raise ValueError(f"shard manifest mismatch {shard}")
    run = read(shard / "run_provenance.csv")
    if len(run) != 1 or run[0]["stage"] != "cache-only" or int(run[0]["nm"]) != nm or \
            int(run[0]["nstates"]) != 72 or int(run[0]["ncv"]) != 160 or int(run[0]["num_th"]) != 48:
        raise ValueError("run provenance mismatch")
    levels, provenance = read(shard / "sector_levels.csv"), read(shard / "cache_provenance.csv")
    if len(levels) != 144 or len(provenance) != 2:
        raise ValueError("cache shard coverage mismatch")
    ceiling = float(run[0]["energy_ceiling"])
    for row in levels:
        validate_numeric(row, require_symmetry_residuals=True)
    cache_rows: list[dict[str, object]] = []
    for row in provenance:
        if row["model_id"] != MODEL or int(row["nm"]) != nm or int(row["state_count"]) != 72 or \
                float(row["max_energy"]) <= ceiling + 1e-8:
            raise ValueError("cache identity/closure mismatch")
        for path_name, hash_name in (("state_path", "state_sha256"), ("metadata_path", "metadata_sha256")):
            path = Path(row[path_name])
            if not path.is_absolute() or not path.is_file() or path.is_symlink() or sha256(path) != row[hash_name]:
                raise ValueError("cache provenance changed")
        cache_rows.append({"schema_version": 1, "model_id": MODEL, "nm": nm,
            **{name: int(row[name]) for name in LABELS}, "state_path": row["state_path"],
            "state_sha256": row["state_sha256"], "metadata_path": row["metadata_path"],
            "metadata_sha256": row["metadata_sha256"], "state_count": 72, "validated": "true"})
    source = {"schema_version": SCHEMA, "model_id": MODEL, "nm": nm, "source_kind": "validated_72_state_cache_shard",
        "source_path": str(shard.resolve()), "source_sha256": sha256(manifest), "shard_id": shard.name,
        "row_count": 144, "closure_min_delta": "", "status": "PASS_INDEPENDENT_JULIA_V4"}
    return levels, cache_rows, source


def injective_regression(old: list[dict[str, str]], new: list[dict[str, str]], nm: int,
                         source_path: Path, prefix: int) -> dict[str, object]:
    old_groups: dict[tuple[int, ...], list[dict[str, str]]] = defaultdict(list)
    new_groups: dict[tuple[int, ...], list[dict[str, str]]] = defaultdict(list)
    for row in old:
        old_groups[identity(row)].append(row)
    for row in new:
        new_groups[identity(row)].append(row)
    max_de = max_dl2 = max_dc2 = 0.0
    matched = 0
    for labels, old_group in old_groups.items():
        remaining = list(new_groups[labels])
        for left in sorted(old_group, key=lambda row: float(row["energy"])):
            candidates = [(abs(float(left["energy"]) - float(right["energy"])), index, right)
                          for index, right in enumerate(remaining)
                          if abs(float(left["energy"]) - float(right["energy"])) < 2e-7
                          and abs(float(left["l2"]) - float(right["l2"])) < 8e-4
                          and abs(float(left["c2"]) - float(right["c2"])) < 8e-4
                          and int(left["ell"]) == int(right["ell"])]
            if not candidates:
                raise ValueError(f"N={nm} legacy state is absent from 72-state cache")
            de, index, right = min(candidates)
            remaining.pop(index)
            max_de, max_dl2, max_dc2 = max(max_de, de), max(max_dl2, abs(float(left["l2"])-float(right["l2"]))), \
                max(max_dc2, abs(float(left["c2"])-float(right["c2"])))
            matched += 1
    if matched != 20 * prefix:
        raise ValueError("legacy injection count mismatch")
    return {"schema_version": SCHEMA, "model_id": MODEL, "nm": nm, "legacy_path": str(source_path.resolve()),
        "legacy_sha256": sha256(source_path), "legacy_rows": len(old), "new_rows": len(new),
        "matched_rows": matched, "matching_rule": "injective_set_energy_l2_c2_labels_not_ordinal",
        "max_energy_difference": f"{max_de:.17g}", "max_l2_difference": f"{max_dl2:.17g}",
        "max_c2_difference": f"{max_dc2:.17g}", "status": "PASS_LEGACY_SUBSET_IN_NEW72"}


def enrich(rows: list[dict[str, str]], nm: int, indices: dict[tuple[int, ...], int]) -> list[dict[str, object]]:
    ordered = sorted(rows, key=lambda row: (float(row["energy"]), identity(row), int(row.get("state_index", row.get("rank", "0")))))
    vacuum = float(ordered[0]["energy"])
    currents = [row for row in ordered if int(row["particle_hole"]) == 1 and int(row["ell"]) == 1 and abs(float(row["c2"])-3) < 8e-4]
    stresses = [row for row in ordered if int(row["particle_hole"]) == 1 and int(row["ell"]) == 2 and abs(float(row["c2"])) < 8e-4]
    if not currents or not stresses:
        raise ValueError("missing current/stress calibration anchors")
    current, stress = min(currents, key=lambda row: float(row["energy"])), min(stresses, key=lambda row: float(row["energy"]))
    scale = (float(current["energy"])-vacuum)/2
    if scale <= 0 or abs((float(stress["energy"])-vacuum)/scale-3) > 0.05:
        raise ValueError("current/stress calibration gate failed")
    counters: dict[tuple[int, ...], int] = defaultdict(int)
    output: list[dict[str, object]] = []
    for row in ordered:
        labels = identity(row); counters[labels] += 1; energy = float(row["energy"])
        output.append({"nm": nm, "model_id": MODEL,
            "raw_key": f"nm{nm}_s{indices[labels]:02d}_k{counters[labels]:04d}",
            "sector_index": indices[labels], "state_index": counters[labels],
            "delta": f"{(energy-vacuum)/scale:.17g}", "energy": f"{energy:.17g}",
            "energy_gap": f"{energy-vacuum:.17g}", "l2": row["l2"], "ell": row["ell"],
            "c2": row["c2"], "so5_rep": so5_rep(float(row["c2"])),
            "parity": "+" if labels[0] == 1 else "-", **{name: labels[i] for i, name in enumerate(LABELS)},
            "basis_dimension": int(row["basis_dimension"]), "h_residual": row.get("h_residual", ""),
            "l2_residual": row.get("l2_residual", ""), "c2_residual": row.get("c2_residual", "")})
    return output


def physical_tables(enriched: list[dict[str, object]], nm: int) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    clusters: list[list[dict[str, object]]] = []
    for row in enriched:
        match = next((cluster for cluster in reversed(clusters)
            if row["parity"] == cluster[0]["parity"]
            and abs(float(row["energy"])-float(cluster[0]["energy"])) < 2e-7
            and abs(float(row["l2"])-float(cluster[0]["l2"])) < 8e-4
            and abs(float(row["c2"])-float(cluster[0]["c2"])) < 8e-4), None)
        (clusters.append([row]) if match is None else match.append(row))
    physical: list[dict[str, object]] = []
    membership: list[dict[str, object]] = []
    for rank, cluster in enumerate(clusters, 1):
        anchor, key = cluster[0], f"nm{nm}_physical_{rank:04d}"
        physical.append({"nm": nm, "model_id": MODEL, "rank": rank, "raw_key": key,
            "delta": f"{sum(float(x['delta']) for x in cluster)/len(cluster):.17g}",
            "energy": f"{sum(float(x['energy']) for x in cluster)/len(cluster):.17g}",
            "energy_gap": f"{sum(float(x['energy_gap']) for x in cluster)/len(cluster):.17g}",
            "l2": anchor["l2"], "ell": anchor["ell"], "c2": anchor["c2"],
            "so5_rep": anchor["so5_rep"], "parity": anchor["parity"],
            **{name: anchor[name] for name in LABELS}, "basis_dimension": anchor["basis_dimension"],
            "zero_weight_multiplicity": len(cluster),
            "max_h_residual": "" if any(x["h_residual"] == "" for x in cluster) else f"{max(float(x['h_residual']) for x in cluster):.17g}"})
        for member in cluster:
            membership.append({"nm": nm, "model_id": MODEL, "physical_key": key, "physical_rank": rank,
                "raw_key": member["raw_key"], "sector_index": member["sector_index"],
                "state_index": member["state_index"], "delta": member["delta"], "ell": member["ell"],
                "so5_rep": member["so5_rep"], "parity": member["parity"],
                **{name: member[name] for name in LABELS}})
    if len(membership) != len(enriched) or len({row["raw_key"] for row in membership}) != len(enriched):
        raise ValueError("raw-to-physical membership is not lossless")
    return physical, membership


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache-root", type=Path, required=True)
    parser.add_argument("--legacy-input-root", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    cache_root, legacy_root, outdir = args.cache_root.resolve(), args.legacy_input_root.resolve(), args.outdir.resolve()
    if outdir.exists() or outdir.is_symlink():
        raise ValueError("refuse existing atlas output")
    if not cache_root.is_dir() or cache_root.is_symlink() or not legacy_root.is_dir() or legacy_root.is_symlink():
        raise ValueError("invalid cache/legacy input root")
    outdir.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=f".{outdir.name}.tmp-", dir=outdir.parent))
    indices = sector_indices()
    sources: list[dict[str, object]] = []
    try:
        for nm in range(6, 11):
            old, old_path, prefix, legacy_complete = legacy_rows(legacy_root, nm)
            cache_rows: list[dict[str, object]] = []
            if nm <= 8:
                shard_root = cache_root / f"nm{nm}" / "shards"
                shards = sorted(path for path in shard_root.glob(f"n{nm}_pair_*_*") if path.is_dir() and not path.is_symlink())
                if len(shards) != 10:
                    raise ValueError(f"N={nm} expected 10 validated 72-state shards")
                raw: list[dict[str, str]] = []
                for shard in shards:
                    levels, index_rows, source = validate_shard(shard, nm)
                    raw.extend(levels); cache_rows.extend(index_rows); sources.append(source)
                if len(raw) != 1440 or len(cache_rows) != 20:
                    raise ValueError(f"N={nm} new 72-state coverage mismatch")
                regression = injective_regression(old, raw, nm, old_path, prefix)
            else:
                raw = old
                for row in raw:
                    validate_numeric(row, require_symmetry_residuals=False)
                minimum_closure = min(max(float(row["delta"]) for row in raw if identity(row) == labels) for labels in indices)
                if not legacy_complete or minimum_closure <= 5.5 + 1e-8:
                    raise ValueError(f"N={nm} legacy completeness gate failed")
                regression = {"schema_version": SCHEMA, "model_id": MODEL, "nm": nm,
                    "legacy_path": str(old_path.resolve()), "legacy_sha256": sha256(old_path),
                    "legacy_rows": len(old), "new_rows": len(raw), "matched_rows": len(raw),
                    "matching_rule": "legacy_50_state_endpoint_closure_reuse",
                    "max_energy_difference": "0", "max_l2_difference": "0", "max_c2_difference": "0",
                    "status": "PASS_LEGACY_50_COMPLETE_DELTA_WINDOW"}
                sources.append({"schema_version": SCHEMA, "model_id": MODEL, "nm": nm,
                    "source_kind": "validated_legacy_50_state_spectrum", "source_path": str(old_path.resolve()),
                    "source_sha256": sha256(old_path), "shard_id": "", "row_count": len(raw),
                    "closure_min_delta": f"{minimum_closure:.17g}", "status": "PASS_DELTA5P5_ENDPOINT_CLOSURE"})

            enriched = enrich(raw, nm, indices)
            groups: dict[tuple[int, ...], list[dict[str, object]]] = defaultdict(list)
            for row in enriched:
                groups[identity(row)].append(row)
            expected_count = 72 if nm <= 8 else 50
            if set(groups) != set(indices) or any(len(group) != expected_count for group in groups.values()):
                raise ValueError(f"N={nm} sector coverage mismatch")
            if any(max(float(row["delta"]) for row in group) <= 5.5 + 1e-8 for group in groups.values()):
                raise ValueError(f"N={nm} Delta<=5.5 sector closure failed")
            physical, membership = physical_tables(enriched, nm)
            nm_root = staging / f"nm{nm}"; nm_root.mkdir()
            write(nm_root / "spectrum_sector_states.csv", enriched)
            write(nm_root / "spectrum_normalized.csv", physical)
            write(nm_root / "physical_multiplet_membership.csv", membership)
            if cache_rows:
                write(nm_root / "cache_index.csv", sorted(cache_rows, key=identity))
            write(nm_root / "legacy_regression.csv", [regression])
            print(f"N={nm} sectors={len(enriched)} physical={len(physical)} delta_le_5p5={sum(float(x['delta'])<=5.5 for x in physical)}")

        write(staging / "source_ledger.csv", sources)
        outputs = sorted(path for path in staging.rglob("*.csv") if path.is_file())
        manifest = staging / "sha256.txt"
        with manifest.open("x", encoding="ascii") as handle:
            for path in outputs:
                handle.write(f"{sha256(path)}  {path.relative_to(staging).as_posix()}\n")
        marker = f"status=PASS\nvalidator=atlas-python-v4\nmanifest_sha256={sha256(manifest)}\n"
        (staging / "VALIDATED").write_text(marker, encoding="ascii")
        (staging / "SUCCESS").write_text(marker, encoding="ascii")
        os.rename(staging, outdir)
        print(f"status=PASS atlas={outdir}")
    finally:
        if staging.exists():
            shutil.rmtree(staging)


if __name__ == "__main__":
    main()
