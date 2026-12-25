#!/usr/bin/env python3
"""Verify and deterministically merge the frozen N10 density edge atlas."""

import csv
import hashlib
import json
import math
import os
from collections import Counter
from pathlib import Path

PAIRS = ("s0_s0", "s0_s1", "s0_s2", "s1_s1", "s1_s2", "s2_s2")
EXPECTED_SPECTRUM_SHA = "0b21c86309a4f75bc5f4329fe782d8f514c86f148e637632dd4b6158916906e0"


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def atomic_csv(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        raise RuntimeError(f"refusing to overwrite {path}")
    temp = path.with_suffix(path.suffix + f".pending-{os.getpid()}")
    try:
        with open(temp, "w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        os.replace(temp, path)
    finally:
        temp.unlink(missing_ok=True)


def single_row(path):
    with open(path, newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 1:
        raise RuntimeError(f"expected one row in {path}")
    return rows[0]


def expected_edges(counts):
    for pair in PAIRS:
        sa, sb = map(int, (pair[1], pair[4]))
        for rank in range(5):
            for li in range(3):
                for lf in range(li, 3):
                    if not abs(lf - li) <= rank <= li + lf:
                        continue
                    ni, nf = counts[sa, sb, li], counts[sa, sb, lf]
                    if ni and nf:
                        yield pair, rank, li, lf, ni * nf


def main(root, spectrum_path, legacy_path):
    root, spectrum_path, legacy_path = map(Path, (root, spectrum_path, legacy_path))
    if sha(spectrum_path) != EXPECTED_SPECTRUM_SHA:
        raise RuntimeError("frozen spectrum SHA mismatch")
    with open(spectrum_path, newline="", encoding="utf-8") as stream:
        spectrum = list(csv.DictReader(stream, delimiter="\t"))
    counts = Counter((int(row["sA"]), int(row["sB"]), int(row["L"])) for row in spectrum)
    if sum(counts.values()) != 610 or len(counts) != 18:
        raise RuntimeError("N10 checkpoint state/block count mismatch")

    files = list(expected_edges(counts))
    if len(files) != 84 or sum(item[4] for item in files) != 95654:
        raise RuntimeError("selection-rule count mismatch")
    script_shas = set()
    for pair in PAIRS:
        marker = root / f"{pair}.SUCCESS"
        meta = dict(line.strip().split("=", 1) for line in marker.read_text().splitlines())
        if meta["status"] != "complete" or int(meta["edges"]) != 14:
            raise RuntimeError(f"incomplete pair {pair}")
        if float(meta["observable_radius_squared"]) != 10:
            raise RuntimeError(f"wrong paper-radius convention for {pair}")
        script_shas.add(meta["script_sha256"])
        manifest = root / f"{pair}.sha256"
        entries = [line.split(None, 1) for line in manifest.read_text().splitlines()]
        if len(entries) != 14:
            raise RuntimeError(f"bad pair manifest {pair}")
        for digest, name in entries:
            path = Path(name.strip())
            if path.parent != root / "edges" or sha(path) != digest:
                raise RuntimeError(f"edge SHA mismatch: {path}")
    if len(script_shas) != 1:
        raise RuntimeError("pair jobs used different extractor scripts")

    parity = {}
    parity_hashes = {}
    for pair in ("s0_s0", "s1_s1", "s2_s2"):
        path = root.parent / f"parity_n10_{pair}.csv"
        parity_hashes[path.name] = sha(path)
        with open(path, newline="", encoding="utf-8") as stream:
            rows = list(csv.DictReader(stream))
        sa = int(pair[1]); sb = int(pair[4])
        if len(rows) != sum(counts[sa, sb, ell] for ell in range(3)):
            raise RuntimeError(f"wrong parity state count for {pair}")
        for row in rows:
            key = (pair, int(row["L"]), int(row["index"]))
            if key in parity or int(row["N"]) != 10:
                raise RuntimeError(f"duplicate or wrong parity label {key}")
            parity[key] = (float(row["exchange_expectation"]),
                           float(row["exchange_residual"]))

    edge_rows = []
    edge_hashes = {}
    max_diagonal_hermiticity_error = 0.0
    max_forbidden_parity_element = 0.0
    for pair, rank, li, lf, expected_count in files:
        path = root / "edges" / f"{pair}_r{rank}_L{li}_L{lf}.csv"
        edge_hashes[path.name] = sha(path)
        with open(path, newline="", encoding="utf-8") as stream:
            rows = list(csv.DictReader(stream))
        if len(rows) != expected_count:
            raise RuntimeError(f"wrong matrix size in {path.name}: {len(rows)} != {expected_count}")
        diagonal_values = {}
        for row in rows:
            if row["source_pair"] != pair or row["target_pair"] != pair:
                raise RuntimeError(f"wrong pair in {path.name}")
            if (int(row["rank"]), int(row["source_L"]), int(row["target_L"])) != (rank, li, lf):
                raise RuntimeError(f"wrong angular identity in {path.name}")
            if float(row["observable_radius_squared"]) != 10:
                raise RuntimeError(f"wrong R² in {path.name}")
            if max(abs(float(row[col])) for col in (
                "source_H_residual", "target_H_residual",
                "source_C2_residual", "target_C2_residual")) > 1e-6:
                raise RuntimeError(f"H/C2 state residual gate failed in {path.name}")
            if not math.isfinite(float(row["reduced_matrix_element"])):
                raise RuntimeError(f"nonfinite density matrix element in {path.name}")
            i, j = int(row["source_index"]), int(row["target_index"])
            value = float(row["reduced_matrix_element"])
            if li == lf:
                diagonal_values[i, j] = value
            src_parity = parity.get((pair, li, i))
            dst_parity = parity.get((pair, lf, j))
            row["source_exchange_parity"] = (format(src_parity[0], ".17g")
                                             if src_parity is not None else "NA")
            row["target_exchange_parity"] = (format(dst_parity[0], ".17g")
                                             if dst_parity is not None else "NA")
            if src_parity is not None and dst_parity is not None:
                ps, rs = src_parity; pt, rt = dst_parity
                if max(rs, rt) <= 1e-6 and max(abs(abs(ps)-1), abs(abs(pt)-1)) <= 1e-6:
                    if ps * pt > 0:
                        max_forbidden_parity_element = max(max_forbidden_parity_element, abs(value))
        if li == lf:
            max_diagonal_hermiticity_error = max(max_diagonal_hermiticity_error,
                max(abs(value - diagonal_values[j, i])
                    for (i, j), value in diagonal_values.items()))
        edge_rows.extend(rows)
    if max_diagonal_hermiticity_error > 1e-7:
        raise RuntimeError(f"diagonal reduced-operator Hermiticity gate failed: {max_diagonal_hermiticity_error}")
    if max_forbidden_parity_element > 1e-7:
        raise RuntimeError(f"exchange-parity selection gate failed: {max_forbidden_parity_element}")

    def anchor(pair, rank, li, lf, i, j, ei, ej, ci, cj):
        hits = [row for row in edge_rows
                if row["source_pair"] == pair and int(row["rank"]) == rank
                and int(row["source_L"]) == li and int(row["target_L"]) == lf
                and int(row["source_index"]) == i and int(row["target_index"]) == j]
        if len(hits) != 1:
            raise RuntimeError(f"missing/duplicate anchor {(pair, rank, li, lf, i, j)}")
        row = hits[0]
        if abs(float(row["source_energy"]) - ei) > 1e-7 or abs(float(row["target_energy"]) - ej) > 1e-7:
            raise RuntimeError("anchor energy identity mismatch")
        if abs(float(row["source_C2"]) - ci) > 1e-5 or abs(float(row["target_C2"]) - cj) > 1e-5:
            raise RuntimeError("anchor SO5 representation mismatch")
        return row

    vacuum_phi = anchor("s0_s0", 0, 0, 0, 1, 2,
                        13.317396353877918, 14.267767806626628, 0, 2)
    s_phi = anchor("s0_s0", 0, 0, 0, 5, 2,
                   17.915367585776522, 14.267767806626628, 0, 2)
    tensor_phi = anchor("s0_s0", 0, 0, 0, 3, 2,
                        15.684566128909607, 14.267767806626628, 5, 2)
    phi_stress = anchor("s0_s0", 2, 0, 2, 2, 2,
                        14.267767806626628, 18.189263577009903, 2, 0)
    normalization = abs(float(vacuum_phi["reduced_matrix_element"]))
    if normalization <= 1e-12:
        raise RuntimeError("vanishing two-point density normalization")
    if abs(normalization - 0.2613267697524522) > 1e-8:
        raise RuntimeError("old R²=N absolute density normalization mismatch")

    old = single_row(legacy_path)
    if int(old["nm"]) != 10 or abs(float(old["v0"]) + 0.9437) > 1e-12:
        raise RuntimeError("wrong legacy reference point")
    paper_channels = []
    for name, row, factor, legacy_col in (
        ("phi_phi_SO5_singlet_S", s_phi, 1.0, "f_phi_phi_s_projected"),
        ("phi_phi_SO5_14_tensor_T", tensor_phi, math.sqrt(5) / 2, "f_phi_phi_t_projected"),
        ("phi_phi_spacetime_stress", phi_stress, math.sqrt(15 / 8), "f_phi_phi_stress_projected"),
    ):
        value = factor * abs(float(row["reduced_matrix_element"])) / normalization
        reference = float(old[legacy_col])
        if abs(value - reference) > 1e-8:
            raise RuntimeError(f"old projected OPE mismatch: {name}: {value} != {reference}")
        paper_channels.append({
            "channel": name, "finite_size_ope_estimate": format(value, ".17g"),
            "group_and_spin_factor": format(factor, ".17g"),
            "density_normalization": format(normalization, ".17g"),
            "observable_radius_squared": "10", "legacy_projected_value": old[legacy_col],
            "reference_absolute_difference": format(abs(value-reference), ".17g"),
            "source_block": f'{row["source_pair"]}_L{row["source_L"]}',
            "source_state_index": row["source_index"],
            "target_block": f'{row["target_pair"]}_L{row["target_L"]}',
            "target_state_index": row["target_index"],
            "status": "finite_size_paper_normalized_OPE_estimate",
        })

    for row in edge_rows:
        row["vacuum_phi_density_normalization"] = format(normalization, ".17g")
        row["density_normalized_reduced_matrix_element"] = format(
            float(row["reduced_matrix_element"]) / normalization, ".17g")
    merged = root / "n10_density_reduced_atlas.csv"
    fields = list(edge_rows[0])
    atomic_csv(merged, fields, edge_rows)
    channels = root / "n10_paper_channels.csv"
    atomic_csv(channels, list(paper_channels[0]), paper_channels)
    summary = {
        "status": "validated_finite_size_density_atlas",
        "frozen_spectrum_sha256": EXPECTED_SPECTRUM_SHA,
        "extractor_sha256": next(iter(script_shas)),
        "observable": "SO5 vector zero-weight component n_A-n_B = Gamma2 local density",
        "observable_radius_squared": 10,
        "operator_rank_range": [0, 4],
        "blocks": 18,
        "eigenstates": 610,
        "connected_block_rank_edges": len(files),
        "reduced_matrix_elements": len(edge_rows),
        "vacuum_phi_density_normalization": normalization,
        "paper_channels": paper_channels,
        "missing_paper_channel": "phi_phi_J requires SO4 (1/2,1/2) vector component / sectors absent from 18 blocks",
        "edge_sha256": edge_hashes,
        "parity_sha256": parity_hashes,
        "max_diagonal_hermiticity_error": max_diagonal_hermiticity_error,
        "max_forbidden_exchange_parity_matrix_element": max_forbidden_parity_element,
        "merged_sha256": sha(merged),
        "channels_sha256": sha(channels),
        "legacy_reference_sha256": sha(legacy_path),
    }
    summary_path = root / "n10_density_atlas_summary.json"
    if summary_path.exists():
        raise RuntimeError(f"refusing to overwrite {summary_path}")
    summary_path.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({key: summary[key] for key in (
        "status", "connected_block_rank_edges", "reduced_matrix_elements",
        "vacuum_phi_density_normalization", "paper_channels")}, indent=2))


if __name__ == "__main__":
    import sys
    if len(sys.argv) != 4:
        raise SystemExit("usage: summarize_n10_atlas.py atlas-root raw_spectrum_h.tsv legacy_projected_ope.csv")
    main(*sys.argv[1:])
