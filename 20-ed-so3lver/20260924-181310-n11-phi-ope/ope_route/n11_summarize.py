#!/usr/bin/env python3
"""Gate N11 frozen-state density anchors and publish three paper channels."""

import csv
import hashlib
import json
import math
import os
from pathlib import Path

GSTAR = 0.9753477137817606
ENERGIES = {
    "vacuum": 13.907015245143073,
    "phi": 14.843172891728013,
    "tensor": 16.23878498341567,
    "singlet": 18.404368219571314,
    "stress": 18.688167513632916,
}


def sha(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def rows(path):
    with open(path, newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def select(table, li, lf, i, j, ei, ej, ci, cj):
    hits = [r for r in table if
            (int(r["source_L"]), int(r["target_L"]),
             int(r["source_index"]), int(r["target_index"])) ==
            (li, lf, i, j)]
    if len(hits) != 1:
        raise RuntimeError(f"missing/duplicate density anchor {(li, lf, i, j)}")
    r = hits[0]
    for name, expected, tolerance in (
        ("source_energy", ei, 1e-7), ("target_energy", ej, 1e-7),
        ("source_C2", ci, 1e-5), ("target_C2", cj, 1e-5)):
        if abs(float(r[name]) - expected) > tolerance:
            raise RuntimeError(f"anchor {name} mismatch: {r[name]} != {expected}")
    for key in ("source_H_residual", "target_H_residual", "source_C2_residual",
                "target_C2_residual"):
        if abs(float(r[key])) > 1e-6:
            raise RuntimeError(f"anchor {key} gate failed")
    if float(r["observable_radius_squared"]) != 11:
        raise RuntimeError("wrong R²")
    return r


def atomic_text(path, content):
    path = Path(path)
    if path.exists():
        raise RuntimeError(f"refusing to overwrite {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + f".pending.{os.getpid()}")
    try:
        temp.write_text(content, encoding="utf-8")
        os.rename(temp, path)
    finally:
        temp.unlink(missing_ok=True)


def main(root):
    root = Path(root)
    r0 = root / "edges" / "s0_s0_r0_L0_L0.csv"
    r2 = root / "edges" / "s0_s0_r2_L0_L2.csv"
    zero, two = rows(r0), rows(r2)
    if len(zero) != 41 * 41 or len(two) != 41 * 41:
        raise RuntimeError("incomplete N11 anchor tables")
    diagonal = {}
    for rank, table in ((0, zero), (2, two)):
        for row in table:
            if (row["source_pair"], row["target_pair"]) != ("s0_s0", "s0_s0"):
                raise RuntimeError("wrong anchor block")
            if int(row["rank"]) != rank or float(row["observable_radius_squared"]) != 11:
                raise RuntimeError("wrong rank/radius convention")
            for key in ("source_H_residual", "target_H_residual", "source_C2_residual",
                        "target_C2_residual"):
                if abs(float(row[key])) > 1e-6:
                    raise RuntimeError(f"state residual failed in rank {rank}")
            value = float(row["reduced_matrix_element"])
            if not math.isfinite(value):
                raise RuntimeError("nonfinite density amplitude")
            if rank == 0:
                diagonal[int(row["source_index"]), int(row["target_index"])] = value
    hermiticity_error = max(abs(value-diagonal[j, i])
                            for (i, j), value in diagonal.items())
    if hermiticity_error > 1e-7:
        raise RuntimeError("rank 0 Hermiticity gate failed")
    vacuum_phi = select(zero, 0, 0, 1, 2, ENERGIES["vacuum"], ENERGIES["phi"], 0, 2)
    singlet_phi = select(zero, 0, 0, 5, 2, ENERGIES["singlet"], ENERGIES["phi"], 0, 2)
    tensor_phi = select(zero, 0, 0, 3, 2, ENERGIES["tensor"], ENERGIES["phi"], 5, 2)
    phi_stress = select(two, 0, 2, 2, 2, ENERGIES["phi"], ENERGIES["stress"], 2, 0)
    norm = abs(float(vacuum_phi["reduced_matrix_element"]))
    if norm <= 1e-12:
        raise RuntimeError("vanishing vacuum-phi normalization")
    output = []
    for name, source, factor in (
        ("phi_phi_SO5_singlet_S", singlet_phi, 1),
        ("phi_phi_SO5_14_tensor_T", tensor_phi, math.sqrt(5)/2),
        ("phi_phi_spacetime_stress", phi_stress, math.sqrt(15/8))):
        amp = float(source["reduced_matrix_element"])
        output.append({"N": 11, "g": GSTAR, "channel": name,
                       "amplitude": format(amp, ".17g"),
                       "group_and_spin_factor": format(factor, ".17g"),
                       "density_normalization_R2_11": format(norm, ".17g"),
                       "finite_size_ope_estimate": format(factor*abs(amp)/norm, ".17g"),
                       "source_state_index": source["source_index"],
                       "target_state_index": source["target_index"],
                       "status": "finite_size_paper_normalized_OPE_estimate"})
    csv_path = root / "n11_paper_s_t_stress.csv"
    header = list(output[0])
    csv_text = ",".join(header) + "\n" + "\n".join(
        ",".join(str(row[k]) for k in header) for row in output) + "\n"
    atomic_text(csv_path, csv_text)
    summary = {"status": "validated_N11_finite_size_paper_OPE",
               "N": 11, "g": GSTAR, "R2": 11,
               "normalization": norm, "channels": output,
               "rank0_hermiticity_error": hermiticity_error,
               "rank0_sha256": sha(r0), "rank2_sha256": sha(r2),
               "channels_sha256": sha(csv_path)}
    atomic_text(root / "n11_paper_s_t_stress.json",
                json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    import sys
    if len(sys.argv) != 2:
        raise SystemExit("usage: n11_summarize.py anchor-root")
    main(sys.argv[1])
