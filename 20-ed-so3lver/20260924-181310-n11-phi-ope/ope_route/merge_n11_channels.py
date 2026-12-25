#!/usr/bin/env python3
"""Merge the four verified N11 paper-normalized finite-size OPE estimates."""

import csv
import hashlib
import json
import math
import os
from pathlib import Path


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_one_csv(path):
    with open(path, newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 1:
        raise RuntimeError(f"expected one row in {path}")
    return rows[0]


def main(root):
    root = Path(root)
    summary_path = root / "n11_paper_s_t_stress.json"
    j_path = root / "paper_phi_phi_J.csv"
    integer = json.loads(summary_path.read_text(encoding="utf-8"))
    half = read_one_csv(j_path)
    if (integer["N"] != 11 or int(half["N"]) != 11 or
            integer["g"] != float(half["g"]) or
            float(half["density_normalization_R2_11"]) != integer["normalization"]):
        raise RuntimeError("N/g/R² normalization mismatch")
    if half["status"] != "validated_finite_size_paper_normalized_OPE_estimate":
        raise RuntimeError("J gate not passed")
    if abs(float(half["conjugacy_error"])) > 1e-7:
        raise RuntimeError("J conjugacy gate failed")
    by_name = {row["channel"]: row for row in integer["channels"]}
    t_integer = float(by_name["phi_phi_SO5_14_tensor_T"]["finite_size_ope_estimate"])
    t_half = float(half["f_phi_phi_T"])
    if abs(t_integer - t_half) > 1e-7:
        raise RuntimeError("independent SO5 tensor component mismatch")
    channels = [
        ("phi_phi_SO5_singlet_S", by_name["phi_phi_SO5_singlet_S"]["finite_size_ope_estimate"], "integer_rank0"),
        ("phi_phi_SO5_current_J", half["f_phi_phi_J"], "half_rank1"),
        ("phi_phi_SO5_14_tensor_T", by_name["phi_phi_SO5_14_tensor_T"]["finite_size_ope_estimate"], "integer_rank0_and_half_rank0"),
        ("phi_phi_spacetime_stress", by_name["phi_phi_spacetime_stress"]["finite_size_ope_estimate"], "integer_rank2"),
    ]
    output = root / "n11_four_paper_channels.csv"
    if output.exists():
        raise RuntimeError(f"refusing to overwrite {output}")
    temp = output.with_suffix(f".pending.{os.getpid()}")
    try:
        with open(temp, "w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(("N", "g", "observable_R2", "channel",
                             "finite_size_ope_estimate", "source", "status"))
            for name, value, source in channels:
                if not math.isfinite(float(value)):
                    raise RuntimeError("nonfinite coefficient")
                writer.writerow((11, half["g"], 11, name, value, source,
                                 "finite_size_paper_normalized_OPE_estimate"))
        os.rename(temp, output)
    finally:
        temp.unlink(missing_ok=True)
    receipt = {
        "status": "N11_four_paper_channels_validated",
        "N": 11, "g": integer["g"], "R2": 11,
        "density_normalization": integer["normalization"],
        "integer_summary_sha256": sha(summary_path),
        "half_J_sha256": sha(j_path),
        "tensor_component_difference": abs(t_integer-t_half),
        "channels_sha256": sha(output),
    }
    path = root / "n11_four_paper_channels_receipt.json"
    if path.exists():
        raise RuntimeError(f"refusing to overwrite {path}")
    path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n",
                    encoding="utf-8")
    print(json.dumps(receipt, indent=2))


if __name__ == "__main__":
    import sys
    if len(sys.argv) != 2:
        raise SystemExit("usage: merge_n11_channels.py archive-root")
    main(sys.argv[1])
