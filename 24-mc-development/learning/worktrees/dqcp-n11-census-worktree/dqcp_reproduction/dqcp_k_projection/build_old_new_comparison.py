#!/usr/bin/env python3

"""Match the legacy DQCP atlas/OPE outputs to the DQCP-specific K projection."""

from __future__ import annotations

import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
ANALYSIS_RESULTS = ROOT.parent / "dqcp_analysis" / "results"
ATLAS = ANALYSIS_RESULTS / "so5_ffk_atlas" / "spectrum_levels.csv"

SPECTRUM_FIELDS = (
    ("phi", "delta_phi", "delta_phi"),
    ("S", "delta_s", "delta_s"),
    ("T", "delta_t", "delta_t"),
    ("J", "delta_j", "delta_current"),
    ("stress", "delta_stress", "delta_stress"),
)

# K-spectrum mode ordering is fixed by dqcp_k_projection.jl.  The legacy atlas
# uses the channel ordinal within a fixed (spin, parity, SO(5) irrep) sector.
K_TO_ATLAS = {
    ("singlet_1", 1): ("1", "+", "1", "I"),
    ("singlet_1", 2): ("1", "+", "2", "S"),
    ("vector_5", 1): ("5", "-", "1", "phi"),
    ("vector_5", 2): ("5", "-", "3", "higher vector scalar"),
    ("vector_5", 3): ("5", "-", "2", "phi descendant candidate"),
    ("tensor_14", 1): ("14", "+", "1", "T"),
    ("tensor_14", 2): ("14", "+", "3", "higher tensor scalar"),
    ("tensor_14", 3): ("14", "+", "2", "T descendant candidate"),
}


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def read_one(path: Path) -> dict[str, str]:
    rows = read_rows(path)
    if len(rows) != 1:
        raise ValueError(f"Expected one row in {path}, found {len(rows)}")
    return rows[0]


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"Refusing to write empty table {path}")
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def build_spectrum_match() -> list[dict[str, object]]:
    output: list[dict[str, object]] = []
    for nm in range(5, 9):
        old = read_one(ANALYSIS_RESULTS / f"so5_dqcp_ope_nm{nm}.csv")
        new = read_one(RESULTS / f"nm{nm}_default" / "summary.csv")
        if new["model_id"] != "so5_dqcp_sp4_half_filled":
            raise ValueError(f"N={nm} new result is not the DQCP model")
        for operator, old_field, new_field in SPECTRUM_FIELDS:
            old_value = float(old[old_field])
            new_value = float(new[new_field])
            difference = new_value - old_value
            output.append(
                {
                    "norb": nm,
                    "operator": operator,
                    "legacy_delta": old_value,
                    "dqcp_k_delta": new_value,
                    "new_minus_legacy": difference,
                    "match_tolerance": 1.0e-10,
                    "match_status": "exact_same_hamiltonian"
                    if abs(difference) <= 1.0e-10
                    else "mismatch",
                    "interpretation": (
                        "K projection changes state classification, not Hamiltonian energies"
                    ),
                }
            )
    mismatches = [row for row in output if row["match_status"] == "mismatch"]
    if mismatches:
        raise ValueError(f"Spectrum regression mismatch: {mismatches}")
    return output


def atlas_index() -> dict[tuple[str, str, str, str], dict[str, str]]:
    index: dict[tuple[str, str, str, str], dict[str, str]] = {}
    for row in read_rows(ATLAS):
        if row["norb"] not in {"6", "7", "8"} or row["spin"] != "0":
            continue
        key = (
            row["norb"],
            row["so5_rep"],
            row["parity"],
            row["channel_ordinal"],
        )
        if key in index:
            raise ValueError(f"Ambiguous legacy atlas key {key}")
        index[key] = row
    return index


def build_classification_match() -> list[dict[str, object]]:
    old_index = atlas_index()
    output: list[dict[str, object]] = []
    for nm in range(6, 9):
        summary = read_one(RESULTS / f"nm{nm}_default" / "summary.csv")
        alpha = float(summary["alpha_current"])
        k_rows = read_rows(RESULTS / f"nm{nm}_default" / "k2_spectrum.csv")
        ground = next(
            float(row["energy"])
            for row in k_rows
            if row["channel"] == "singlet_1" and row["mode_index"] == "1"
        )
        for row in k_rows:
            map_key = (row["channel"], int(row["mode_index"]))
            if map_key not in K_TO_ATLAS:
                raise ValueError(f"No legacy mapping for K mode {map_key}")
            rep, parity, ordinal, display_name = K_TO_ATLAS[map_key]
            old = old_index[(str(nm), rep, parity, ordinal)]
            old_label = old["paper_classification"]
            below = row["below_threshold"].lower() == "true"
            if old_label == "I":
                new_label = "I"
                agreement = below
            else:
                new_label = "P" if below else "D/non-primary"
                agreement = (old_label == "P" and below) or (
                    old_label == "D" and not below
                )
            projected_delta = alpha * (float(row["energy"]) - ground)
            old_delta = float(old["delta"])
            output.append(
                {
                    "norb": nm,
                    "channel": row["channel"],
                    "mode_index": int(row["mode_index"]),
                    "so5_rep": rep,
                    "parity": parity,
                    "legacy_record_id": old["record_id"],
                    "operator_match": display_name,
                    "legacy_delta": old_delta,
                    "k_projected_delta": projected_delta,
                    "projected_minus_legacy": projected_delta - old_delta,
                    "legacy_label": old_label,
                    "dqcp_k_label": new_label,
                    "k2": float(row["k2"]),
                    "k2_threshold": float(summary["k2_threshold"]),
                    "dominant_raw_weight": float(row["dominant_raw_weight"]),
                    "classification_agreement": agreement,
                    "legacy_confidence": old["classification_confidence"],
                }
            )
    disagreements = [row for row in output if not row["classification_agreement"]]
    if disagreements:
        raise ValueError(f"Legacy/K classification disagreement: {disagreements}")
    return output


def build_ope_status() -> list[dict[str, object]]:
    output: list[dict[str, object]] = []
    quantities = (
        ("f_phi_phi_s", "S"),
        ("f_phi_phi_j", "J"),
        ("f_phi_phi_t", "T"),
        ("f_phi_phi_stress", "stress"),
    )
    for nm in range(5, 9):
        old = read_one(ANALYSIS_RESULTS / f"so5_dqcp_ope_nm{nm}.csv")
        projected = read_one(RESULTS / f"nm{nm}_projected_ope" / "projected_ope.csv")
        for quantity, exchange in quantities:
            old_value = float(old[quantity])
            projected_value = float(projected[f"{quantity}_projected"])
            difference = projected_value - old_value
            if abs(difference) > 1.0e-10:
                raise ValueError(
                    f"Projected OPE regression failed for N={nm} {quantity}: {difference}"
                )
            output.append(
                {
                    "norb": nm,
                    "quantity": quantity,
                    "exchange_operator": exchange,
                    "legacy_unprojected_value": old_value,
                    "dqcp_k_projected_value": projected_value,
                    "numeric_comparison_status": "agrees_within_1e-10",
                    "state_matching_status": "actual projected-state matrix element computed",
                    "normalization": old["normalization"],
                }
            )
    return output


def markdown_table(headers: list[str], rows: list[list[object]]) -> str:
    lines = [
        "| " + " | ".join(headers) + " |",
        "|" + "|".join("---" for _ in headers) + "|",
    ]
    lines.extend("| " + " | ".join(str(value) for value in row) + " |" for row in rows)
    return "\n".join(lines)


def write_report(
    spectrum: list[dict[str, object]],
    classification: list[dict[str, object]],
    ope: list[dict[str, object]],
) -> None:
    spectrum_by_n: dict[int, dict[str, float]] = {}
    max_difference: dict[int, float] = {}
    for row in spectrum:
        nm = int(row["norb"])
        spectrum_by_n.setdefault(nm, {})[str(row["operator"])] = float(
            row["dqcp_k_delta"]
        )
        max_difference[nm] = max(
            max_difference.get(nm, 0.0), abs(float(row["new_minus_legacy"]))
        )

    class_rows = []
    for row in classification:
        class_rows.append(
            [
                row["norb"],
                row["operator_match"],
                f"{float(row['legacy_delta']):.6f}",
                f"{float(row['k_projected_delta']):.6f}",
                row["legacy_label"],
                row["dqcp_k_label"],
                f"{float(row['k2']):.6g}",
                "yes" if row["classification_agreement"] else "no",
            ]
        )

    ope_by_n: dict[int, dict[str, tuple[float, float]]] = {}
    for row in ope:
        ope_by_n.setdefault(int(row["norb"]), {})[str(row["quantity"])] = (
            float(row["legacy_unprojected_value"]),
            float(row["dqcp_k_projected_value"]),
        )

    text = """# SO(5) DQCP 新老结果严格匹配表

“旧”指现有未做 DQCP 专用 K 投影的谱分类与 OPE 产物；“新”指
`dqcp_k_projection` 的 DQCP 专用生成元与 `K^dagger K` 标量投影。只比较相同
Hamiltonian、相同 N、相同 SO(5) 表示和相同通道序号的记录。

## 1. 低能谱回归

"""
    text += markdown_table(
        ["N", "Delta_phi", "Delta_S", "Delta_T", "Delta_J", "Delta_stress", "max abs(new-old)"],
        [
            [
                nm,
                f"{values['phi']:.6f}",
                f"{values['S']:.6f}",
                f"{values['T']:.6f}",
                f"{values['J']:.6f}",
                f"{values['stress']:.6f}",
                f"{max_difference[nm]:.2e}",
            ]
            for nm, values in sorted(spectrum_by_n.items())
        ],
    )
    text += """

新旧谱在 `1e-10` 门内完全一致；这是应有的回归结果，因为 K 投影重新分类并混合
低能态，但不改变 Hamiltonian 本征值。

## 2. raw 生成元与新拟合生成元

"""
    comparison = [
        row
        for row in read_rows(RESULTS / "run_comparison.csv")
        if row["role"] in {"smoke", "default"}
    ]
    text += markdown_table(
        ["运行", "拟合秩", "raw 泄漏", "fit 泄漏", "改善倍数", "phi fidelity raw->fit", "T fidelity raw->fit", "采用"],
        [
            [
                row["run"],
                f"{row['fit_rank']}/{row['candidate_count']}",
                f"{float(row['vacuum_leakage_raw']):.3e}",
                f"{float(row['vacuum_leakage_fitted']):.3e}",
                "欠约束" if row["nm"] == "4" else f"{float(row['leakage_improvement_factor']):.2f}",
                f"{float(row['phi_fidelity_raw']):.6f}->{float(row['phi_fidelity_fitted']):.6f}",
                f"{float(row['t_fidelity_raw']):.6f}->{float(row['t_fidelity_fitted']):.6f}",
                "fitted" if row["selected_generator"] == "fitted_dqcp_generator" else "raw (fit rejected)",
            ]
            for row in comparison
        ],
    )
    text += """

N=4 的数值零泄漏来自秩亏零空间，不能视为改善；N=5--8 的两候选拟合均通过质量门。

## 3. 旧 FFK 标签与新 DQCP K 分类

`P` 表示 primary，`D` 表示 descendant。新标签采用当前 `K^2<=0.25` 门。

"""
    text += markdown_table(
        ["N", "匹配算符", "旧 Delta", "投影 Delta", "旧标签", "新标签", "K2", "一致"],
        class_rows,
    )
    text += """

这里的 24/24 匹配表示旧 Table-VI 通道序号转移标签都得到当前 DQCP K 检验支持；
它只覆盖 singlet 1、vector 5、tensor 14 的标量窗口，不等价于全谱都已 K 投影。

## 4. 已有 OPE 与新投影状态

"""
    text += markdown_table(
        ["N", "f_phi_phi_S old/new", "f_phi_phi_J old/new", "f_phi_phi_T old/new", "f_phi_phi_stress old/new", "max abs diff"],
        [
            [
                nm,
                f"{values['f_phi_phi_s'][0]:.9f} / {values['f_phi_phi_s'][1]:.9f}",
                f"{values['f_phi_phi_j'][0]:.9f} / {values['f_phi_phi_j'][1]:.9f}",
                f"{values['f_phi_phi_t'][0]:.9f} / {values['f_phi_phi_t'][1]:.9f}",
                f"{values['f_phi_phi_stress'][0]:.9f} / {values['f_phi_phi_stress'][1]:.9f}",
                f"{max(abs(new - old) for old, new in values.values()):.2e}",
            ]
            for nm, values in sorted(ope_by_n.items())
        ],
    )
    text += """

这四个最低态与相应 K-primary 投影态重合，所以 OPE 保持到机器精度；矩阵元现已用
实际投影态 forward/backward 各计算一次，而不是把旧数值改名。另得到第二个 tensor
scalar primary `T'` 的新 OPE，完整数据见 `projected_ope_summary.md`。
"""
    path = RESULTS / "matched_old_new_comparison.md"
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(text, encoding="utf-8")
    temporary.replace(path)


def main() -> None:
    spectrum = build_spectrum_match()
    classification = build_classification_match()
    ope = build_ope_status()
    write_csv(RESULTS / "matched_spectrum_old_new.csv", spectrum)
    write_csv(RESULTS / "matched_classification_old_new.csv", classification)
    write_csv(RESULTS / "matched_ope_old_new.csv", ope)
    write_report(spectrum, classification, ope)
    print(f"spectrum matches: {len(spectrum)}/{len(spectrum)}")
    print(f"classification matches: {len(classification)}/{len(classification)}")
    print(f"projected OPE regressions: {len(ope)}/{len(ope)}")


if __name__ == "__main__":
    main()
