#!/usr/bin/env python3
"""Consolidate the canonical N=5--8 DQCP projected-OPE runs."""

from __future__ import annotations

import csv
from pathlib import Path


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
NS = (5, 6, 7, 8)


def load_row(n: int) -> dict[str, str]:
    path = RESULTS / f"nm{n}_projected_ope" / "projected_ope.csv"
    with path.open(newline="", encoding="utf-8-sig") as handle:
        return next(csv.DictReader(handle))


def linear_in_inverse_n(rows: list[dict[str, str]], key: str) -> tuple[float, float]:
    xs = [1.0 / int(row["nm"]) for row in rows]
    ys = [float(row[key]) for row in rows]
    xbar = sum(xs) / len(xs)
    ybar = sum(ys) / len(ys)
    slope = sum((x - xbar) * (y - ybar) for x, y in zip(xs, ys)) / sum(
        (x - xbar) ** 2 for x in xs
    )
    return ybar - slope * xbar, slope


def main() -> None:
    rows = [load_row(n) for n in NS]
    fields = [
        "nm",
        "delta_phi",
        "delta_s",
        "delta_t",
        "delta_stress",
        "f_phi_phi_s_projected",
        "f_phi_phi_j_projected",
        "f_phi_phi_t_projected",
        "f_phi_phi_stress_projected",
        "delta_tprime_projected",
        "k2_tprime_projected",
        "energy_variance_tprime_projected",
        "f_phi_phi_tprime_projected",
        "f_phi_phi_tprime_raw_candidate",
        "f_phi_phi_tprime_raw_partner",
        "f_phi_phi_tprime_raw_subspace_norm",
        "tprime_dominant_raw_weight",
        "raw_projected_leading_max_difference",
        "projected_ope_conjugacy_error",
        "status",
    ]
    out_csv = RESULTS / "projected_ope_n5_n8.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows({field: row[field] for field in fields} for row in rows)

    max_leading_change = max(float(row["raw_projected_leading_max_difference"]) for row in rows)
    max_conjugacy = max(float(row["projected_ope_conjugacy_error"]) for row in rows)
    delta_inf, _ = linear_in_inverse_n(rows, "delta_tprime_projected")
    f_inf, _ = linear_in_inverse_n(rows, "f_phi_phi_tprime_projected")

    lines = [
        "# SO(5) DQCP 投影 OPE（N=5--8）",
        "",
        "所有数值采用论文的 unit-normalized two-point convention。",
        "",
        "## 低阶 OPE",
        "",
        "| N | f(phi phi S) | f(phi phi J) | f(phi phi T) | f(phi phi stress) |",
        "|---:|---:|---:|---:|---:|",
    ]
    for row in rows:
        lines.append(
            f"| {row['nm']} | {float(row['f_phi_phi_s_projected']):.9f} | "
            f"{float(row['f_phi_phi_j_projected']):.9f} | "
            f"{float(row['f_phi_phi_t_projected']):.9f} | "
            f"{float(row['f_phi_phi_stress_projected']):.9f} |"
        )
    lines += [
        "",
        f"这四个最低态与原始本征态重合，投影前后最大差为 `{max_leading_change:.3e}`。",
        "",
        "## 新增可计算的高阶 tensor primary",
        "",
        "| N | Delta(T') | K2 | Var(H) | f(phi phi T') | raw candidate | raw partner | dominant raw weight |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in rows:
        lines.append(
            f"| {row['nm']} | {float(row['delta_tprime_projected']):.9f} | "
            f"{float(row['k2_tprime_projected']):.2e} | "
            f"{float(row['energy_variance_tprime_projected']):.3e} | "
            f"{float(row['f_phi_phi_tprime_projected']):.9f} | "
            f"{float(row['f_phi_phi_tprime_raw_candidate']):.9f} | "
            f"{float(row['f_phi_phi_tprime_raw_partner']):.9f} | "
            f"{float(row['tprime_dominant_raw_weight']):.6f} |"
        )
    lines += [
        "",
        "T' 是 SO(5) 14 表示、spin 0、parity + 的第二个 scalar primary。",
        "它由相邻 Hamiltonian 本征态混合得到，因此投影 OPE 不能用任一 raw OPE 代替。",
        f"forward/backward 共轭的最大误差为 `{max_conjugacy:.3e}`。",
        "",
        "仅作趋势参考的四点线性 1/N 拟合给出：",
        f"`Delta(T', infinity) ~ {delta_inf:.6f}`，`f(phi phi T', infinity) ~ {f_inf:.6f}`；",
        "点数少且 N 较低，这不是最终外推值。",
        "",
        "## Primary 新颖性",
        "",
        "没有发现旧 Table VI 中不存在的新 primary family。DQCP 专用 K 投影独立确认了两个",
        "旧表已标为 P、但旧图谱未命名的高阶标量 family：",
        "",
        "- vector 5、spin 0、parity -（Table VI row 30）；",
        "- tensor 14、spin 0、parity +（Table VI row 79，即上表 T'）。",
        "",
        "前者不在 `5 x 5 = 1 + 10 + 14` 的 phi-phi OPE 中，因此本轮不能从同一三点函数提取其 OPE。",
    ]
    (RESULTS / "projected_ope_summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
