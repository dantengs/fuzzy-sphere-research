"""Transcribe locked comparison rows; no raw samples or statistical recomputation."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


EXCLUDED = {"passed", "failed_checks", "check_contrasts", "check_spread"}
IDENTITY = ("task", "p", "beta", "dt", "chain", "start", "warm", "group", "block", "available_samples")
COMMON = ("phase", "phase_se", "phase_bias", "E_x_cov", "min_ess", "max_g", "acceptance",
          "max_condition", "positive_denominators", "g_logmod", "g_phase", "g_E_influence",
          "g_x_influence", "ess_logmod", "ess_phase", "ess_E_influence", "ess_x_influence",
          "task_failures", "reference_failures")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def number(value):
    try:
        value = float(value)
        return format(value, ".8g") if math.isfinite(value) else "—"
    except (TypeError, ValueError):
        return "—"


def cell(value):
    return str(value).replace("|", " / ").replace("\n", " ")


def local_failures(row):
    return "; ".join(k[6:] for k, v in row.items()
                     if k.startswith("check_") and k not in EXCLUDED and v.lower() == "false")


def write_csv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def table(rows, fixed=False):
    names = (["p", "c", "start / warm"] if fixed else ["p", "β", "dt", "c", "start / warm"])
    names += ["E ± SE", "x ± SE", "ED Eβ / xβ", "ED E0 / x0", "Δβ E / x", "Δ0 E / x",
              "phase ± SE", "ESS min", "局域失败项 E / x"]
    lines = ["| " + " | ".join(names) + " |", "| " + " | ".join(["---"] * len(names)) + " |"]
    for row in rows:
        vals = ([row["p"], row["chain"], row["start"] + " / " + row["warm"]] if fixed else
                [row["p"], row["beta"], row["dt"], row["chain"], row["start"] + " / " + row["warm"]])
        vals += [number(row[obs + "_value"]) + " ± " + number(row[obs + "_se"]) for obs in ("E", "x")]
        for field in ("finite_target", "ground_target", "minus_finite", "minus_ground"):
            vals.append(number(row["E_" + field]) + " / " + number(row["x_" + field]))
        vals += [number(row["phase"]) + " ± " + number(row["phase_se"]), number(row["min_ess"]),
                 (row["E_local_failed_checks"] or "—") + " / " + (row["x_local_failed_checks"] or "—")]
        lines.append("| " + " | ".join(map(cell, vals)) + " |")
    return lines


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("snapshot", type=Path)
    args = parser.parse_args()
    root = args.snapshot.resolve()
    manifest_path, comparison_path = root / "manifest.json", root / "comparison" / "comparison.csv"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8-sig"))
    tasks = set(map(int, manifest["task_ids"]))
    with comparison_path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        source_fields = reader.fieldnames
        selected = [r for r in reader if int(r["task"]) in tasks and r["group"] == "full" and int(r["block"]) == 256]
    by_task = {}
    for row in selected:
        key = int(row["task"]), row["observable"]
        if key in by_task:
            raise ValueError(f"Duplicate frozen row {key}")
        by_task[key] = row
    if set(by_task) != {(t, obs) for t in tasks for obs in ("E", "x")}:
        raise ValueError("Locked-task full/block256 coverage is not exactly E and x per task")
    varying = [k for k in source_fields if k not in set(IDENTITY + COMMON) | EXCLUDED | {"observable"}]
    fields = list(IDENTITY + COMMON) + [obs + "_" + k for obs in ("E", "x") for k in varying]
    fields += ["E_local_failed_checks", "x_local_failed_checks"]
    rows = []
    for task in sorted(tasks):
        energy, polarization = by_task[task, "E"], by_task[task, "x"]
        for key in IDENTITY + COMMON:
            if energy[key] != polarization[key]:
                raise ValueError(f"Shared field disagreement in task {task}: {key}")
        out = {k: energy[k] for k in IDENTITY + COMMON}
        for obs, source in (("E", energy), ("x", polarization)):
            out.update({obs + "_" + k: source[k] for k in varying})
            out[obs + "_local_failed_checks"] = local_failures(source)
        rows.append(out)
    write_csv(root / "all_ground_estimates.csv", rows, fields)
    public_settings = []
    note = ["仅转录 manifest.json 锁定任务的 full、block=256 行；每条链单列，不池化，不重算统计量，不选择结果。",
            "E 为能量，x 为每轨道横向极化 X/N（N 为轨道数，X 为总横向翻转算符）；SE 为标准误。ED 为独立精确对角化参考；β 为总投影长度，dt 为时间步长，c 为链编号。",
            "耦合点 p=3r+s：r=0,1,2 对应 h=2.844,3.160,3.476；s=0,1,2 对应 V1=1.8,2.0,2.2；V0=9.5。",
            "ED Eβ/xβ 是匹配有限 β 的参考，ED E0/x0 是基态目标；Δβ 与 Δ0 分别直接转录 MC 减上述两类目标的差值。",
            "phase 是平均复相位实部；ESS min 是比较 CSV 中四种诊断有效样本量的最小值。start / warm 是初态类型 / 热化步数。",
            "局域失败项只由已有 check_* 字段转录，排除 check_contrasts、check_spread；不使用原 passed 或 failed_checks 判定中期总体结论。",
            "失败项名称沿用冻结 CSV：files=输入完整性，acceptance=接受率，numerical=数值条件，finite_statistics=统计量有限性，mixing=相关诊断及 ESS，positive_denominators=分母正性，phase=平均相位，block_stability=分块误差稳定性，precision=精度，bias=偏差，deletion=删块影响，reference=参考有效性，finite=有限 β 对照，ground=基态对照。",
            "未锁定任务属于本表范围外，不列为失败。— 表示该失败列表为空，或数值不可用；空失败列表不代表完整协议通过。",
            "CSV 保留输入数字原文、所有转录局域诊断和失败原因；Markdown 仅为阅读格式化为八位有效数字。",
            "来源：[锁定名单](manifest.json)、[冻结比较 CSV](comparison/comparison.csv)。",
            f"manifest SHA-256: `{sha(manifest_path)}`；comparison SHA-256: `{sha(comparison_path)}`。"]
    lines = ["# N5 ground statistics r2：锁定中期完整逐链表", "", f"共 {len(tasks)} 个锁定任务、{len(selected)} 个观测量行。", ""]
    lines += [paragraph + "\n" for paragraph in note]
    lines += ["[完整精度 CSV](all_ground_estimates.csv)", ""]
    for p in range(9):
        lines += [f"## p = {p}", ""] + table([r for r in rows if int(r["p"]) == p]) + [""]
    for dt, stem, other_stem in ((.025, "beta2_dt0025_all_chains", "beta2_dt00125_all_chains"),
                                 (.0125, "beta2_dt00125_all_chains", "beta2_dt0025_all_chains")):
        shared = [r for r in rows if float(r["beta"]) == 2 and float(r["dt"]) == dt]
        complete_shared = {(int(r["p"]), int(r["chain"])) for r in shared} == {(p, c) for p in range(9) for c in range(4)}
        public_settings.append(dict(beta=2, dt=dt, rows=len(shared), complete=complete_shared))
        if complete_shared:
            write_csv(root / (stem + ".csv"), shared, fields)
            public = [f"# 完整公共设置：β=2，dt={dt}", "", "全部九个耦合点的四条链均已锁定，共 36 条。β=2 的两个时间步长分别完整展示，不按结果优劣选择。", ""]
            public += [paragraph + "\n" for paragraph in note]
            public += [f"[该设置完整精度 CSV]({stem}.csv) · [另一时间步长完整表]({other_stem}.md) · [全部锁定任务表](all_ground_estimates.md)", ""]
            public += table(shared, fixed=True) + [""]
            (root / (stem + ".md")).write_text("\n".join(public), encoding="utf-8")
            lines += [f"[β=2、dt={dt}：完整九点四链表]({stem}.md)", ""]
        else:
            lines += [f"β=2、dt={dt} 仅锁定 {len(shared)}/36 条，未生成完整公共设置表；这不是失败判定。", ""]
    (root / "all_ground_estimates.md").write_text("\n".join(lines), encoding="utf-8")
    summary = dict(locked_tasks=len(tasks), selected_observable_rows=len(selected), output_rows=len(rows),
                   public_setting_rows=sum(s['rows'] for s in public_settings),
                   public_setting_complete=all(s['complete'] for s in public_settings),
                   public_settings=public_settings,
                   source_manifest_sha256=sha(manifest_path), source_comparison_sha256=sha(comparison_path),
                   rows_recomputed=False, chains_pooled=False, live_outputs_read=False,
                   excluded_global_fields=sorted(EXCLUDED))
    (root / "table-transcription.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
