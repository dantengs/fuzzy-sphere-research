"""Transcribe the locked complete comparison; retain interim reports unchanged."""
import argparse
import csv
import json
import os
from pathlib import Path

from make_interim_tables import COMMON, IDENTITY, cell, number, sha, write_csv


def table(rows, fixed=False):
    names = (["p", "c", "start / warm"] if fixed else ["p", "β", "dt", "c", "start / warm"])
    names += ["E ± SE", "x ± SE", "ED Eβ / xβ", "ED E0 / x0", "Δβ E / x", "Δ0 E / x",
              "phase ± SE", "ESS min", "全部失败项 E / x"]
    lines = ["| " + " | ".join(names) + " |", "| " + " | ".join(["---"] * len(names)) + " |"]
    for row in rows:
        vals = ([row["p"], row["chain"], row["start"] + " / " + row["warm"]] if fixed else
                [row["p"], row["beta"], row["dt"], row["chain"], row["start"] + " / " + row["warm"]])
        vals += [number(row[obs + "_value"]) + " ± " + number(row[obs + "_se"]) for obs in ("E", "x")]
        for field in ("finite_target", "ground_target", "minus_finite", "minus_ground"):
            vals.append(number(row["E_" + field]) + " / " + number(row["x_" + field]))
        vals += [number(row["phase"]) + " ± " + number(row["phase_se"]), number(row["min_ess"]),
                 "E: " + (row["E_failed_checks"].replace(" | ", ", ") or "—") +
                 "; x: " + (row["x_failed_checks"].replace(" | ", ", ") or "—")]
        lines.append("| " + " | ".join(map(cell, vals)) + " |")
    return lines


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--comparison", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    root = args.output.resolve()
    manifest_path, comparison_path = args.manifest.resolve(), args.comparison.resolve()
    manifest = json.loads(manifest_path.read_text(encoding="utf-8-sig"))
    tasks = set(map(int, manifest["task_ids"]))
    if tasks != set(range(288)):
        raise ValueError("Final report requires the locked complete task set 0..287")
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
        raise ValueError("Locked full/block256 coverage is not exactly E and x per task")
    varying = [k for k in source_fields if k not in set(IDENTITY + COMMON) | {"observable"}]
    fields = list(IDENTITY + COMMON) + [obs + "_" + k for obs in ("E", "x") for k in varying]
    rows = []
    for task in sorted(tasks):
        energy, polarization = by_task[task, "E"], by_task[task, "x"]
        for key in IDENTITY + COMMON:
            if energy[key] != polarization[key]:
                raise ValueError(f"Shared field disagreement in task {task}: {key}")
        out = {k: energy[k] for k in IDENTITY + COMMON}
        for obs, source in (("E", energy), ("x", polarization)):
            out.update({obs + "_" + k: source[k] for k in varying})
        rows.append(out)
    manifest_link = Path(os.path.relpath(manifest_path, root)).as_posix()
    comparison_link = Path(os.path.relpath(comparison_path, root)).as_posix()
    note = ["仅转录最终锁定全部 288 个任务的 full、block=256 行；每条链单列，不池化，不重算统计量，不选择结果。",
            "E 为能量，x 为每轨道横向极化 X/N（N 为轨道数，X 为总横向翻转算符）；SE 为标准误。ED 为独立精确对角化参考；β 为总投影长度，dt 为时间步长，c 为链编号。",
            "耦合点 p=3r+s：r=0,1,2 对应 h=2.844,3.160,3.476；s=0,1,2 对应 V1=1.8,2.0,2.2；V0=9.5。",
            "ED Eβ/xβ 是匹配有限 β 的参考，ED E0/x0 是基态目标；Δβ 与 Δ0 分别直接转录 MC 减上述两类目标的差值。",
            "phase 是平均复相位实部；ESS min 是比较 CSV 中四种诊断有效样本量的最小值。start / warm 是初态类型 / 热化步数。",
            "此时全部任务已锁定，直接保留冻结比较器的 passed、check_contrasts、check_spread 和 failed_checks；不改写任何判定。表中展示 E/x 的完整 failed_checks，CSV 保留所有原始检查字段。",
            "失败项名称沿用冻结 CSV：files=输入完整性，acceptance=接受率，numerical=数值条件，finite_statistics=统计量有限性，mixing=相关诊断及 ESS，positive_denominators=分母正性，phase=平均相位，block_stability=分块误差稳定性，precision=精度，bias=偏差，deletion=删块影响，reference=参考有效性，finite=有限 β 对照，ground=基态对照，contrasts=协议要求的成对对比，spread=独立链离散度检查。",
            "— 表示失败列表为空，或数值不可用；本表不另行给出科学总判定。CSV 保留输入数字原文；Markdown 仅为阅读格式化为八位有效数字。",
            f"来源：[完整锁定名单]({manifest_link})、[冻结比较 CSV]({comparison_link})。",
            f"manifest SHA-256: `{sha(manifest_path)}`；comparison SHA-256: `{sha(comparison_path)}`。"]
    write_csv(root / "all_ground_estimates.csv", rows, fields)
    lines = ["# N5 ground statistics r2：完整 288 链逐链表", "", "全部 288 条链、576 个观测量条目。中期 250 链文件保持原样。", ""]
    lines += [paragraph + "\n" for paragraph in note]
    lines += ["[完整精度 CSV](all_ground_estimates.csv) · [原中期表](interim-01/all_ground_estimates.md)", ""]
    for p in range(9):
        lines += [f"## p = {p}", ""] + table([r for r in rows if int(r["p"]) == p]) + [""]
    public_settings = []
    for dt, stem, other_stem in ((.025, "beta4_dt0025_all_chains", "beta4_dt00125_all_chains"),
                                 (.0125, "beta4_dt00125_all_chains", "beta4_dt0025_all_chains")):
        shared = [r for r in rows if float(r["beta"]) == 4 and float(r["dt"]) == dt]
        if len(shared) != 36 or {(int(r["p"]), int(r["chain"])) for r in shared} != {(p, c) for p in range(9) for c in range(4)}:
            raise ValueError(f"Incomplete beta=4 public setting: dt={dt}")
        public_settings.append(dict(beta=4, dt=dt, rows=36, complete=True))
        write_csv(root / (stem + ".csv"), shared, fields)
        public = [f"# 完整公共设置：β=4，dt={dt}", "", "全部九个耦合点的四条链均已锁定，共 36 条。β=4 的两个时间步长分别完整展示，不按结果优劣选择。", ""]
        public += [paragraph + "\n" for paragraph in note]
        public += [f"[该设置完整精度 CSV]({stem}.csv) · [另一时间步长完整表]({other_stem}.md) · [全部 288 链表](all_ground_estimates.md)", ""]
        public += table(shared, fixed=True) + [""]
        (root / (stem + ".md")).write_text("\n".join(public), encoding="utf-8")
        lines += [f"[β=4、dt={dt}：完整九点四链表]({stem}.md)", ""]
    (root / "all_ground_estimates.md").write_text("\n".join(lines), encoding="utf-8")
    summary = dict(locked_tasks=288, selected_observable_rows=len(selected), output_rows=len(rows),
                   public_setting_rows=72, public_settings=public_settings,
                   source_manifest_sha256=sha(manifest_path), source_comparison_sha256=sha(comparison_path),
                   rows_recomputed=False, chains_pooled=False, live_outputs_read=False,
                   global_checks_preserved=True, interim_reports_modified=False)
    (root / "final-table-transcription.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
