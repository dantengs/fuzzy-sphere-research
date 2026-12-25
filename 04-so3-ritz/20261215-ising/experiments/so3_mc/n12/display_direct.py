"""Presentation only, preserving both replicas and all predeclared rows."""
import csv
from display_af import number, measurement, table

NAMES = {"vac2": "真空能量 · 2 列", "J2": "J · 2 列", "phi2": "φ · 2 列",
         "S2": "S · 2 列", "T1": "T · 1 列", "vac1": "真空能量 · 1 列",
         "J1": "J · 1 列", "phi1": "φ · 1 列"}
ORDER = tuple(NAMES)
STATE = {"MISSING": "缺少所需的根", "UNRESOLVED": "未通过联合检查", "TRIAL_ONLY": "仅在试探空间内通过"}
NOTES = {
    "INFLUENCE":"个别群影响大", "BIAS":"删群偏差超限", "NO_MASS":"权重为零",
    "CONCENTRATION":"贡献集中", "SIGN_OR_SNR":"符号或信噪比不足",
    "INSERTION_IDENTITY":"插入恒等式不一致", "RANK_LOSS":"秩不足",
    "NONPOSITIVE_METRIC_DIAGONAL":"度量对角元非正", "NEGATIVE_RESIDUAL2":"残差平方估计为负",
    "MISSING":"缺根", "NONPOSITIVE_GAP":"估计差值非正", "GAP_SNR":"差值信噪比不足",
    "NO_STOCHASTIC_VARIATION":"未测出随机涨落", "UNRESOLVED":"单次未通过",
    "SAMPLED_CONCENTRATION":"抽样权重集中", "NO_SAMPLED_MASS":"抽样未见贡献",
    "SAMPLED_MASS_LOST_ON_DELETION":"删群后抽样贡献消失", "IDENTICAL_SIGNED_DELETIONS":"带符号矩删群无变化",
    "NO_EMPIRICAL_DELETE_SPREAD":"删群未测出波动",
    "REPLICA_DISCREPANCY":"独立重复差异超限", "CORE_DISCREPANCY":"确定性部分不一致",
}


def direct_html(result, folder, origin):
    assert tuple(result["primary"]) == ORDER[:5] and set(result["estimates"]) == set(ORDER)
    from display_checks import gap_panel, supplemental_html
    rows, details = [], []
    for name in ORDER:
        item = result["estimates"][name]
        row = [NAMES[name]]
        for replica in ("dmain", "drep"):
            point = item[replica]
            visible = point["status"] != "MISSING"
            if not visible:
                row.append("—")
            elif not item["sampled"]:
                row.append(number(point["value"]))
            else:
                row.append(measurement(point))
            details.append([name, replica, int(item["sampled"]), point["status"], item["status"],
                            *([point[k] for k in ("value","se","jack_bias")] if visible else [""]*3),
                            "|".join(point["flags"]), "|".join(item["flags"])])
        reasons = []
        for prefix, run in (("dmain", "A"), ("drep", "B"), ("", "联合")):
            subset = {NOTES[k.split("/")[-2 if "/supplemental/" in k else -1]]
                      for k in item["flags"]
                      if (k.startswith(prefix+"/") if prefix else not k.startswith(("dmain/","drep/")))}
            if subset:
                reasons.append(run+" "+"、".join(sorted(subset)))
        row.extend([STATE[item["status"]], " / ".join(reasons) or "无"])
        rows.append(row)
    with (folder/"variational.csv").open("x", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["origin","observable","run","sampled","run_status","status","value","se","jack_bias",
                    "run_flags","all_flags"])
        w.writerows([origin]+v for v in details)
    return (
        '<section id="direct"><h2>投影试探态的变分结果</h2>'
        '<p>表中 J、φ、S、T 是试探通道标签，尚未确认对应的物理激发。真空一行给能量，'
        '其他行给相对同列数真空的差值，单位均为 V₀。S 是标量子空间的第二个根，T 取 ℓ = 2。'
        '根的排序本身能产生正差值，不足以证明识别了目标激发。</p>'
        '<p>两次抽样各含 64 个独立群，每群每个抽样层 1536 次。数值列保留两次结果及各自的 1 个删群标准误。'
        '缺根不换用更低阶结果。通过统计检查也未涵盖试探空间截断带来的偏差。</p>'+
        gap_panel(result)+
        table(["观测量","独立抽样 A","独立抽样 B","联合判断","主要标记"], rows[:5], "预先选定的试探空间")+
        '<p class="note">T 使用一列试探态和一列真空作为基准，其他激发使用两列。'
        '辅助场的短时斜率与这里的变分差值含义不同，不能合并平均。</p>'+
        table(["观测量","计算 A","计算 B","判断","标记"],rows[5:], "一列截断的确定性诊断")+
        '<p class="note">这三行由确定性部分直接算出。两次相同不会增加蒙卡证据。'
        '每次独立抽样的标记、偏差及更完整的精度保存在 <a href="variational.csv">变分数表</a> 中。</p></section>'+
        supplemental_html(result, folder, origin)
    )
