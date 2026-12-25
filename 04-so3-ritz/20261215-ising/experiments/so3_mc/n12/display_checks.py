"""Read-only presentation of all root diagnostics and sampled-only screens."""
import csv

from display_af import table, number, measurement
from display_direct import NOTES, NAMES, ORDER, STATE

TABLES = ("vac2", "J2", "phi2", "T1", "vac1", "J1", "phi1")
STRATA = {"1": "一", "2": "二", "all": "合计"}
STATUS = {"OBSERVED": "有贡献", "NO_OBSERVED_MASS": "抽样未见贡献",
          "STRUCTURAL_ZERO": "结构性零"}
KEYS = tuple(c+"/"+ij for c in ("vac", "J", "phi", "T")
             for ij in (("00","01","11") if c == "T" else ("11","12","22")))


def group_ids(values):
    return ", ".join(str(i) for i in values) or "无"


def reasons(values):
    return "、".join(sorted({NOTES[k.split("/")[-1]] for k in values})) or "无"


def write(folder, name, header, rows, origin):
    with (folder/name).open("x", encoding="utf-8-sig", newline="") as f:
        out = csv.writer(f)
        out.writerow(["origin"] + header.split())
        out.writerows([origin] + row for row in rows)


def gap_panel(result):
    points = [(k, j, result["estimates"][k][j])
              for k in ("J2","phi2","S2","T1") for j in ("dmain","drep")]
    limits = [0.]
    for _, _, s in points:
        if s["status"] != "MISSING":
            limits += [s["value"] - s["se"], s["value"] + s["se"]]
    start, stop = min(limits), max(limits)
    span = stop-start or 1.
    lo, hi = start-span*.06, stop+span*.06

    def scale(v):
        return 106+780*(v-lo)/(hi-lo)

    lines = ['<svg id="gaps" viewBox="0 0 1100 195" role="img" aria-label="四种试探能量差和一个删群标准误">']
    for k in range(7):
        x = 106 + 130*k
        t = lo+(hi-lo)*k/6
        lines.append(f'<path d="M{x} 2 V165" stroke="#d6dfe5"/>')
        lines.append(f'<text x="{x}" y="185" text-anchor="middle" font-size="13">{t:.4g}</text>')
    lines.append(f'<path d="M{scale(0)} 2 V165" stroke="#3c5363" stroke-dasharray="4 3"/>')
    for i, (k, j, p) in enumerate(points):
        row = i//2
        y = 12 + row*41 + 17*(i%2)
        color = "#006783" if j == "dmain" else "#943e1a"
        if j == "dmain":
            title = NAMES[k].split(" ")[0]
            lines.append(f'<text x="10" y="{y+14}" font-size="17" font-weight="600">{title}</text>')
            lines.append(f'<path d="M0 {y+29} H1090" stroke="#e1e6e9"/>')
            status = STATE[result["estimates"][k]["status"]]
            lines.append(f'<text x="935" y="{y+13}" font-size="14">{status}</text>')
        run = "A" if j == "dmain" else "B"
        lines.append(f'<text x="61" y="{y+4}" font-size="12">{run}</text>')
        if p["status"] == "MISSING":
            lines.append(f'<text x="490" y="{y+4}" text-anchor="middle" font-size="13">缺根</text>')
            continue
        a, b = scale(p["value"]-p["se"]), scale(p["value"]+p["se"])
        x = scale(p["value"])
        fill = color if p["status"] == "TRIAL_ONLY" else "#fff"
        mark = (f'circle cx="{x}" cy="{y}" r="4"' if j == "dmain" else
                f'rect x="{x-4}" y="{y-4}" width="8" height="8"')
        lines.append(f'<path d="M{a} {y} H{b} M{a} {y-4}v8 M{b} {y-4}v8" stroke="{color}" stroke-width="1.8"/>')
        lines.append(f'<{mark} stroke="{color}" stroke-width="2" fill="{fill}"/>')
    return "".join(lines)+'</svg><p class="note">横轴为能量差，单位为 V₀。圆点为 A，方点为 B。空心点代表该次检查未通过。误差棒为一个标准误，虚线为零。联合判断列还考虑两次抽样之间的差异。</p>'


def validate(result):
    assert set(result["diagnostics"]) == {"dmain","drep"}
    for name in ORDER:
        item = result["estimates"][name]
        assert item["sampled"] is (name in ORDER[:5])
        for job in ("dmain","drep"):
            point = item[job]
            extra = result["diagnostics"][job]["flags_by_estimate"][name]
            assert point["supplemental_flags"] == extra
            if extra or point["flags"]:
                assert point["status"] != "TRIAL_ONLY" and item["status"] != "TRIAL_ONLY"
        if item["status"] == "TRIAL_ONLY":
            assert item["evidence"]["supplemental_pass"] and not item["flags"]
            if item["sampled"]:
                assert item["evidence"]["screened_stochastic_replication"]
    for job in ("dmain","drep"):
        doc = result["diagnostics"][job]
        assert set(doc["tables"]) == set(TABLES)
        assert set(doc["sampled_portion"]) == set(KEYS)
        for key in TABLES:
            t = doc["tables"][key]
            roots = doc["roots"].get(key, [])
            assert len(roots) == (t["depth"] if t["available"] else 0)
            for r in roots:
                assert (r["negative_full"] or bool(r["negative_groups"])) == (r["residual"] is None)
                assert (r["residual2"]["value"] < 0) == r["negative_full"]
                assert (r["minimum_deleted_residual2"] < 0) == bool(r["negative_groups"])


def supplemental_html(result, folder, origin):
    validate(result)
    stats, rank, roots, screening, raw_roots, raw_screens = [], [], [], [], [], []
    for job, run in (("dmain","A"),("drep","B")):
        doc = result["diagnostics"][job]
        for k in TABLES:
            t = doc["tables"][k]
            name = NAMES[k]
            rank.append([run, name, str(t["depth"]), str(t["full_rank"]), str(t["minimum_rank"]),
                         group_ids(t["missing_groups"]), group_ids(t["invalid_groups"]), reasons(t["flags"])])
            for r in doc["roots"].get(k, []):
                r2, norm = r["residual2"], r["residual"]
                roots.append([run, name, str(r["index"]+1), measurement(r2),
                              "是" if r["negative_full"] else "否", group_ids(r["negative_groups"]),
                              number(r["minimum_deleted_residual2"]), measurement(norm)])
                raw_roots.append([job, k, t["full_rank"], t["minimum_rank"], r["index"],
                                  r2["value"],r2["se"],r["negative_full"],"|".join(map(str,r["negative_groups"])),
                                  r["minimum_deleted_residual2"], r["minimum_deleted_residual2_group"],
                                  norm["value"] if norm else None, norm["se"] if norm else None,
                                  "|".join(r["flags"])])
        stats.append([run, "、".join(doc["constant_signed_deletions"]) or "无",
                      "、".join(doc["constant_sign_deletions"]) or "无",
                      "、".join(doc["supplemental_flags"]) or "无"])
        for name in KEYS:
            layers = doc["sampled_portion"][name]
            assert set(layers) == set(STRATA)
            for tag, description in STRATA.items():
                rec = layers[tag]
                values = [rec.get(k) for k in ("effective_groups","max_group_share","max_draw_share","sign")]
                screening.append([run, name, description, STATUS[rec["status"]],
                                  *map(number,values),reasons(rec["flags"])])
                raw_screens.append([job, name, tag, rec["status"], *values, "|".join(rec["flags"])])
    write(folder, "residuals.csv", "job sector full_rank minimum_rank root_index residual2 se2 negative_full "
          "negative_groups min_delete_residual2 min_group norm norm_se flags", raw_roots, origin)
    write(folder, "screens.csv", "job moment stratum status effective_groups max_group_share "
          "max_draw_share sign flags", raw_screens, origin)
    body = (
        '<section class="supp"><h2>逐项复核</h2><p>每个子空间都列出全样本秩，以及全样本和所有删群样本中的最小秩。群编号从 0 至 63。'
        '只要全样本或任一删群样本秩不足，就保留缺根状态。</p>'+
        table(["运行","子空间","列数","秩","最小秩","缺秩组","对角异常组","标记"],rank,"重叠矩阵的秩")+
        '<p>残差平方是试探态上 (H − E)² 的估计，单位为 V₀²。全样本或任一删群估计为负时，'
        '不对它开方。表中根序号从 1 起，<a href="residuals.csv">逐根残差表</a>中下标从 0 起。该表逐次列出每个根的全部检查标记。'
        '负值保留原符号，不能解释成负的物理方差。</p>'+
        table(["运行","子空间","根","残差平方 ± 标准误","全样本负","负值组","删群最小值","残差 ± 标准误"],
              roots,"所有可用根的残差")+
        '<p>每个矩的两个数字给出左右基向量所用移位哈密顿量的幂次。第一、二层和两层合计都单独检查，'
        '均剔除确定性部分。有效群数至少 32，单群份额不超过 0.10，单次份额不超过 0.02。'
        '结构性零表示对应的左基向量在该层没有支撑。符号比恒定本身不代表抽样失效。</p>'+
        table(["运行","带符号矩删群无变化","符号比删群无变化","额外标记原文"],stats,"删群与权重检查")+
        '<p class="note"><a href="screens.csv">下载所有分层权重检查</a>。每次运行和每个观测量的完整标记均保存在统计摘要中。</p>'+
        table(["运行","通道 / 矩","层","支撑情况","有效群数","最大群份额","单次最大份额","符号比","标记"],
              screening,"剔除确定性部分的抽样诊断")+'</section>'
    )
    return body
