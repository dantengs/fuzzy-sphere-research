"""Blind renderer. No fitting, window selection, pooling or inference."""
import csv
import html
import math
from pathlib import Path


def escape(v):
    return html.escape(str(v), quote=True)


def number(x):
    if x is None:
        return "—"
    if not math.isfinite(x):
        raise ValueError("non-finite visible value")
    return f"{x:.5g}" if x != 0 else "0"


def measurement(s):
    return "—" if s is None else number(s["value"])+" ± "+number(s["se"])


def flags(keys):
    return "、".join(REASONS[k] for k in keys) or "无"


LABELS = ("af04a", "af04b", "af02a", "af02b")
NAMES = {"J": "J", "phi": "φ", "vac": "真空"}
STATUS = {
    "replicated_nonzero_short_time_slope": "两步长均重复检出非零斜率",
    "unreportable": "部分端点未达标，无法联合判断",
    "not_resolved": "未通过联合检出判据",
}
REASONS = dict(NONPOSITIVE="实部非正", ZERO_MODULUS="零模长", IMAGINARY="虚部过大",
               CONCENTRATION="群贡献过于集中", LOW_SIGNAL="端点信噪比不足",
               ZERO_SE="标准误为零", LARGE_JACK_BIAS="删群偏差超限",
               INCLUDES_ZERO="区间含零", PAIR_DISAGREEMENT="两次估计差异超限",
               NO_COMMON_SIGN="符号不一致")


def group(label):
    return "0."+label[2:4]+" / "+label[-1].upper()


def primary_chart(result, channel):
    """Show all four predeclared estimates, including intervals with flags."""
    decision = result["decisions"][channel]
    points = [result["runs"][k]["windows"][0]["slopes"][channel] for k in LABELS]
    limits = [0.]
    for p in points:
        if p["estimate"] is not None:
            limits.extend(p["interval"])
    lo, hi = min(limits), max(limits)
    span = hi-lo or 1
    lo -= span*.08
    hi += span*.08

    def xpos(v):
        return 96 + (v-lo)/(hi-lo)*270

    name = NAMES[channel]
    head = f'<div class="card"><h3>{name} 通道</h3><strong>{STATUS[decision["status"]]}</strong>'
    lines = [f'<svg role="img" aria-label="{name} 的四组短时斜率及校正区间，详见数表" viewBox="0 0 535 228">',
             '<g font-size="12" fill="#435565"><text x="10" y="17">步长 / 重复</text>',
             '<text x="378" y="17">斜率 ± 1 标准误</text></g>']
    for i in range(5):
        x = 96+270*i/4
        tick = lo+(hi-lo)*i/4
        lines.append(f'<path d="M{x} 28 V193" stroke="#dce3e7"/>')
        lines.append(f'<text x="{x}" y="211" font-size="11" text-anchor="middle">{tick:.3g}</text>')
    lines.append(f'<path d="M{xpos(0)} 28 V193" stroke="#364455" stroke-width="1.5" stroke-dasharray="4 3"/>')
    for i, (label, p) in enumerate(zip(LABELS, points)):
        y = 47+42*i
        color = "#006783" if i < 2 else "#943e1a"
        lines.append(f'<text x="10" y="{y+4}" font-size="14" fill="{color}">{group(label)}</text>')
        s = p["estimate"]
        if s is None:
            lines.append(f'<text x="231" y="{y+4}" font-size="13" text-anchor="middle">端点未达标</text>')
        else:
            a, b = map(xpos, p["interval"])
            x = xpos(s["value"])
            lines.append(f'<path d="M{a} {y}H{b} M{a} {y-5}v10 M{b} {y-5}v10" stroke="{color}" stroke-width="2"/>')
            fill = "#fff" if p["flags"] else color
            mark = (f'circle cx="{x}" cy="{y}" r="4"' if i < 2 else
                    f'rect x="{x-4}" y="{y-4}" width="8" height="8"')
            lines.append(f'<{mark} stroke="{color}" stroke-width="2" fill="{fill}"/>')
        lines.append(f'<text x="378" y="{y+4}" font-size="12.5">{measurement(s)}</text>')
    tail = f'</svg><p>联合判据标记　{flags(decision["flags"])}</p></div>'
    return head+"".join(lines)+tail


def table(headers, rows, title):
    return ('<section class="tab"><h3>'+escape(title)+'</h3><div class="scroll"><table><thead><tr>'+
            "".join('<th scope="col">'+escape(h)+'</th>' for h in headers)+
            '</tr></thead><tbody>'+"".join('<tr>'+''.join('<td>'+escape(v)+'</td>' for v in row)+'</tr>'
                                           for row in rows)+'</tbody></table></div></section>')


def validate(result):
    from itertools import combinations
    right = [0.08, 0.16, 0.24, 0.32]
    assert set(result["runs"]) == set(LABELS) and set(result["decisions"]) == {"J", "phi"}
    for label in LABELS:
        run = result["runs"][label]
        assert len(run["windows"]) == 4 and run["critical_t"] > 0
        for i, w in enumerate(run["windows"]):
            assert (w["left"], w["right"]) == (([0.] + right)[i], right[i])
            assert w["primary"] is (i == 0)
            assert set(w["points"]) == set(NAMES) and set(w["slopes"]) == {"J", "phi"}
            for p in w["slopes"].values():
                s = p["estimate"]
                assert ("interval" in p) == (i == 0 and s is not None)
                if s is None:
                    assert p["flags"]
                    continue
                assert s["se"] >= 0
                if i == 0:
                    low, high = p["interval"]
                    assert math.isclose(low, s["value"]-run["critical_t"]*s["se"], abs_tol=1e-14)
                    assert math.isclose(high, s["value"]+run["critical_t"]*s["se"], abs_tol=1e-14)
                    assert (low <= 0 <= high) == ("INCLUDES_ZERO" in p["flags"])
    for name, verdict in result["decisions"].items():
        rows = [result["runs"][k]["windows"][0]["slopes"][name] for k in LABELS]
        missing = any(row["estimate"] is None for row in rows)
        assert set(flag for row in rows for flag in row["flags"]) <= set(verdict["flags"])
        pairs = [(p["a"], p["b"]) for p in verdict["pairs"]]
        assert pairs == ([] if missing else list(combinations(LABELS, 2)))
        expected = "unreportable" if missing else ("not_resolved" if verdict["flags"]
                                                   else "replicated_nonzero_short_time_slope")
        assert expected == verdict["status"]


def amplitude_panel(result, i):
    """One shared vertical scale per time. Every stream and endpoint is retained."""
    points = [(name, k, result["runs"][k]["windows"][i]["points"][name])
              for name in ("vac", "J", "phi") for k in LABELS]
    time = result["runs"][LABELS[0]]["windows"][i]["right"]
    limits = [0.]
    for _, _, obj in points:
        v = obj["amplitude"]
        limits.extend([v["value"]-v["se"], v["value"]+v["se"]])
    lo, hi = min(limits), max(limits)
    span = hi-lo or 1.
    lo -= .1*span
    hi += .1*span

    def y(v):
        return 14 + 133*(hi-v)/(hi-lo)

    svg = [f'<div class="card"><h3>Θ = {time:.2f}</h3>',
           f'<svg role="img" aria-label="投影时间 {time:.2f} 的振幅和一个标准误" viewBox="0 0 525 197">']
    for j in range(5):
        value = lo + j*(hi-lo)/4
        svg.append(f'<path d="M76 {y(value)} H521" stroke="#dce3e7"/>')
        svg.append(f'<text x="68" y="{y(value)+4}" font-size="11" text-anchor="end">{value:.3g}</text>')
    svg.append(f'<path d="M76 {y(0)} H521" stroke="#354d60" stroke-dasharray="3 4"/>')
    for column, name in enumerate(("vac", "J", "phi")):
        xmid = 150 + 148*column
        svg.append(f'<text x="{xmid}" y="189" font-size="14" text-anchor="middle">{NAMES[name]}</text>')
        if column:
            svg.append(f'<path d="M{xmid-74} 14 V169" stroke="#cad4dc"/>')
    for j, (name, label, data) in enumerate(points):
        x = 96+37*j
        s = data["amplitude"]
        v, se = s["value"], s["se"]
        a, b = y(v+se), y(v-se)
        color = "#006783" if j%4 < 2 else "#943e1a"
        fill = "#fff" if data["flags"] else color
        mark = (f'circle cx="{x}" cy="{y(v)}" r="3.7"' if j%4 < 2 else
                f'rect x="{x-3.7}" y="{y(v)-3.7}" width="7.4" height="7.4"')
        svg.append('<g><title>'+escape(NAMES[name]+" · "+group(label)+" · "+measurement(s)+" · "+flags(data["flags"]))+'</title>')
        svg.append(f'<path d="M{x} {a} V{b} M{x-5} {a}h10 M{x-5} {b}h10" stroke="{color}" stroke-width="1.7"/>')
        svg.append(f'<{mark} stroke="{color}" stroke-width="1.8" fill="{fill}"/>')
        svg.append(f'<text x="{x}" y="165" text-anchor="middle" font-size="11">{label[-1].upper()}</text></g>')
    return "".join(svg)+"</svg></div>"


def amplitude_html(result, folder, origin):
    with (folder/"amplitudes.csv").open("x", encoding="utf-8-sig", newline="") as f:
        w = csv.writer(f)
        w.writerow(["origin", "label", "channel", "time", "amplitude", "se", "jackknife_bias",
                    "sign", "sign_se", "sign_bias", "effective_groups", "max_share", "flags"])
        for label in LABELS:
            for window in result["runs"][label]["windows"]:
                for name in ("vac", "J", "phi"):
                    p = window["points"][name]
                    v, sign = p["amplitude"], p["sign"]
                    w.writerow([origin, label, name, window["right"], v["value"], v["se"], v["jack_bias"],
                                *([sign["value"], sign["se"], sign["jack_bias"]] if sign else [""]*3),
                                p["effective_groups"], p["max_share"], "|".join(p["flags"])])
    return (
        '<section id="amplitudes"><h2>各投影时间的传播振幅 K</h2>'
        '<p>每个通道从左至右为步长 0.04 的 A、B 两次重复（圆点）和步长 0.02 的 A、B 两次重复（方点）。'
        '误差棒为一个删群标准误，空心点代表未通过端点检查。虚线为零。各面板纵轴分别定标。</p>'
        '<div class="panels">'+ "".join(amplitude_panel(result,i) for i in range(4))+'</div>'
        '<p class="note">图中保留全部 48 个端点，包括不能用于计算对数斜率的点。'
        '振幅检出和激发能隙检出是两个不同问题。<a href="amplitudes.csv">下载端点振幅与平均符号</a></p></section>'
    )


def af_html(result, folder, origin):
    validate(result)
    out = ['<section id="af"><h2>辅助场传播的短时信号</h2>',
           '<p>比较试探态和真空的归一化传播振幅 K。短时斜率取 −Δ ln(K<sub>通道</sub>/K<sub>真空</sub>)/ΔΘ。'
           'Θ 为虚时间，单位为 V₀⁻¹。零时刻各通道的振幅按定义为 1。</p>',
           '<p>主窗口为 0 至 0.08。每个步长做 A、B 两次独立重复，每次 64 个独立群，每群 96 个行走者。'
           '误差按整群删除后重算，保留同群内通道和时间的相关性。</p>',
           '<div class="panels">', primary_chart(result, "J"), primary_chart(result, "phi"), '</div>',
           '<p class="note">横线为 8 次主检验经 Bonferroni 校正的近似区间，整体显著性水平 0.05。'
           '空心点有质量标记。数值列为估计值 ± 1 个删群标准误。虚线标出零。'
           '两种步长分别用圆点和方点表示。各面板横轴单位均为 V₀，范围按各自完整区间设定。</p>',
           '<p>只有四次均通过端点和偏差检查、区间排除零且方向相同，并且六组两两差异均不超过合成标准误的 3 倍，才判为重复检出。'
           '短时斜率仍含激发态混合，不能据此认定最低能隙或共形维数。</p></section>']
    out.append(amplitude_html(result, folder, origin))
    rows, endpoints, pairs, values = [], [], [], []
    for label in LABELS:
        windows = result["runs"][label]["windows"]
        assert len(windows) == 4
        for i, w in enumerate(windows):
            times = f'{w["left"]:.2f}–{w["right"]:.2f}'
            for name in ("J", "phi"):
                p = w["slopes"][name]
                s = p["estimate"]
                interval = p.get("interval")
                rows.append([group(label), NAMES[name], times, measurement(s),
                             number(s["jack_bias"]) if s else "—",
                             " / ".join(map(number, interval)) if interval else "—", flags(p["flags"])])
                values.append([label, name, w["left"], w["right"], int(w["primary"]),
                               *([s["value"], s["se"], s["jack_bias"]] if s else [""]*3),
                               *(interval or [""]*2), "|".join(p["flags"])])
            for name in ("vac", "J", "phi"):
                p = w["points"][name]
                endpoints.append([group(label), NAMES[name], number(w["right"]), measurement(p["amplitude"]),
                                  measurement(p["sign"]), number(p["effective_groups"]),
                                  number(p["max_share"]), flags(p["flags"])])
    for name in ("J", "phi"):
        for pair in result["decisions"][name]["pairs"]:
            pairs.append([NAMES[name], group(pair["a"]), group(pair["b"]),
                          number(pair["difference"]), number(pair["se"])])
    out.append('<p class="note">时间窗依次列出。0.16 至 0.24 为沿用的诊断窗口。没有通过端点检查的值以横杠表示，'
               '不作零值处理。校正区间仅用于主窗口。统计误差未包含有限步长、有限投影时间或有限群体造成的系统偏差。</p>')
    out.append(table(["步长 / 重复","通道","时间窗","斜率 ± 标准误","删群偏差","校正区间下 / 上限","标记"],
                     rows,"所有时间窗"))
    out.append(table(["步长 / 重复","通道","Θ","振幅 ± 标准误","平均符号 ± 标准误","有效群数","最大份额","标记"],
                     endpoints,"端点诊断"))
    if pairs:
        out.append(table(["通道","第一组","第二组","第一组减第二组","合成标准误"], pairs,
                         "可比较的主窗口差值"))
    with (Path(folder)/"slopes.csv").open("x", encoding="utf-8-sig", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["origin","label","channel","left","right","primary","value","se","jackknife_bias",
                         "adjusted_lower","adjusted_upper","flags"])
        writer.writerows([origin]+v for v in values)
    return "".join(out)
