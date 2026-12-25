"""Render only the 90 released rows. No estimation or selection of runs."""
import csv
from hashlib import sha256
from html import escape
from io import StringIO
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
SRC = ROOT / "experiments/so3_deep/ising2"
DATA = ROOT / "scratch/so3_ising2/benchmark2"
DOCUMENT = DATA.parent / "Ising-MC-ED.html"
ARCHIVE = json.loads((SRC/"benchmark2.json").read_bytes())["archive"]
TITLES = {"Delta_sigma":"Δσ", "Delta_epsilon":"Δε", "gap_sigma":"σ 能隙",
          "gap_epsilon":"ε 能隙", "gap_T":"T 能隙", "E0":"E₀", "Esigma":"Eσ",
          "Eepsilon":"Eε", "ET":"Eᵀ"}
COLUMNS=["N","quantity","MC","SE","trial_sum","ED","MC_minus_sum","sum_minus_ED","MC_minus_ED","width"]
HEADER=["N","量","MC","统计标准误","同空间全和","精确 ED","MC − 全和","全和 − ED","MC − ED","同时区间半宽"]
INTRO = """<!doctype html>
<html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">
<title>模糊球 Ising　MC 与 ED 对照 · 第二轮</title>
<style>
*{box-sizing:border-box}body{margin:auto;padding:28px 3vw 44px;max-width:1550px;color:#152d3b;background:#fff;
font:15px/1.7 "Microsoft YaHei",sans-serif}header{border-top:6px solid #134e52}
h1{font-size:clamp(25px,3vw,36px);line-height:1.3;margin:18px 0 8px}
h2{font-size:20px;margin:25px 0 7px}p{margin:7px 0;max-width:85em}
b,a{color:#005c61}a{margin-right:16px}small,footer{color:#455e6d}
section{overflow:auto;border:1px solid #cad8de}table{border-collapse:collapse;width:100%;text-align:right;
font:14px/1.35 Consolas,"Microsoft YaHei",monospace;font-variant-numeric:tabular-nums}
td,th{padding:8px;white-space:nowrap;border-bottom:1px solid #d7e2e6}
th{font:600 13px "Microsoft YaHei",sans-serif;background:#eaf0f2}
td:nth-child(2),th:nth-child(2),td:last-child,th:last-child{text-align:left}
td:nth-child(3),td:nth-child(4){color:#00575b;background:#eff9f7}
td:nth-child(6){font-weight:bold}td:last-child{text-align:right}article{margin:15px 0;padding:12px;background:#f3f6f8}code{overflow-wrap:anywhere;color:#6f351b;font-size:14px}tr.sep{border-top:2px solid #78949e}
footer{font-size:13px;margin-top:20px;overflow-wrap:anywhere}
@page{size:A4 landscape;margin:10mm}
@media print{body{padding:0;font-size:10pt}section{overflow:visible;border:0}table{font-size:8pt}
td,th{padding:3px}th,td:last-child{font-size:8pt}h2{margin-top:10px;break-after:avoid}
tr{break-inside:avoid}nav{display:none}.new{break-before:page}}
</style><body><header><h1>模糊球 Ising　MC 与 ED 对照 · 第二轮</h1>
<p>N 个轨道上放 N 个自旋二分量费米子。赝势 V₀ = 4.75、V₁ = 1，横场 h = 3.16。每个尺寸单独比较。</p>
<p><b>怎么读这张表</b>　蒙特卡洛抽样（MC）与同一试探空间的逐项全和之差反映抽样影响。全和与完整精确对角化（ED）之差反映试探空间的限制。标准误只度量前者。</p>
<p><b>定标</b>　对 X = σ、ε，有限尺寸有效维数 Δ<sub>X</sub> = 3 (E<sub>X</sub> − E₀) / (E<sub>T</sub> − E₀)。
E₀、Eε 取自旋交换偶、总角动量 ℓ = 0 扇区的最低两根。σ 取交换奇、ℓ = 0 扇区的最低根，T 取交换偶、ℓ = 2 扇区的最低根。各列使用各自的基态和 T。
能级排序本身不能证明初级算符身份。</p>
<p><b>盲测</b>　N = 4–6 为对照，7 和 8 为新尺寸。固定宽度传播，主结果和更深传播共享样本。先对抽样的矩阵取平均再求谱，同步删去同一个统计块重做能级和比值。每个尺寸用两次独立重复，各 128 块。两个测量流每块、每个非空层分别抽 262144 次。</p>
<p><b>验收</b>　同时区间半宽为 t 分位数乘统计标准误再加 10⁻⁸，覆盖抽样、重复和深度差共 225 个比较。表中标准误和区间半宽对应各深度单独的估计，不包括试探空间误差。跨深度的变化量另用同步删组的差计算配对标准误，相关判定记为 paired_depth，不能把表中两列误差直接平方相加。严格的确定性不等式按原浮点数比较。即使只差末位，失败也保留。表格显示舍入值，悬停可查看原精度。</p>
<p><b>空间</b>　下列三元组依次为偶标量、奇标量、偶张量。历史张成秩仅用于诊断，不是实际求谱宽度。显式构造并处理完整 M = 0 基底，不能据此推断大系统加速。</p>
<nav><a href="#main">主结果</a><a href="#diag">深度诊断</a><a href="#checks">严格验收</a><a href="#energy">能隙与能级</a>
<a href="benchmark2/comparison.csv">对照表</a><a href="benchmark2/margins.csv">确定性差值</a><a href="benchmark2/Ising-MC-ED.zip">核验归档</a></nav></header>
"""


def load():
    subprocess.run([sys.executable, "-I", "-B", "-S", SRC/"verify_table.py",
                    "committed", ARCHIVE], cwd=ROOT, check=True)
    raw = (DATA/"comparison.csv").read_bytes()
    stamp = json.loads((SRC/"benchmark2.json").read_bytes())
    assert stamp["archive"] == ARCHIVE
    assert sha256(raw).hexdigest() == stamp["members"]["comparison.csv"]
    rows = list(csv.DictReader(StringIO(raw.decode("utf-8-sig"))))
    lookup = {(r["N"], r["role"], r["quantity"]):r for r in rows}
    assert len(lookup) == len(rows) == 90
    return lookup


def cell(name, value):
    if not value:
        assert name in ("warnings","MC_minus_sum_over_SE")
        return "<td>—</td>"
    if name in ("quantity","N","warnings"):
        return "<td>" + escape(TITLES[value] if name=="quantity" else value) + "</td>"
    digits = ".7f" if name in ("MC","trial_sum","ED") else ".4g"
    return '<td title="' + escape(value) + '">' + format(float(value), digits) + "</td>"


def render():
    rows=load()
    html=[INTRO]
    status=['<h2 id="checks" class="new">各尺寸严格验收</h2>',
            '<p>variational 表示试探空间能量低于精确值，nonincreasing 表示增加传播深度后能量升高。'
            'sampling 检查 MC 与全和，trial_ed 检查全和与 ED，mc_ed 检查 MC 与 ED。其余判据见预先锁定的方案。'
            '各尺寸的全部预警均保留。完全通过需要主值和诊断同时满足全部要求。</p>']
    def saturation(r,key):
        return "/".join("满" if a==b else "未满" for a,b in
                        zip(r[key].split("/"),r["sector_dims"].split("/")))
    for n in "45678":
        a,b=[rows[n,mode,"E0"] for mode in ("primary","diagnostic")]
        assert a["size_pass"]==b["size_pass"]==str(int(not a["size_flags"]))
        title="通过" if a["size_pass"]=="1" else "未通过"
        label="对照" if n in "456" else "新尺寸"
        status.append(f'<article><b>N = {n}　{label}　{title}</b>　步数 {a["depth"]} / {b["depth"]}　'
                      f'扇区维数 {a["sector_dims"]}<br>保留秩 {a["retained"]}（{saturation(a,"retained")}） → {b["retained"]}（{saturation(b,"retained")}）<br>'
                      f'累计张成秩 {a["span"]}（{saturation(a,"span")}） → {b["span"]}（{saturation(b,"span")}）<br>'
                      f'<code>{escape(a["size_flags"].replace("|"," · "))}</code></article>')
    groups=[("main","有效维数 · 主结果","primary",list(TITLES)[:2]),
            ("diag","有效维数 · 加深传播诊断","diagnostic",list(TITLES)[:2]),
            ("energy","能隙与能级 · 主结果","primary",list(TITLES)[2:]),
            ("energy6","能隙与能级 · 加深传播诊断","diagnostic",list(TITLES)[2:])]
    for anchor,heading,role,fields in groups:
        if anchor=="energy":
            html.extend(status)
        css=' class="new"' if anchor.startswith("energy") else ""
        html.append(f'<h2 id="{anchor}"{css}>{heading}</h2>')
        html.append("<section><table><thead><tr>"+"".join("<th>"+h+"</th>" for h in HEADER)
                    +"</tr></thead><tbody>")
        for n in "45678":
            for q in fields:
                row=rows.pop((n,role,q))
                sep=' class="sep"' if q==fields[0] else ""
                html.append(f'<tr data-key="{n}/{role}/{q}"{sep}>'
                            +"".join(cell(k,row[k]) for k in COLUMNS)+"</tr>")
        html.append("</tbody></table></section>")
    assert not rows
    html.append("<footer>已核验的有限尺寸对照　·　含已揭盲结果，请勿用作后续计算输入。"
                "<br>Ising-MC-ED.zip　SHA-256　" + ARCHIVE + "</footer></body></html>")
    content = "\n".join(html).encode()
    if not DOCUMENT.exists():
        with DOCUMENT.open("xb") as f:
            f.write(content)
    assert DOCUMENT.read_bytes() == content
    print("PASS Ising v2 report", sha256(content).hexdigest())


if __name__ == "__main__":
    if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
        raise RuntimeError()
    render()
