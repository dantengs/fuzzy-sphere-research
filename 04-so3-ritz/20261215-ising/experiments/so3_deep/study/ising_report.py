"""Render only the 54 released rows. No estimation or selection of runs."""
import csv
from hashlib import sha256
from html import escape
from io import StringIO
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
SRC = ROOT / "experiments/so3_deep/ising"
DATA = ROOT / "scratch/so3_ising/benchmark1"
DOCUMENT = DATA.parent / "Ising-MC-ED.html"
ARCHIVE = "55ace5f31aa6a00dbb9d55db974a4e1587d10e8e37e44728f97bf42b2e5f77c3"
TITLES = {"Delta_sigma":"Δσ", "Delta_epsilon":"Δε", "gap_sigma":"σ 能隙",
          "gap_epsilon":"ε 能隙", "gap_T":"T 能隙", "E0":"E₀", "Esigma":"Eσ",
          "Eepsilon":"Eε", "ET":"Eᵀ"}
COLUMNS = ["N","quantity","MC","SE","trial_sum","ED","MC_minus_sum",
           "sum_minus_ED","MC_minus_ED","MC_minus_sum_over_SE","warnings"]
HEADER = ["N","量","MC","标准误","同空间全和","完整 ED","MC − 全和","全和 − ED","MC − ED","抽样差 / 标准误","预警"]

INTRO = """<!doctype html>
<html lang="zh-CN"><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">
<title>模糊球 Ising　MC 与 ED 对照</title>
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
td:nth-child(6){font-weight:bold}td:last-child{white-space:normal;min-width:125px;font-size:12px;color:#894012;
overflow-wrap:anywhere}tr.sep{border-top:2px solid #78949e}
footer{font-size:13px;margin-top:20px;overflow-wrap:anywhere}
@page{size:A4 landscape;margin:10mm}
@media print{body{padding:0;font-size:10pt}section{overflow:visible;border:0}table{font-size:8pt}
td,th{padding:3px}th,td:last-child{font-size:8pt}h2{margin-top:10px;break-after:avoid}
tr{break-inside:avoid}nav{display:none}.new{break-before:page}}
</style><body><header><h1>模糊球 Ising　MC 与 ED 对照</h1>
<p>N 个轨道上放 N 个自旋二分量费米子。赝势 V₀ = 4.75、V₁ = 1，横场 h = 3.16。每个尺寸单独比较。</p>
<p><b>怎么读这张表</b>　蒙特卡洛抽样（MC）与同一试探空间的逐项全和之差反映抽样影响。全和与完整精确对角化（ED）之差反映试探空间的限制。标准误只度量前者。</p>
<p><b>定标</b>　对 X = σ、ε，有限尺寸有效维数 Δ<sub>X</sub> = 3 (E<sub>X</sub> − E₀) / (E<sub>T</sub> − E₀)。
E₀、Eε 取自旋交换偶、总角动量 ℓ = 0 扇区的最低两根。σ 取交换奇、ℓ = 0 扇区的最低根，T 取交换偶、ℓ = 2 扇区的最低根。各列使用各自的基态和 T。
能级排序本身不能证明初级算符身份。</p>
<p><b>统计</b>　两个独立种子各 64 块，每个非空层每块 512 次抽样。先平均矩阵再求谱，删去同一块重算全部量。
两种深度共享样本。深度 3 为主结果，深度 6 只作诊断。</p>
<p><b>预警</b>　pool、first、second 分别指合并样本、第一次和第二次重复。
bias 表示删组偏差超过半个标准误加 10⁻⁹，floor 表示标准误不超过 10⁻⁹，只有合并样本触发 floor 时不列标准化差值。<br>
low_denominator 表示 T 能隙不超过其标准误的 5 倍，replica_disagreement 表示两次重复之差的绝对值超过误差平方和开根的 4 倍加 10⁻⁹。
预警按各行原样列出。空白的预警栏用短横线表示。悬停数值查看原表精度。</p>
<nav><a href="#main">主结果</a><a href="#diag">深度诊断</a><a href="#energy">能隙与能级</a>
<a href="benchmark1/comparison.csv">原始对照表</a><a href="benchmark1/Ising-MC-ED.zip">核验归档</a></nav></header>
"""


def load():
    subprocess.run([sys.executable, "-I", "-B", "-S", SRC/"verify_table.py",
                    "committed", ARCHIVE], cwd=ROOT, check=True)
    raw = (DATA/"comparison.csv").read_bytes()
    stamp = json.loads((SRC/"benchmark1.json").read_bytes())
    assert stamp["archive"] == ARCHIVE
    assert sha256(raw).hexdigest() == stamp["members"]["comparison.csv"]
    rows = list(csv.DictReader(StringIO(raw.decode("utf-8-sig"))))
    lookup = {(r["N"], r["depth"], r["quantity"]):r for r in rows}
    assert len(lookup) == len(rows) == 54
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
    rows = load()
    html = [INTRO]
    groups = [("main","有效维数 · 主结果", "3", list(TITLES)[:2]),
              ("diag","有效维数 · 诊断", "6", list(TITLES)[:2]),
              ("energy","能隙与能级 · 主结果", "3", list(TITLES)[2:]),
              ("energy6","能隙与能级 · 诊断", "6", list(TITLES)[2:])]
    for anchor, heading, depth, fields in groups:
        css = ' class="new"' if anchor.startswith("energy") else ""
        html.append(f'<h2 id="{anchor}"{css}>{heading}　深度 {depth}</h2>')
        html.append("<section><table><thead><tr>" + "".join("<th>"+h+"</th>" for h in HEADER)
                    + "</tr></thead><tbody>")
        for n in "456":
            for q in fields:
                row = rows.pop((n, depth, q))
                assert row["role"] == ("primary" if depth=="3" else "diagnostic")
                sep = ' class="sep"' if q == fields[0] else ""
                html.append(f'<tr data-key="{n}/{depth}/{q}"{sep}>' +
                            "".join(cell(k,row[k]) for k in COLUMNS) + "</tr>")
        html.append("</tbody></table></section>")
    assert not rows
    html.append("<footer>已核验的有限尺寸对照　·　含已揭盲结果，请勿用作后续计算输入。"
                "<br>Ising-MC-ED.zip　SHA-256　" + ARCHIVE + "</footer></body></html>")
    content = "\n".join(html).encode()
    if not DOCUMENT.exists():
        with DOCUMENT.open("xb") as f:
            f.write(content)
    assert DOCUMENT.read_bytes() == content
    print("PASS Ising report", sha256(content).hexdigest())


if __name__ == "__main__":
    if not (__debug__ and sys.flags.isolated and sys.flags.no_site and sys.dont_write_bytecode):
        raise RuntimeError()
    render()
