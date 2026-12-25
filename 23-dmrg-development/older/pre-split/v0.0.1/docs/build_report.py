"""Build the Chinese science report from recorded results, without running physics.

Usage (from the version directory):
    <bundled-python> docs/build_report.py [--output docs/dqcp_dmrg_v001_report_zh.docx]

Only final records are read. Missing or rejected states are never promoted to
benchmarks or CFT data. Rendering and visual review are separate delivery gates.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from datetime import datetime
from pathlib import Path
import tomllib

from docx import Document
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

ROOT = Path(__file__).resolve().parents[1]
ORDER = ("vacuum", "V", "S", "T14", "current", "stress")
NAMES = {"vacuum": "真空", "V": "V", "S": "S", "T14": "T14", "current": "current", "stress": "stress"}


def read_toml(path):
    return tomllib.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


def fmt(value, digits=4):
    if value is None:
        return "未记录"
    if isinstance(value, bool):
        return "通过" if value else "未通过"
    if isinstance(value, (float, int)):
        if not math.isfinite(value):
            return str(value)
        if value == 0:
            return "0"
        if abs(value) < 1e-3 or abs(value) >= 1e5:
            return f"{value:.2e}"
        return f"{value:.{digits}f}".rstrip("0").rstrip(".")
    return str(value)


def latest(state):
    return (state.get("iterations") or [{}])[-1]


def maximum(values):
    finite = [abs(x) for x in values if isinstance(x, (int, float)) and math.isfinite(x)]
    return max(finite) if finite else None


def accepted(record):
    return not record.get("_stopped") and record.get("status") == "validated_at_recorded_tolerances" and record.get("validation", {}).get("passed") is True


def status(record):
    if record.get("_stopped"):
        return "未收敛 已停止"
    if accepted(record):
        return "历史验收记录" if fingerprints_changed(record) else "记录验收通过"
    if record.get("validation", {}).get("passed") is False:
        return "验收未通过"
    if record.get("N", 0) > 4 and maximum(latest(s).get("H_residual") for s in record.get("states", {}).values()) is not None:
        if maximum(latest(s).get("H_residual") for s in record.get("states", {}).values()) > .01:
            return "本地探测 未收敛"
    return {"running": "部分阶段已落盘", "computed_validation_required": "计算完成 待验收", "failed": "计算失败", "stopped": "已停止", "interrupted": "已中止", "stopped_not_converged": "未收敛 已停止", "stopped_nonconverged": "未收敛 已停止"}.get(record.get("status"), record.get("status", "未记录"))


def fingerprints_changed(record):
    changed = []
    for name, digest in record.get("validation", {}).get("source_sha256", {}).items():
        path = ROOT / "src" / name
        if not path.exists() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            changed.append(name)
    return changed


def shade(cell, fill):
    element = OxmlElement("w:shd")
    element.set(qn("w:fill"), fill)
    cell._tc.get_or_add_tcPr().append(element)


def set_font(run, size=None, bold=None):
    run.font.name = "Calibri"
    run._element.get_or_add_rPr().rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
    if size:
        run.font.size = Pt(size)
    if bold is not None:
        run.bold = bold


def paragraph(doc, text="", style=None, bold_lead=None):
    p = doc.add_paragraph(style=style)
    if bold_lead and text.startswith(bold_lead):
        set_font(p.add_run(bold_lead), bold=True)
        set_font(p.add_run(text[len(bold_lead):]))
    else:
        set_font(p.add_run(text))
    return p


def math_run(text):
    node = OxmlElement("m:r")
    tx = OxmlElement("m:t")
    tx.text = text
    tx.set(qn("xml:space"), "preserve")
    node.append(tx)
    return node


def math_container(tag, pieces):
    node = OxmlElement("m:" + tag)
    for piece in pieces if isinstance(pieces, (list, tuple)) else [pieces]:
        node.append(math_run(piece) if isinstance(piece, str) else piece)
    return node


def subscript(base, sub):
    node = OxmlElement("m:sSub")
    node.append(math_container("e", base))
    node.append(math_container("sub", sub))
    return node


def fraction(num, den):
    node = OxmlElement("m:f")
    node.append(math_container("num", num))
    node.append(math_container("den", den))
    return node


def square_root(value):
    node = OxmlElement("m:rad")
    props = OxmlElement("m:radPr")
    hide = OxmlElement("m:degHide")
    hide.set(qn("m:val"), "1")
    props.append(hide)
    node.append(props)
    node.append(OxmlElement("m:deg"))
    node.append(math_container("e", value))
    return node


def equation(doc, pieces):
    """Native editable Office Math with structural subscripts and fractions."""
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after = Pt(6)
    mp = OxmlElement("m:oMathPara")
    mo = math_container("oMath", pieces)
    mp.append(mo)
    p._p.append(mp)


def remove_paragraph_borders(doc):
    """Remove template Title/Subtitle rules, including inherited style borders."""
    for root in (doc.styles.element, doc._element):
        for node in list(root.iter(qn("w:pBdr"))):
            node.getparent().remove(node)


def table(doc, headers, rows, widths, size=9):
    t = doc.add_table(rows=1, cols=len(headers))
    t.autofit = False
    for c, width in zip(t.columns, widths):
        c.width = Cm(width)
    borders = OxmlElement("w:tblBorders")
    for side in ("top", "left", "bottom", "right", "insideH", "insideV"):
        e = OxmlElement("w:" + side)
        for key, val in (("val", "single"), ("sz", "4"), ("color", "D9D9D9")):
            e.set(qn("w:" + key), val)
        borders.append(e)
    t._tbl.tblPr.append(borders)
    repeat = OxmlElement("w:tblHeader")
    t.rows[0]._tr.get_or_add_trPr().append(repeat)
    for idx, values in enumerate([headers] + list(rows)):
        row = t.rows[0] if idx == 0 else t.add_row()
        trpr = row._tr.get_or_add_trPr()
        cant = OxmlElement("w:cantSplit")
        trpr.append(cant)
        for j, value in enumerate(values):
            c = row.cells[j]
            c.width = Cm(widths[j])
            c.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
            margins = OxmlElement("w:tcMar")
            for side, value_pad in (("top", "70"), ("bottom", "70"), ("left", "90"), ("right", "90")):
                e = OxmlElement("w:" + side)
                e.set(qn("w:w"), value_pad)
                e.set(qn("w:type"), "dxa")
                margins.append(e)
            c._tc.get_or_add_tcPr().append(margins)
            p = c.paragraphs[0]
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.12
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT if j == 0 or len(str(value)) > 19 else WD_ALIGN_PARAGRAPH.CENTER
            run = p.add_run(str(value))
            set_font(run, size, idx == 0)
            if idx == 0:
                shade(c, "233E53")
                run.font.color.rgb = RGBColor(255, 255, 255)
            elif idx % 2 == 0:
                shade(c, "F2F5F7")
    paragraph(doc, "").paragraph_format.space_after = Pt(1)
    return t


def heading(doc, text, page=False):
    if page:
        doc.add_page_break()
    doc.add_heading(text, level=1)


def code(doc, text):
    p = doc.add_paragraph(style="Code")
    r = p.add_run(text)
    r.font.name = "Consolas"
    r._element.get_or_add_rPr().rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
    r.font.size = Pt(8.5)


def hyperlink(doc, label, url):
    p = doc.add_paragraph(style="Reference")
    rid = p.part.relate_to(url, "http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink", is_external=True)
    link = OxmlElement("w:hyperlink")
    link.set(qn("r:id"), rid)
    r = OxmlElement("w:r")
    props = OxmlElement("w:rPr")
    fonts = OxmlElement("w:rFonts")
    fonts.set(qn("w:ascii"), "Calibri")
    fonts.set(qn("w:eastAsia"), "Microsoft YaHei")
    props.append(fonts)
    size = OxmlElement("w:sz")
    size.set(qn("w:val"), "18")
    props.append(size)
    r.append(props)
    tx = OxmlElement("w:t")
    tx.text = label + "  " + url
    r.append(tx)
    link.append(r)
    p._p.append(link)


def load_inputs():
    records = []
    for path in sorted((ROOT / "results").glob("*/results.toml")):
        rec = read_toml(path)
        rec["_name"] = path.parent.name
        rec["_path"] = path
        rec["_stopped"] = any(path.parent.glob("STOP_REASON*"))
        records.append(rec)
    receipts = []
    candidates = set((ROOT / "results").glob("*receipt*.toml"))
    candidates.update((ROOT / "results").glob("*/*receipt*.toml"))
    for path in sorted(candidates):
        receipts.append((path, read_toml(path)))
    return records, read_toml(ROOT / "results/tcc_bridge/summary.toml"), read_toml(ROOT / "results/cluster_setup/setup_report.toml"), receipts


def build(output):
    records, bridge, setup, receipts = load_inputs()
    by_name = {r["_name"]: r for r in records}
    small = [r for r in records if r.get("N", 99) <= 4 and "alt" not in r["_name"].lower()]
    good = [r for r in small if accepted(r)]
    # One current-source accepted observation per N in physical ratio tables.
    selected = []
    for n in sorted({r.get("N") for r in records if accepted(r)}):
        candidates = [r for r in records if accepted(r) and r.get("N") == n]
        preferred_name = {3: "N3_orbital_seed", 4: "N4_memory"}.get(n)
        preferred = next((r for r in candidates if r["_name"] == preferred_name), None)
        selected.append(preferred or max(candidates, key=lambda r: (not fingerprints_changed(r), r.get("finished", ""), r["_name"])))
    doc = Document()
    remove_paragraph_borders(doc)
    sec = doc.sections[0]
    sec.page_height, sec.page_width = Cm(29.7), Cm(21)
    sec.top_margin, sec.bottom_margin = Cm(1.8), Cm(1.75)
    sec.left_margin, sec.right_margin = Cm(2.0), Cm(2.0)
    sec.footer_distance = Cm(.8)
    for name in ("Normal", "Body Text", "Title", "Subtitle", "Heading 1", "Heading 2", "Caption"):
        st = doc.styles[name]
        st.font.name = "Calibri"
        st.font.color.rgb = RGBColor(0, 0, 0)
        st._element.get_or_add_rPr().rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
    normal = doc.styles["Normal"]
    normal.font.size = Pt(10.5)
    normal.paragraph_format.line_spacing = 1.2
    normal.paragraph_format.space_after = Pt(7)
    for name, size in (("Title", 22), ("Heading 1", 16), ("Heading 2", 12)):
        doc.styles[name].font.size = Pt(size)
        doc.styles[name].paragraph_format.space_before = Pt(8)
        doc.styles[name].paragraph_format.space_after = Pt(9)
    doc.styles["Title"].paragraph_format.space_before = Pt(0)
    for name in ("Code", "Reference"):
        if name not in doc.styles:
            doc.styles.add_style(name, 1)
        st = doc.styles[name]
        st.base_style = normal
        st.font.size = Pt(9)
        st.paragraph_format.line_spacing = 1.05
        st.paragraph_format.space_after = Pt(5)
    footer = sec.footer.paragraphs[0]
    footer.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    set_font(footer.add_run("dqcp_dmrg v0.0.1   |   "), 8)
    fld = OxmlElement("w:fldSimple")
    fld.set(qn("w:instr"), "PAGE")
    footer._p.append(fld)
    doc.core_properties.title = "SO5 DQCP 模糊球 DMRG 原型验证报告"
    doc.core_properties.subject = "dqcp_dmrg v0.0.1 小规模校验 本地容量试算 集群准备"
    doc.core_properties.author = ""

    # Page 1: purpose, physical convention and state targets.
    paragraph(doc, "SO5 DQCP 模糊球 DMRG 原型验证报告", "Title")
    paragraph(doc, "dqcp_dmrg v0.0.1    数据截点 " + datetime.now().strftime("%Y年%m月%d日 %H:%M"), "Subtitle")
    paragraph(doc, f"本版已建立独立的四味 SO(5) DQCP DMRG 原型。小尺寸结果中有 {len(good)} 组保留了独立验收通过记录；中尺寸计算、初始化改进和内存测量见后文。本轮只完成本地测试与报告整理，集群已完成环境准备，未提交 DQCP 科学计算任务。当前证据尚不足以形成大 N 临界谱结论。")
    paragraph(doc, "老师提出的分工是：用 DMRG 求每个尺寸最低 V、S、T14 标量，并保留 current 与 stress 能标；高阶激发态、完整 KK 塔、OPE 和谱窗口计数继续由 ED 路线承担。这样可以集中 DMRG 资源，同时用可完全对角化的小尺寸锁定模型与态身份。")
    doc.add_heading("模型与量子数", level=2)
    paragraph(doc, "N 表示最低 Landau level 的轨道数，每轨道四个味按轨道优先排列为 4N 个费米站点，半填充粒子数 Ne=2N。物理哈密顿量采用接触赝势 V0=1，配对矩阵只取 Ω13=Ω24=1 的单边约定；擅自反对称化会改变配对项归一化。")
    equation(doc, ["H = ", subscript("H", "den"), " − g ", subscript("H", "pair"), "       (g = 0.9)"])
    equation(doc, ["(", subscript("N", "e"), ", 2", subscript("L", "z"), ", ", subscript("Q", "13"), ", ", subscript("Q", "24"), "),    ", subscript("Q", "13"), " = ", subscript("n", "1"), " − ", subscript("n", "3"), ",    ", subscript("Q", "24"), " = ", subscript("n", "2"), " − ", subscript("n", "4")])
    paragraph(doc, "MPS 精确保留上述四个 U(1) 荷，不固定四个味的独立粒子数。SO(5) Casimir 采用向量 C2=2、对称无迹张量 C2=5 的约定。")
    table(doc, ["目标", "(2Lz Q13 Q24)", "C2", "L", "身份要求"], [
        ["真空", "0 0 0", "0", "0", "物理 PH 宇称 +"],
        ["V", "0 1 1", "2", "0", "物理 PH 宇称 −"],
        ["S", "0 0 0", "0", "0", "宇称 + 且与真空正交"],
        ["T14", "0 2 2", "5", "0", "物理 PH 宇称 +"],
        ["current", "2 2 0", "3", "1", "SO(5) 守恒流能标候选"],
        ["stress", "4 0 0", "0", "2", "应力张量能标候选"],
    ], [2.0, 4.0, 1.2, 1.1, 8.7])
    paragraph(doc, "T14 是 SO(5) 内部对称无迹张量中的标量，并非空间自旋为 2 的 stress tensor。g=0.9 目前仅用于算法验证，尚未进行临界耦合调谐或无穷尺寸外推。")

    # Page 2: independent checks and penalty failure.
    heading(doc, "独立校验与态身份", page=True)
    paragraph(doc, "求解时使用 Haux=H+λL L²+λC C2 选择目标荷扇区中的低 L、低 Casimir 态，S 另外施加真空投影惩罚。输出能量均重新测量原始 H，不能把辅助哈密顿量本征值当物理能量。惩罚系数必须经改变参数和独立诊断检验。")
    errs = [case.get("coefficient_gate", {}).get(kind, {}).get("max_abs") for case in bridge.get("cases", {}).values() for kind in ("density", "pairing", "casimir")]
    paragraph(doc, f"TCC 桥接校验状态为{fmt(bridge.get('passed'))}。N=3、4 将 TCC 两段算符展开到四味站点，与直接 Fock 算符逐项比较；密度、配对和 Casimir 系数的最大绝对差为 {fmt(maximum(errs))}。同时检查厄米性、有限系数与四个守恒荷的零位移。该检查锁定符号和归一化，独立于 DMRG 能量比较。")
    rows = []
    for rec in small:
        states = rec.get("states", {})
        ed = [s.get("ed", {}) for s in states.values()]
        residual = maximum(e.get("H_residual") for e in ed)
        rows.append([rec["_name"], status(rec), str(len(states)), fmt(maximum(e.get("energy_error") for e in ed)), fmt(residual)])
    table(doc, ["小尺寸记录", "验收", "态数", "最大能量差", "Fock H 残差"], rows or [["暂无记录", "未运行", "0", "未记录", "未记录"]], [3.2, 4.2, 1.3, 3.8, 4.5])
    paragraph(doc, "独立位串 ED 对原始 H 完整对角化，在真正简并子空间内用 L²、C2 和标量 PH 宇称分辨身份。DMRG 波函数与匹配子空间比较，ED 波函数不用于初始化 DMRG。S 对应真空以上的最低 singlet，因此在 singlet 序列中通常是第 2 态。")
    paragraph(doc, "验收程序重读检查点字节并重新计算实际荷、范数、原始能量、H/C2/L² 残差、键维数变化、标量宇称及 S 的真空重叠；同时核对检查点和源码 SHA。记录通过表示在记录容差内通过，并不保证激发态窗口完整。")
    alt = by_name.get("N3_alt", {})
    if alt:
        s = alt.get("states", {}).get("S", {})
        last, ed = latest(s), s.get("ed", {})
        cfg = alt.get("config", {})
        paragraph(doc, f"独立种子与弱惩罚试验 N3_alt 使用 seed={cfg.get('seed', '未记录')}、λL={fmt(cfg.get('lambda_L'))}、λC={fmt(cfg.get('lambda_C'))}，当前状态为{status(alt)}。S 的实测 C2={fmt(last.get('C2'))}、物理宇称={fmt(s.get('parity', {}).get('physical'))}，与目标 S 的 ED 能量差为 {fmt(ed.get('energy_error'))}，子空间重叠为 {fmt(ed.get('overlap'))}。")
        if abs(last.get("C2", 0)) > 1e-3 or (alt.get("validation", {}).get("passed") is False):
            paragraph(doc, "该试验没有得到合格的 S，不能因为能量已经稳定而接受。它说明弱 Casimir 惩罚会让零 Cartan 权重的向量分量侵入 singlet 搜索，要求用实测 Casimir 和宇称排除错误身份。该记录的自动维数栏不进入下文维数表。")
            base = by_name.get("N3_g090", {}).get("states", {})
            es = latest(base.get("S", {})).get("energy")
            ev = latest(base.get("V", {})).get("energy")
            if es is not None and ev is not None:
                paragraph(doc, f"在该 N=3 比较中，S 与 V 都有 L=0，而 C2 分别为 0 和 2。排除 V 的必要能量排序条件为 λC>(ES−EV)/2≈{fmt((es-ev)/2, 4)}；λC=1.25 不满足条件。这是惩罚选态失败的可解释实例，不是目标 S 的新低能解。")
    newseed = by_name.get("N3_orbital_seed", {})
    if newseed:
        cfg = newseed.get("config", {})
        paragraph(doc, f"新轨道 singlet 初态族的 N3_orbital_seed 复测状态为{status(newseed)}，λC={fmt(cfg.get('lambda_C'))}、真空投影权重={fmt(cfg.get('projector_weight'))}。已有 {len(newseed.get('states', {}))} 个态记录。该复测用于确认初态修改保持小 N 正确性，其成功与否按上表验收状态判定。")
    changed = [(r["_name"], fingerprints_changed(r)) for r in records if accepted(r)]
    changed = [(n, c) for n, c in changed if c]
    if changed:
        current = [r["_name"] for r in good if not fingerprints_changed(r)]
        paragraph(doc, "历史记录保留：" + "、".join(n for n, c in changed) + " 对应修改初始化之前的源码。" + ("当前源码另有 " + "、".join(current) + " 完成复测验收，后文每个 N 仅采用一组当前结果。" if current else "当前源码的复测状态按上表列出。"))
    paragraph(doc, "二阶矩残差在双精度下有相消底限，负的微小方差及由其裁零得到的残差 0 均不表示数学上精确。小 N 另用 Fock 矩阵直接作用残差交叉检查。")

    # Page 3: adaptive benchmark table and retained negative evidence.
    heading(doc, "本地中尺寸试算与初始化", page=True)
    paragraph(doc, "本地机器为 64 GB 内存、32 个逻辑线程。现有入口使用 4 个 Julia 线程，BLAS 线程由配置控制；机器线程数不等于每次计算实际使用的线程数。下表读取所有已落盘测试，未产生的态不计为完成。")
    rows = []
    for rec in records:
        states = rec.get("states", {})
        lasts = [latest(s) for s in states.values()]
        caps = sorted(set(v.get("chi_cap") for v in lasts if v.get("chi_cap") is not None))
        use = maximum(v.get("chi_used") for v in lasts)
        seconds = sum(v.get("seconds", 0) for s in states.values() for v in s.get("iterations", []))
        rows.append([rec["_name"], status(rec), " ".join(NAMES.get(k, k) for k in ORDER if k in states), "/".join(map(str, caps)) or "未记录", fmt(use, 0), fmt(maximum(v.get("H_residual") for v in lasts)), fmt(seconds / 60, 1)])
    table(doc, ["记录", "状态", "已有态", "χ上限", "χ实用", "最大H残差", "阶段分钟"], rows or [["暂无", "未运行", "无", "—", "—", "—", "—"]], [2.65, 3.0, 4.0, 1.5, 1.4, 2.35, 1.1], 8)
    paragraph(doc, "阶段时间为 results.toml 中各键维数阶段秒数之和，不包含全部启动、MPO 构建、验证及传输成本。它与下方监控所得整进程墙钟时间口径不同。")
    memory_paths = sorted((ROOT / "results").glob("*/memory.json"))
    if memory_paths:
        metric_rows, monitors = [], []
        for memory_path in memory_paths:
            memory = json.loads(memory_path.read_text(encoding="utf-8-sig"))
            values = [memory.get(k) for k in ("peak_working_set_bytes", "peak_pagefile_commit_bytes", "peak_private_sample_bytes")]
            metric_rows.append([memory_path.parent.name] + [fmt(v / 2**30, 3) if isinstance(v, (int, float)) else "未记录" for v in values] + [fmt(memory.get("wall_seconds", 0) / 60, 1), str(memory.get("exit_code", "未记录"))])
            monitors.append(memory_path.parent.name + " 结束查询" + fmt(memory.get("final_os_query_succeeded")))
        table(doc, ["进程监控", "驻留峰值GiB", "提交峰值GiB", "私有采样GiB", "墙钟分", "退出码"], metric_rows, [4.4, 2.7, 2.7, 2.7, 2.8, 1.7], 8.2)
        paragraph(doc, "驻留与提交峰值分别取 Windows PeakWorkingSetSize 与 PeakPagefileUsage 历史高水位；私有内存为每 200 ms 采样的 PrivateUsage 最大值，可能漏掉短暂峰值。" + "；".join(monitors) + "。范围为 Julia 主数值进程，排除单独预编译及并发进程。提交内存不是实际换出到磁盘的字节量；此前约 1.3 GB 瞬时观测不能作为峰值。")
    else:
        paragraph(doc, "N4 完整进程监控结果尚未落盘；当前不报告峰值内存。此前约 1.3 GB 只属于瞬时观测，不能当作进程峰值或完整工作流总内存。")
    negatives = [r for r in records if r.get("N") in (6, 8)]
    rows = []
    for rec in negatives:
        its = rec.get("states", {}).get("vacuum", {}).get("iterations", [])
        for it in its[-3:]:
            rows.append([rec["_name"], fmt(it.get("chi_cap"), 0), fmt(it.get("energy")), fmt(it.get("H_residual")), fmt(it.get("C2_residual")), fmt(it.get("L2_residual"))])
    if rows:
        table(doc, ["中尺寸真空记录", "χ上限", "E", "rH", "rC2", "rL²"], rows, [4.0, 1.5, 2.8, 2.9, 2.9, 2.9], 8.2)
    paragraph(doc, "原有占据数乘积初态的 N=6、8 试算因明显残差和错误量子数停止，保留以上负面证据，不能认定中尺寸已收敛。局部四个 U(1) 荷元组互不相同，保持全部荷的两站点随机门不能从该乘积态有效产生需要的占据混合；增加随机门次数不能解决这一结构限制。")
    equation(doc, ["|singlet⟩ = ", fraction("|13⟩ + |24⟩", square_root("2"))])
    paragraph(doc, "改进初态在每个轨道的四站点块内构造 SO(5) singlet，V 替换一个轨道为 |12⟩，T14 替换两个轨道；S 使用 singlet 初态族并继续与已收敛真空正交。该构造保持精确荷与目标 Casimir，但通常不保证初态是 L² 本征态，后续仍需测量全部残差。新初态族是确定性的，seed 参数本身不代表新的独立初态。")
    if "N6_orbital_seed" in by_name:
        probe = by_name["N6_orbital_seed"]
        final = latest(probe.get("states", {}).get("vacuum", {}))
        paragraph(doc, f"新初态 N=6 有限探测状态为{status(probe)}：χ={fmt(final.get('chi_cap'), 0)} 时 H 残差 {fmt(final.get('H_residual'))}。即使部分阶段能量略低，也不能认定实现了稳定改进或收敛；该探测只计入算法诊断，不产生可用外推数据。")

    # Page 4: only accepted finite-N calibration ratios.
    heading(doc, "有限尺寸能标与维数代理", page=True)
    paragraph(doc, "对已验收且同时具备真空、current、stress 的记录，先取原始 H 的能隙，再分别用三维 CFT 中守恒流维数 2 和应力张量维数 3 定义有限 N 比值。这里给出的维数代理用于诊断能标一致性，不是临界理论的最终结果。")
    equation(doc, [subscript("ε", "X"), " = ", subscript("E", "X"), " − ", subscript("E", "0"), ",    ", subscript("Δ", "X"), "(current) = ", fraction(["2", subscript("ε", "X")], subscript("ε", "current"))])
    equation(doc, [subscript("Δ", "X"), "(stress) = ", fraction(["3", subscript("ε", "X")], subscript("ε", "stress"))])
    rows = []
    for rec in selected:
        dims = rec.get("dimensions", {})
        for target in ("V", "S", "T14"):
            d = dims.get(target, {})
            if d:
                rows.append([rec["_name"], target, fmt(d.get("gap"), 6), fmt(d.get("delta_current"), 6), fmt(d.get("delta_stress"), 6)])
    table(doc, ["验收记录", "目标", "原始能隙", "current 能标", "stress 能标"], rows or [["尚无合格完整记录", "—", "—", "—", "—"]], [4.4, 1.6, 3.6, 3.7, 3.7])
    rows = []
    for rec in selected:
        if rec.get("dimensions", {}).get("current_gap"):
            d = rec["dimensions"]
            ej, et = d.get("current_gap"), d.get("stress_gap")
            mismatch = et / ej - 1.5 if ej and et is not None else None
            rows.append([rec["_name"], fmt(ej, 6), fmt(et, 6), fmt(mismatch, 6)])
    table(doc, ["验收记录", "εcurrent", "εstress", "εstress/εcurrent − 1.5"], rows or [["未取得双能标", "—", "—", "—"]], [4.4, 3.6, 3.6, 5.4])
    paragraph(doc, "两套能标的差异同时受到有限尺寸、耦合偏离临界点、候选态身份和 DMRG 误差影响。小 N 中两套结果接近仅说明当前能标较为一致，不能单独证明共形对称性或确定普适类。反之，偏差必须保留并分析，不能挑选更接近目标数值的能标。")
    paragraph(doc, "当前固定 g=0.9；尚未进行跨 g 扫描，未构造随 N 漂移的临界耦合估计，未拟合 1/N 或其他修正项。N=3、4 的两点结果不能支撑可靠无穷尺寸外推。中尺寸未验收记录和身份错误的 N3_alt S 不进入本表，也不参加物理拟合。")
    paragraph(doc, "S/V/T14 的最低态还需通过跨 N 连续追踪与后裔排查，确认可与所讨论的 primary 对应。不能把所有标量自动解释为 primary；current、stress 同样需要结合表示、自旋和尺度行为确认。")

    # Page 5: article and code comparison.
    heading(doc, "论文经验与公开代码边界", page=True)
    paragraph(doc, "O(2) 模糊球 ED/DMRG 论文 arXiv:2604.18705v4 的附录 C 提供了重要实现参照：使用 3N 站点、Ne=N 的链，报告的最大键维数为 χ=3072，论文中 O(2) 计算达到 N=28。该结果属于其具体模型、目标态和数值设置。")
    table(doc, ["项目", "O2 论文路线", "本 SO5 DQCP 原型"], [
        ["每轨道味数", "3", "4"],
        ["链长与填充", "3N 与 Ne=N", "4N 与 Ne=2N"],
        ["较大尺寸证据", "论文报告 N=28", "仅以本报告已验收记录为准"],
        ["χ参考", "报告 χ最高 3072", "不能按比例保证同等可达规模"],
        ["目标", "论文对应 O2 模型", "SO5 DQCP 的 V S T14 与能标"],
    ], [3.4, 6.5, 7.1])
    paragraph(doc, "链长、半填充构型空间、非局域相互作用、目标表示和纠缠结构均不同，不能把 O(2) 的 N=28 直接当作 SO(5) 的容量承诺。当前实现只有 Abelian 荷分块，尚未使用完整非 Abelian SO(5) 对称 MPS；长程 MPO 和激发态正交化都可能成为主要成本。")
    paragraph(doc, "2026年10月15日公开核查的 FuzzifiED 版本为 2.0.1，固定提交为 3c84750fa9c4f439f6e3c77e7f80fda2288f0f45，最新提交日期为10月4日。直接 DMRG 教程、EasySweep 教程和 EasySweep 实现与本地 1.3.0 副本在统一换行后相同；公开 SO(5) 示例仍是 ED 谱计算。版号更新本身不代表已有可直接使用的 SO(5) DMRG 生产流程。")
    paragraph(doc, "本原型使用独立 Project 与 Manifest 固定 Julia 1.11.7、FuzzifiED 1.3.0、ITensors 0.9.30、ITensorMPS 0.3.45。桥接门使用的核查环境版本与生产 DMRG 环境分开记录，不能把桥接所载 2.0.1 误写成当前 DMRG 依赖版本。")
    paragraph(doc, "截至该次检索，尚未找到可以确认对应 O(2) 论文完整 ED/DMRG 实现的公开仓库。Slava Rychkov 的 conformal-perturbation-theory-for-fuzzy-sphere 仓库含相关 CPT.nb 解析计算，不能替代论文的完整数值程序。")
    paragraph(doc, "SO(5) DQCP 与 O(5) Wilson–Fisher 的算符和数值比较必须区分。共同的 SO(5) 表示标签不能确保普适类相同；本报告不以 O(5) WF 数值替代 DQCP 的预期值。QMC 与 bootstrap 的具体模型、算符定义、假设及可比较数值尚未选定，当前不写入目标区间。")

    # Page 6: setup versus scientific jobs and reproducibility.
    heading(doc, "集群状态与复现入口", page=True)
    paragraph(doc, f"独立环境准备任务 {setup.get('job_id', '未记录')} 的 smoke test 状态为{fmt(setup.get('passed'))}，记录 Julia {setup.get('julia_version', '未记录')}。此前任务 4067 因 DNS 访问失败，后续通过暂存源码与独立 depot 完成环境准备。准备成功仅证明依赖加载与简单张量运算可用。")
    if receipts:
        for path, receipt in receipts:
            parts = [f"{k}={fmt(receipt[k])}" for k in ("job_id", "status", "N", "g", "partition", "submitted_utc") if k in receipt]
            paragraph(doc, "科学任务回执 " + path.relative_to(ROOT).as_posix() + "：" + ("；".join(parts) or "已保存回执，尚无统一状态字段") + "。任务提交或排队不表示计算完成，验收以该任务的结果与 validator 记录为准。")
    else:
        paragraph(doc, "本轮未提交任何 DQCP 集群科学计算任务，环境准备任务不是大 N 物理基准。较大尺寸计划暂缓；当前交付范围为本地测试与详细报告。")
    paragraph(doc, "已备好的集群入口在 Slurm 分配中运行；默认单节点 16 CPU、64 GB、12 小时，可由提交参数覆盖。它核查独立工程与依赖版本，保持首个 depot 可写且独立，以离线方式运行；Windows 输出目录会被重定向为当前任务的结果目录，并保存源配置与解析后的配置。本报告仅说明入口，不执行提交。")
    doc.add_heading("本地复现", level=2)
    code(doc, "./scripts/run_local.ps1 -Config ./pilot_N3.toml\n./scripts/run_local.ps1 -Config ./pilot_N4.toml\n./scripts/run_local.ps1 -Config ./local_N6.toml\n./scripts/run_local.ps1 -Config ./local_N8.toml")
    code(doc, "julia --project=. --threads=4 scripts/validate.jl <结果目录>")
    paragraph(doc, "首次使用应在独立环境中 instantiate，之后沿用冻结 Manifest。通用入口为 scripts/run.jl config.toml；本地 PowerShell 包装器配置了当前机器的 Julia 路径，换机时通过 -Julia 参数覆盖，并设置该机器可用的独立 JULIA_DEPOT_PATH。")
    doc.add_heading("集群复现与结果绑定", level=2)
    code(doc, "sbatch scripts/run_cluster.sbatch <集群配置.toml>")
    paragraph(doc, "提交前确认配置文件存在，资源与目标态清单匹配。保留 run.log、source_sha256.txt、config.source.toml、config.resolved.toml、results.toml、检查点及独立验收输出。科学状态至少区分已提交、阶段落盘、计算完成待验收、记录验收通过和验收失败。")
    paragraph(doc, "代码版本标识为 dqcp_dmrg v0.0.1，目前没有已发布的 Git 提交；复现应以保存的源码、配置、Manifest 与 SHA 绑定为准。")
    manifest = ROOT / "Manifest.toml"
    paragraph(doc, "当前 Manifest SHA256  " + hashlib.sha256(manifest.read_bytes()).hexdigest(), "Reference")
    if setup.get("manifest_sha256"):
        paragraph(doc, "集群准备 Manifest SHA256  " + setup["manifest_sha256"], "Reference")
    paragraph(doc, "续算核查模型、耦合、惩罚、seed、cutoff、sweep 数与检查点 SHA；可增加键维数阶段。真空改变后 S 必须重做。当前按键维数阶段保存，尚不支持任意 sweep 中途恢复，因此大 N 任务应选择可在时限内完成的阶段长度。")

    # Page 7: scientific acceptance and compact reference list.
    heading(doc, "后续科学验收与文献", page=True)
    paragraph(doc, "下一步先让新轨道 singlet 初态通过 N=3、4 的同一套 ED 与宇称校验，再在 N=6、8 上比较初态、惩罚和键维数。只有当真空与目标激发态的 H/C2/L² 残差、标量宇称、S 正交性和跨 χ 稳定性都满足容差，才把该尺寸计入可用物理数据。")
    paragraph(doc, "N=10 及以上集群试算暂缓，后续须以中尺寸验收和资源测量为依据再决定。若以后开展，先用保守阶段测量耗时、实际 χ、MPO 维数及峰值内存，再决定是否增加 χ 或 N。高 χ 时当前标量 PH 的四站点稠密收缩可能显著增加成本，应单独计时；不能只依据 DMRG sweep 的耗时估算任务预算。")
    table(doc, ["误差或风险", "验收与研究要求"], [
        ["DMRG 截断与局部极小", "跨 χ 与不同初态比较；重算物理残差；不以能量平台单独验收"],
        ["错误表示或激发态", "实测 C2 L² PH；S 与真空正交；追踪相邻尺寸的态身份"],
        ["g 偏离临界点", "在每个 N 先收敛算法，再研究 g 扫描及临界点漂移"],
        ["有限 N 拟合", "达到足够尺寸后比较修正形式与拟合窗口，分别报告系统差异"],
        ["外部数值比较", "固定 QMC 或 bootstrap 的模型 算符与假设；不可按目标维数强行调参"],
    ], [4.2, 12.8])
    paragraph(doc, "最终误差应分开报告 DMRG 数值误差、临界耦合不确定性、有限尺寸外推及态身份不确定性。若先用 V/S/T 的外部目标值调参，再把吻合当作独立证据，会形成循环论证。最低态 DMRG 的成功也不能替代 ED 的高阶谱、KK 塔和 OPE 检查。")
    doc.add_heading("参考论文与公开代码", level=2)
    hyperlink(doc, "[1] O2 模糊球 ED DMRG 论文 v4 附录 C", "https://arxiv.org/pdf/2604.18705v4")
    hyperlink(doc, "[2] SO5 DQCP 模糊球原始论文", "https://arxiv.org/abs/2306.16435")
    hyperlink(doc, "[3] FuzzifiED 本次公开核查固定提交", "https://github.com/FuzzifiED/FuzzifiED.jl/tree/3c84750fa9c4f439f6e3c77e7f80fda2288f0f45")
    paragraph(doc, "对应代码路径：examples/tutorial_ising_dmrg.jl；examples/tutorial_ising_dmrg_easysweep.jl；examples/so5_dqcp_spectrum.jl。", "Reference")
    hyperlink(doc, "[4] 模糊球共形微扰论解析代码 CPT notebook", "https://github.com/Slava-Rychkov/conformal-perturbation-theory-for-fuzzy-sphere")
    paragraph(doc, "本地证据索引：results/*/results.toml 为阶段测量与验收记录；results/tcc_bridge/summary.toml 为算符桥接；results/cluster_setup/setup_report.toml 为独立环境准备。正文中的计算状态与数字由生成时存在的记录读取。", "Reference")
    output.parent.mkdir(parents=True, exist_ok=True)
    remove_paragraph_borders(doc)
    doc.save(output)
    print(output)
    print(f"Read {len(records)} result records; {sum(accepted(r) for r in records)} accepted records; {len(receipts)} science receipts.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / "docs/dqcp_dmrg_v001_report_zh.docx")
    args = parser.parse_args()
    build(args.output.resolve())
