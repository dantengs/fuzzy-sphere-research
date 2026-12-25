> Gemini 辅助的历史分析记录。保留下列推导、代码与当时的判断。复核结论见[报告](README.md)。

1. **概要**：已完成论文全文与图源结构核查，现交付冻结版分析方案及完整取数与统计检验代码。
2. **最关键的细节**：
   - 已从 `main.tex` 与 `fig2.pdf` 矢量流确认 $\mathrm{SO}(5)\cong\mathrm{Sp}(2)/\mathbb{Z}_2$ 主图为图 2（观测量 $Q_{7/8,3/8}$，8 个尺寸 $N_{\mathrm{orb}}\in\{7,13,25,49,69,97,137,193\}$，16 个耦合角 $\theta\in\{\pi/32,\dots,15\pi/32,255\pi/512\}$，共 128 组均值与误差），无外部原作者数据表，矢量流保留约 10 位有效数字且无截断。
   - 方案与代码完全基于刻度坐标提取数据，自动剔除图中粉色自举标记与黑色幺正界线，严守零外部先验约束，并同步提取同批模拟的图 S1/E1/S2 辅助比率用于交叉检验。
   - 代码一次完成：128 点精确取数、论文式(5)(6)流速逐点复核与偏差审计、含未知有限尺寸修正指数 $\eta$ 的剖面似然外推、实固定点/复固定点慢流/单调慢流模型判别、$(\Delta_\phi,\Delta_s,\omega)$ 可辨识性检验及注入-恢复统计功效实验。
3. **可能会出问题的细节**：
   - 论文相邻尺寸对共享同一 $N_{\mathrm{orb}}$（如 $(49,97)$ 与 $(97,193)$ 共享 $97$）产生负统计协方差，且 $N_{\mathrm{orb}}\in[25,193]$ 线性尺度跨度仅 $\ell_{\max}/\ell_{\min}=2.78$，代码已显式纳入精确协方差并直接对 8 个独立尺寸原始观测积分拟合。
   - 图 E1 中 $R_{012},R_{0123}$ 纵轴为对数坐标，解析器已在转换后的数据空间恢复对称统计误差并校验非对称度。


---

### 一、独立取数与无先验统计分析方案（计算前冻结）

1. **矢量精确取数与零先验校准（Module 1）**
   - 直接解析 `raw/eprint_src/fig2.pdf` 完整底层 PDF 内容流与 `XObject` 标记变换矩阵（CTM），仅由印刷坐标轴刻度线及标签（图 2a：$\theta\in\{0,\pi/2\}$，$Q\in\{0.5,0.9\}$；图 2b：$\bar g\in\{0,0.2,0.4,0.6\}$，$\beta_{\bar g}\in\{-0.4,-0.2,0\}$）建立仿射映射，完全排除黑色幺正界与粉色自举线/星号。
   - 逐点核验标记中心与误差棒上下端点对称性 $|y_{\mathrm{mid}}-y_{\mathrm{marker}}|$，提取图 2a 全部 $8\times 16=128$ 个 $(Q_{7/8,3/8}\pm\sigma_Q)$ 与图 2b 全部 $6\times 16+16=112$ 个已发表流速点；同步提取同批模拟的图 S1（$Q_{1,1/2},Q_{1,7/12},Q_{7/8,1/2},Q_{7/8,3/8}$）、图 E1（$R_A,R_{012},R_{0123}$）与图 S2（$N_{\mathrm{orb}}=193$ 两点关联函数）作为跨观测量内禀诊断。
2. **论文流速估计量逐点复核与系统偏差审计（Module 2）**
   - 按论文 $\ell=\sqrt{N_{\mathrm{orb}}}$、$\bar g=1-Q_{7/8,3/8}$ 独立重算式(5) 6 组尺寸对有限差分 $\beta_{\bar g}^{\mathrm{fd}}(\bar g_{\mathrm{av}})$ 与式(6) 多尺寸幂律回归 $\beta_{\bar g}^{\mathrm{fit}}(\bar g_{\mathrm{av}})$（检验 $\ln\bar g$ 加权最小二乘、直接非线性幂律拟合、直接线性斜率拟合及协方差传播口径），与图 2b 矢量值逐点比对。
   - 审计式(6) 在各 $\theta$ 处的拟合优度 $\chi^2/\mathrm{dof}$、端点算术平均 $\bar g_{\mathrm{av}}$ 相对逆方差加权中心 $\bar g_w$ 的横轴偏移，以及拟合窗口下限 $N_{\mathrm{orb}}^{\min}\in\{7,13,25,49,69\}$ 的稳定性。
3. **未知有限尺寸修正下实零点与斜率的可确定性检验（Module 3）**
   - 构造考虑共享尺寸精确协方差的固定重整化耦合插值流 $\beta_{\mathrm{eff}}(\bar g_0,\bar\ell)$（以及完全无重叠独立尺寸对 $\{(7,13),(25,49),(69,97),(137,193)\}$），对未知修正指数 $\eta\in[0.15,3.0]$ 做剖面似然外推 $\beta_{\mathrm{eff}}(\bar g_0,\bar\ell)=\beta_\infty(\bar g_0)+c_1\bar\ell^{-\eta}$。
   - 定量判定：(i) 剖面化未知 $\eta$ 后，$\max_{\bar g_0}\beta_\infty(\bar g_0)$ 的 95% 置信区间是否跨零；(ii) 若某 $(\eta,N_{\mathrm{orb}}^{\min})$ 允许实零点 $\bar g^*$，其零点位置 $\bar g^*$ 与斜率 $\beta'_\infty(\bar g^*)$ 随 $\eta$ 的漂移幅度与条件数；(iii) 对比含短程解析背景 $R^{-2+2\Delta_\phi}$ 的 $R_A$ 伪交叉漂移与消背景比率 $R_{012},R_{0123},Q_{\gamma,\gamma'}$。
4. **流态物理机制判别：实固定点 vs 复固定点慢流 vs 单调慢流（Module 4）**
   - 避开有限差分离散近似，直接对独立原始数据 $\bar g(\theta_k,\ell_i)$ 数值积分单参数 RG 微分方程 $\frac{dg}{d\ln\ell}=\beta_\infty(g)$ 并附加可选有限尺寸修正 $(c_0+c_1(g-0.35))(\ell/\ell_{\mathrm{ref}})^{-\eta}$。
   - 在 $N_{\mathrm{orb}}\ge 13,25,49$ 下对比五类嵌套/竞争模型：**H1a**（扫描区间内实固定点）、**H1b**（区间外实固定点 $\bar g^*>\bar g_{\max}$）、**H2**（复固定点对/二次慢流瓶颈 $\beta_\infty=-\epsilon-\kappa(g-g_m)^2+b_3(g-g_m)^3,\ \epsilon,\kappa>0$）、**H3**（无局部极大值的单调/Nordic 慢流）、**H4**（临界相切碰撞双零点 $\epsilon=0$），以及锚定有序相不动点 $\beta_\infty(0)=0$ 的统一多项式 $\beta_\infty(g)=-g(a_0+a_1 g+a_2 g^2)$（直接检验判别式 $\Delta_{\mathrm{disc}}=a_1^2-4a_0a_2$ 的符号与置信区间）。
   - 同时执行**大尺寸留出预测检验**（仅用 $N_{\mathrm{orb}}\le 97$ 训练，检验对 $N_{\mathrm{orb}}\in\{137,193\}$ 的外推预测 $\chi^2_{\mathrm{pred}}/N_{\mathrm{test}}$）。
5. **$(\Delta_\phi,\Delta_s,\omega)$ 独立估计测试与注入-恢复功效证明（Module 5）**
   - 由论文球面共形公式 $Q^*_{\gamma,\gamma'}=[\sin(\gamma'\pi/2)/\sin(\gamma\pi/2)]^{2\Delta_\phi}$ 与式(11) 无参数反解有效标度维数 $\Delta_{\phi,\mathrm{eff}}(\theta,N_{\mathrm{orb}})$，检查随 $N_{\mathrm{orb}}$ 是否收敛及 6 种不同关联比率间的一致性，并用图 S2（$N_{\mathrm{orb}}=193$）弦距幂律斜率独立核对。
   - 在强行假设实临界/多临界点（不稳定不动点 $\Delta_s=3-y_s<3$ 含无关修正 $\omega$，或稳定不动点 $\Delta_s=3+\omega>3$）下执行二维有限尺寸标度（FSS）全局拟合，输出 Hessian 条件数、参数相关矩阵、剖面似然区间与窗口漂移。
   - 利用图 2a 实测网格与真实误差矩阵 $\sigma_{ki}$ 做 **200 次合成数据注入-恢复实验**，定量测定当前尺寸上限 $N_{\mathrm{orb}}\le 193$ 区分“慢有限尺寸修正实不动点”与“复不动点慢流”的误判率。

---

### 二、可运行完整取数与统计分析代码（`phase1_extract_and_analyze.py`）

```python
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Phase 1B: Independent Vector Data Extraction, Flow-Rate Replication, and Prior-Free
Finite-Size RG / Scaling Audit of arXiv:2612.27410v1 (SO(5) ~= Sp(2)/Z2 Fuzzy-Sphere HMC).

Strictly operates in the current working directory using only ./raw/eprint_src/*.pdf.
Excludes all external literature inputs, bootstrap predictions, and theoretical markers.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import fitz  # PyMuPDF
import numpy as np
import pandas as pd
from scipy.optimize import least_squares, minimize_scalar
from scipy.interpolate import PchipInterpolator
from scipy.stats import chi2 as chi2_dist


def configure_utf8() -> None:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    if hasattr(sys.stderr, "reconfigure"):
        sys.stderr.reconfigure(encoding="utf-8", errors="replace")


# =============================================================================
# 1. Exact Matplotlib-PDF Content Stream Parser + PyMuPDF Text Calibration
# =============================================================================

TOKEN_RE = re.compile(
    r"""
    \((?:\\.|[^\\()])*\)               | # PDF string literal
    \[[^\]]*\]                         | # PDF array literal
    /[A-Za-z0-9_.-]+                   | # PDF name
    [-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)? | # Number
    [A-Za-z*'"]+                         # PDF operator
    """,
    re.VERBOSE | re.DOTALL,
)


def is_number(tok: str) -> bool:
    if not tok:
        return False
    c = tok[0]
    return c.isdigit() or (c in "+-." and len(tok) > 1 and (tok[1].isdigit() or tok[1] == "."))


def mat_mul(m1: List[float], m2: List[float]) -> List[float]:
    a1, b1, c1, d1, e1, f1 = m1
    a2, b2, c2, d2, e2, f2 = m2
    return [
        a1 * a2 + b1 * c2,
        a1 * b2 + b1 * d2,
        c1 * a2 + d1 * c2,
        c1 * b2 + d1 * d2,
        e1 * a2 + f1 * c2 + e2,
        e1 * b2 + f1 * d2 + f2,
    ]


def apply_ctm(ctm: List[float], x: float, y: float) -> Tuple[float, float]:
    return (x * ctm[0] + y * ctm[2] + ctm[4], x * ctm[1] + y * ctm[3] + ctm[5])


def classify_xobject_markers(doc: fitz.Document, page: fitz.Page) -> Dict[str, str]:
    """Classify Form XObject markers (/M0, /M1, ...) into circle, square, star, polygon, or cap."""
    kinds: Dict[str, str] = {}
    for item in page.get_xobjects():
        xref = item[0]
        name = "/" + str(item[1])
        try:
            s = doc.xref_stream(xref).decode("latin1", errors="replace")
        except Exception:
            kinds[name] = "unknown"
            continue
        has_close = bool(re.search(r"(?:^|\s)h(?:\s|$)", s))
        has_curve = bool(re.search(r"(?:^|\s)c(?:\s|$)", s))
        lines_cnt = len(re.findall(r"(?:^|\s)l(?:\s|$)", s))
        if not has_close:
            kinds[name] = "cap"
        elif has_curve:
            kinds[name] = "circle"
        elif lines_cnt in (3, 4):
            kinds[name] = "square"
        elif lines_cnt >= 8:
            kinds[name] = "star"
        else:
            kinds[name] = "polygon"
    return kinds


@dataclass
class StrokeSeg:
    x1: float
    y1: float
    x2: float
    y2: float
    rgb: Tuple[float, float, float]
    dashed: bool
    lw: float
    clip: Optional[Tuple[float, float, float, float]]


@dataclass
class PolyPath:
    pts: List[Tuple[float, float]]
    stroke_rgb: Tuple[float, float, float]
    fill_rgb: Tuple[float, float, float]
    stroked: bool
    filled: bool
    closed: bool
    has_curve: bool
    dashed: bool
    clip: Optional[Tuple[float, float, float, float]]


@dataclass
class MarkerHit:
    name: str
    kind: str
    x: float
    y: float
    fill_rgb: Tuple[float, float, float]
    stroke_rgb: Tuple[float, float, float]
    clip: Optional[Tuple[float, float, float, float]]


def parse_pdf_page_primitives(pdf_path: Path) -> Dict[str, Any]:
    doc = fitz.open(str(pdf_path))
    page = doc[0]
    width_pt = float(page.rect.width)
    height_pt = float(page.rect.height)
    xobj_kinds = classify_xobject_markers(doc, page)
    stream_txt = page.read_contents().decode("latin1", errors="replace")

    state = {
        "ctm": [1.0, 0.0, 0.0, 1.0, 0.0, 0.0],
        "s_rgb": (0.0, 0.0, 0.0),
        "f_rgb": (0.0, 0.0, 0.0),
        "dashed": False,
        "lw": 1.0,
        "clip": None,
    }
    stack: List[Dict[str, Any]] = []
    operands: List[str] = []

    cur_pts: List[Tuple[float, float]] = []
    cur_closed = False
    cur_curve = False
    last_rect: Optional[Tuple[float, float, float, float]] = None
    pending_clip = False

    segments: List[StrokeSeg] = []
    polypaths: List[PolyPath] = []
    markers: List[MarkerHit] = []
    clip_boxes_seen: Dict[Tuple[float, float, float, float], int] = {}

    tokens = TOKEN_RE.findall(stream_txt)
    in_text = False

    for tok in tokens:
        if tok == "BT":
            in_text = True
            operands.clear()
            continue
        if tok == "ET":
            in_text = False
            operands.clear()
            continue
        if in_text:
            continue

        if is_number(tok) or tok.startswith("[") or tok.startswith("(") or tok.startswith("/"):
            operands.append(tok)
            continue

        op = tok
        if op == "q":
            stack.append({
                "ctm": list(state["ctm"]),
                "s_rgb": state["s_rgb"],
                "f_rgb": state["f_rgb"],
                "dashed": state["dashed"],
                "lw": state["lw"],
                "clip": state["clip"],
            })
        elif op == "Q":
            if stack:
                state = stack.pop()
        elif op == "cm" and len(operands) >= 6:
            vals = [float(x) for x in operands[-6:]]
            state["ctm"] = mat_mul(vals, state["ctm"])
        elif op == "RG" and len(operands) >= 3:
            r, g, b = (round(float(x), 6) for x in operands[-3:])
            state["s_rgb"] = (r, g, b)
        elif op == "rg" and len(operands) >= 3:
            r, g, b = (round(float(x), 6) for x in operands[-3:])
            state["f_rgb"] = (r, g, b)
        elif op == "G" and len(operands) >= 1:
            v = round(float(operands[-1]), 6)
            state["s_rgb"] = (v, v, v)
        elif op == "g" and len(operands) >= 1:
            v = round(float(operands[-1]), 6)
            state["f_rgb"] = (v, v, v)
        elif op == "w" and len(operands) >= 1:
            state["lw"] = float(operands[-1])
        elif op == "d" and len(operands) >= 2:
            arr = operands[-2].strip("[]").strip()
            state["dashed"] = len(arr) > 0
        elif op == "m" and len(operands) >= 2:
            px, py = apply_ctm(state["ctm"], float(operands[-2]), float(operands[-1]))
            cur_pts = [(px, py)]
            cur_closed = False
            cur_curve = False
            last_rect = None
        elif op == "l" and len(operands) >= 2:
            px, py = apply_ctm(state["ctm"], float(operands[-2]), float(operands[-1]))
            cur_pts.append((px, py))
        elif op == "c" and len(operands) >= 6:
            px, py = apply_ctm(state["ctm"], float(operands[-2]), float(operands[-1]))
            cur_pts.append((px, py))
            cur_curve = True
        elif op == "re" and len(operands) >= 4:
            rx, ry, rw, rh = (float(x) for x in operands[-4:])
            p0 = apply_ctm(state["ctm"], rx, ry)
            p1 = apply_ctm(state["ctm"], rx + rw, ry + rh)
            x0, y0 = min(p0[0], p1[0]), min(p0[1], p1[1])
            w0, h0 = abs(p1[0] - p0[0]), abs(p1[1] - p0[1])
            last_rect = (round(x0, 4), round(y0, 4), round(w0, 4), round(h0, 4))
            cur_pts = [(x0, y0), (x0 + w0, y0), (x0 + w0, y0 + h0), (x0, y0 + h0)]
            cur_closed = True
            cur_curve = False
        elif op == "h":
            cur_closed = True
        elif op in ("W", "W*"):
            pending_clip = True
        elif op == "n":
            if pending_clip and last_rect is not None:
                state["clip"] = last_rect
                if last_rect[2] > 25.0 and last_rect[3] > 20.0:
                    clip_boxes_seen[last_rect] = clip_boxes_seen.get(last_rect, 0) + 1
            pending_clip = False
            cur_pts = []
            last_rect = None
        elif op in ("S", "s", "B", "B*", "f", "F", "f*"):
            stroked = op in ("S", "s", "B", "B*")
            filled = op in ("B", "B*", "f", "F", "f*")
            if op in ("s", "B", "B*", "f", "F", "f*"):
                cur_closed = cur_closed or (op == "s")
            if len(cur_pts) == 2 and stroked and not cur_curve and not filled:
                segments.append(StrokeSeg(
                    x1=cur_pts[0][0], y1=cur_pts[0][1],
                    x2=cur_pts[1][0], y2=cur_pts[1][1],
                    rgb=state["s_rgb"], dashed=state["dashed"],
                    lw=state["lw"], clip=state["clip"],
                ))
            elif len(cur_pts) >= 2:
                polypaths.append(PolyPath(
                    pts=list(cur_pts),
                    stroke_rgb=state["s_rgb"],
                    fill_rgb=state["f_rgb"],
                    stroked=stroked,
                    filled=filled,
                    closed=cur_closed,
                    has_curve=cur_curve,
                    dashed=state["dashed"],
                    clip=state["clip"],
                ))
            cur_pts = []
            last_rect = None
            pending_clip = False
        elif op == "Do" and len(operands) >= 1:
            mname = operands[-1]
            mx, my = apply_ctm(state["ctm"], 0.0, 0.0)
            markers.append(MarkerHit(
                name=mname,
                kind=xobj_kinds.get(mname, "unknown"),
                x=mx,
                y=my,
                fill_rgb=state["f_rgb"],
                stroke_rgb=state["s_rgb"],
                clip=state["clip"],
            ))
        operands.clear()

    # Extract clean Unicode text lines with PDF bottom-left coordinates
    text_items = []
    tdict = page.get_text("dict")
    for blk in tdict.get("blocks", []):
        if blk.get("type") != 0:
            continue
        for ln in blk.get("lines", []):
            spans = ln.get("spans", [])
            if not spans:
                continue
            bx0, by0_top, bx1, by1_top = ln["bbox"]
            by0_pdf = height_pt - by1_top
            by1_pdf = height_pt - by0_top
            raw_joined = "".join(sp.get("text", "") for sp in spans).strip()
            # Detect 10^k superscripts using span font size / vertical offset
            sci_val: Optional[float] = None
            if len(spans) >= 2 and spans[0].get("text", "").strip() == "10":
                exp_txt = "".join(sp.get("text", "") for sp in spans[1:]).strip().replace("\u2212", "-")
                if spans[1].get("size", 10.0) < spans[0].get("size", 10.0) * 0.85:
                    try:
                        sci_val = 10.0 ** float(exp_txt)
                    except ValueError:
                        pass
            text_items.append({
                "text": raw_joined,
                "sci_val": sci_val,
                "x0": bx0,
                "x1": bx1,
                "xc": 0.5 * (bx0 + bx1),
                "y0": by0_pdf,
                "y1": by1_pdf,
                "yc": 0.5 * (by0_pdf + by1_pdf),
            })

    doc.close()
    return {
        "file": str(pdf_path),
        "sha256": hashlib.sha256(pdf_path.read_bytes()).hexdigest(),
        "width_pt": width_pt,
        "height_pt": height_pt,
        "clip_boxes": sorted(clip_boxes_seen.keys(), key=lambda r: (-round(r[1], 1), round(r[0], 1))),
        "segments": segments,
        "polypaths": polypaths,
        "markers": markers,
        "text_items": text_items,
    }


def parse_tick_label_number(item: Dict[str, Any]) -> Tuple[Optional[float], bool]:
    """Return (numeric_value, is_log10_power) if text item is a valid axis tick number."""
    if item["sci_val"] is not None:
        return (float(item["sci_val"]), True)
    s = item["text"].strip().replace("\u2212", "-").replace(" ", "")
    if not s:
        return (None, False)
    if s in ("π/2", "pi/2"):
        return (math.pi / 2.0, False)
    if s in ("π/4", "pi/4"):
        return (math.pi / 4.0, False)
    if s == "π":
        return (math.pi, False)
    try:
        return (float(s), False)
    except ValueError:
        return (None, False)


def calibrate_subplot_axes(
    box: Tuple[float, float, float, float],
    primitives: Dict[str, Any],
) -> Dict[str, Any]:
    """Calibrate X and Y axes of a subplot strictly from inward tick marks and tick labels."""
    x0, y0, w, h = box
    segs: List[StrokeSeg] = primitives["segments"]
    polys: List[PolyPath] = primitives["polypaths"]
    texts: List[Dict[str, Any]] = primitives["text_items"]

    # Collect tick segments (can be in segments or 2-point filled/stroked B paths)
    cand_lines: List[Tuple[float, float, float, float]] = [
        (s.x1, s.y1, s.x2, s.y2) for s in segs if s.clip is None
    ]
    for p in polys:
        if p.clip is None and len(p.pts) == 2 and not p.has_curve:
            cand_lines.append((p.pts[0][0], p.pts[0][1], p.pts[1][0], p.pts[1][1]))

    xticks_pt = sorted(set(
        round(x1, 5)
        for (x1, y1, x2, y2) in cand_lines
        if abs(x1 - x2) < 1e-3
        and 2.5 <= abs(y2 - y1) <= 5.0
        and min(abs(y1 - y0), abs(y2 - y0)) < 0.3
        and (x0 - 0.5 <= x1 <= x0 + w + 0.5)
    ))
    yticks_pt = sorted(set(
        round(y1, 5)
        for (x1, y1, x2, y2) in cand_lines
        if abs(y1 - y2) < 1e-3
        and 2.5 <= abs(x2 - x1) <= 5.0
        and min(abs(x1 - x0), abs(x2 - x0)) < 0.3
        and (y0 - 0.5 <= y1 <= y0 + h + 0.5)
    ))

    x_pairs: List[Tuple[float, float, bool, str]] = []
    for xt in xticks_pt:
        best = None
        best_d = 1e9
        for t in texts:
            val, is_log = parse_tick_label_number(t)
            if val is None:
                continue
            if (y0 - 16.0 <= t["yc"] <= y0 + 1.0) and abs(t["xc"] - xt) <= 12.0:
                d = abs(t["xc"] - xt) + 0.3 * abs(y0 - t["y1"])
                if d < best_d:
                    best_d = d
                    best = (xt, val, is_log, t["text"])
        if best is not None:
            x_pairs.append(best)

    y_pairs: List[Tuple[float, float, bool, str]] = []
    for yt in yticks_pt:
        best = None
        best_d = 1e9
        for t in texts:
            val, is_log = parse_tick_label_number(t)
            if val is None:
                continue
            if (x0 - 28.0 <= t["x1"] <= x0 + 2.0) and abs(t["yc"] - yt) <= 7.0:
                d = abs(t["yc"] - yt) + 0.2 * abs(x0 - t["x1"])
                if d < best_d:
                    best_d = d
                    best = (yt, val, is_log, t["text"])
        if best is not None:
            y_pairs.append(best)

    def fit_axis(pairs: List[Tuple[float, float, bool, str]], axis_name: str) -> Dict[str, Any]:
        if len(pairs) < 2:
            raise RuntimeError(f"Insufficient labeled ticks ({len(pairs)}) on {axis_name} for box {box}")
        is_log = sum(1 for p in pairs if p[2]) >= 2
        pts = np.array([p[0] for p in pairs], dtype=float)
        vals = np.array([math.log10(p[1]) if is_log else p[1] for p in pairs], dtype=float)
        # Ordinary linear fit val = slope * pt + intercept
        A = np.vstack([pts, np.ones_like(pts)]).T
        coeff, _, _, _ = np.linalg.lstsq(A, vals, rcond=None)
        slope, intercept = float(coeff[0]), float(coeff[1])
        max_resid = float(np.max(np.abs(A @ coeff - vals)))
        return {
            "is_log10": is_log,
            "slope": slope,
            "intercept": intercept,
            "max_tick_residual": max_resid,
            "ticks": [(p[0], p[1], p[3]) for p in pairs],
        }

    return {
        "box": box,
        "xticks_all_pt": xticks_pt,
        "yticks_all_pt": yticks_pt,
        "x_cal": fit_axis(x_pairs, "x"),
        "y_cal": fit_axis(y_pairs, "y"),
    }


def pt_to_data(pt: float, cal: Dict[str, Any]) -> float:
    v = cal["slope"] * pt + cal["intercept"]
    return 10.0 ** v if cal["is_log10"] else v


def extract_legend_color_map(
    box: Tuple[float, float, float, float],
    primitives: Dict[str, Any],
) -> Dict[Tuple[Tuple[float, float, float], str], str]:
    """Map (rgb_rounded_4, marker_kind) -> legend label inside an axes box."""
    x0, y0, w, h = box
    polys: List[PolyPath] = primitives["polypaths"]
    segs: List[StrokeSeg] = primitives["segments"]
    texts: List[Dict[str, Any]] = primitives["text_items"]

    # Legend sample markers in Matplotlib unclipped layer are drawn as Bezier circles or squares inside box
    sample_markers: List[Tuple[float, float, Tuple[float, float, float], str]] = []
    for p in polys:
        if p.clip is not None or not p.closed or not p.filled:
            continue
        xs = [pt[0] for pt in p.pts]
        ys = [pt[1] for pt in p.pts]
        xc, yc = 0.5 * (min(xs) + max(xs)), 0.5 * (min(ys) + max(ys))
        pw, ph = max(xs) - min(xs), max(ys) - min(ys)
        if (x0 + 2.0 <= xc <= x0 + w - 2.0) and (y0 + 2.0 <= yc <= y0 + h - 2.0) and (1.0 <= pw <= 7.0) and (1.0 <= ph <= 7.0):
            mk = "circle" if p.has_curve else "square"
            rgb4 = tuple(round(c, 4) for c in p.fill_rgb)
            sample_markers.append((xc, yc, rgb4, mk))

    # Also check unclipped horizontal legend line segments (~8-15 pt) if markers weren't drawn as paths
    for s in segs:
        if s.clip is not None:
            continue
        if abs(s.y1 - s.y2) < 1e-3 and 7.0 <= abs(s.x2 - s.x1) <= 18.0:
            xc, yc = 0.5 * (s.x1 + s.x2), s.y1
            if (x0 + 2.0 <= xc <= x0 + w - 2.0) and (y0 + 2.0 <= yc <= y0 + h - 2.0):
                rgb4 = tuple(round(c, 4) for c in s.rgb)
                if not any(abs(xc - m[0]) < 3.0 and abs(yc - m[1]) < 3.0 for m in sample_markers):
                    sample_markers.append((xc, yc, rgb4, "any"))

    mapping: Dict[Tuple[Tuple[float, float, float], str], str] = {}
    for xc, yc, rgb4, mk in sample_markers:
        best_lbl = None
        best_dx = 1e9
        for t in texts:
            dx = t["x0"] - xc
            dy = abs(t["yc"] - yc)
            if 2.0 <= dx <= 28.0 and dy <= 5.0:
                if dx < best_dx:
                    best_dx = dx
                    best_lbl = t["text"].strip().replace("ﬁ", "fi")
        if best_lbl:
            mapping[(rgb4, mk)] = best_lbl
            mapping[(rgb4, "any")] = best_lbl
    return mapping


def extract_panel_series(
    box: Tuple[float, float, float, float],
    cal: Dict[str, Any],
    primitives: Dict[str, Any],
    fallback_legend: Optional[Dict[Tuple[Tuple[float, float, float], str], str]] = None,
) -> Tuple[List[Dict[str, Any]], Dict[Tuple[Tuple[float, float, float], str], str]]:
    """Extract all data series (points + error bars) clipped to `box`, filtering out theory markers."""
    x0, y0, w, h = box
    legend_map = extract_legend_color_map(box, primitives)
    if fallback_legend:
        for k, v in fallback_legend.items():
            legend_map.setdefault(k, v)

    # Group non-cap markers inside `box` by (rgb4, kind)
    panel_markers = [
        m for m in primitives["markers"]
        if m.clip == box and m.kind in ("circle", "square", "polygon")
    ]
    panel_vsegs = [
        s for s in primitives["segments"]
        if s.clip == box
        and not s.dashed
        and abs(s.x1 - s.x2) < 1e-3
        and 0.0 < abs(s.y2 - s.y1) < 0.98 * h
    ]
    panel_hsegs = [
        s for s in primitives["segments"]
        if s.clip == box
        and not s.dashed
        and abs(s.y1 - s.y2) < 1e-3
        and 0.0 < abs(s.x2 - s.x1) < 0.98 * w
    ]

    groups: Dict[Tuple[Tuple[float, float, float], str], List[MarkerHit]] = {}
    for m in panel_markers:
        rgb4 = tuple(round(c, 4) for c in m.fill_rgb)
        groups.setdefault((rgb4, m.kind), []).append(m)

    extracted_series = []
    for (rgb4, kind), mlist in groups.items():
        label = legend_map.get((rgb4, kind)) or legend_map.get((rgb4, "any"))
        # Strictly skip theoretical/bootstrap markers (e.g. pink star or unlabeled single markers)
        if label is None:
            continue

        vsegs_color = [s for s in panel_vsegs if tuple(round(c, 4) for c in s.rgb) == rgb4]
        hsegs_color = [s for s in panel_hsegs if tuple(round(c, 4) for c in s.rgb) == rgb4]

        pts_records = []
        used_v = set()
        for idx, m in enumerate(mlist):
            # Match vertical error bar
            best_v = None
            best_vd = 1e9
            for vi, s in enumerate(vsegs_color):
                if vi in used_v:
                    continue
                ylo, yhi = min(s.y1, s.y2), max(s.y1, s.y2)
                dx = abs(s.x1 - m.x)
                if dx < 0.05 and (ylo - 0.05 <= m.y <= yhi + 0.05):
                    asym = abs(0.5 * (ylo + yhi) - m.y)
                    score = dx * 100.0 + asym
                    if score < best_vd:
                        best_vd = score
                        best_v = (vi, ylo, yhi)
            if best_v is not None:
                used_v.add(best_v[0])
                ylo_pt, yhi_pt = best_v[1], best_v[2]
            else:
                ylo_pt, yhi_pt = m.y, m.y

            # Match optional horizontal error bar (if present in beta plots)
            best_h = None
            for s in hsegs_color:
                xlo, xhi = min(s.x1, s.x2), max(s.x1, s.x2)
                if abs(s.y1 - m.y) < 0.05 and (xlo - 0.05 <= m.x <= xhi + 0.05):
                    best_h = (xlo, xhi)
                    break

            x_val = pt_to_data(m.x, cal["x_cal"])
            y_val = pt_to_data(m.y, cal["y_cal"])
            ylo_val = pt_to_data(ylo_pt, cal["y_cal"])
            yhi_val = pt_to_data(yhi_pt, cal["y_cal"])
            if ylo_val > yhi_val:
                ylo_val, yhi_val = yhi_val, ylo_val

            # Handle lower-border clipping on log-scale plots cleanly
            low_clipped = (ylo_pt <= y0 + 1e-3) and (yhi_pt > m.y + 1e-4)
            if low_clipped:
                y_sigma = yhi_val - y_val
            else:
                y_sigma = 0.5 * (yhi_val - ylo_val)
            y_asym_data = abs((yhi_val - y_val) - (y_val - ylo_val))

            x_sigma = 0.0
            if best_h is not None:
                xh0 = pt_to_data(best_h[0], cal["x_cal"])
                xh1 = pt_to_data(best_h[1], cal["x_cal"])
                x_sigma = 0.5 * abs(xh1 - xh0)

            pts_records.append({
                "point_idx": idx,
                "x": x_val,
                "x_sigma": x_sigma,
                "y": y_val,
                "y_sigma": y_sigma,
                "y_low": ylo_val,
                "y_high": yhi_val,
                "y_asym_data": y_asym_data,
                "x_pt": m.x,
                "y_pt": m.y,
                "ylo_pt": ylo_pt,
                "yhi_pt": yhi_pt,
                "mid_diff_pt": abs(m.y - 0.5 * (ylo_pt + yhi_pt)),
            })

        extracted_series.append({
            "label": label,
            "rgb": rgb4,
            "marker_kind": kind,
            "points": pts_records,
        })

    return extracted_series, legend_map


def snap_theta_exact(theta_val: float) -> Tuple[str, float]:
    """Identify exact dyadic fraction (p/512)*pi matching extracted theta_val and report residual."""
    ratio = theta_val / math.pi
    p512 = round(ratio * 512)
    frac = Fraction(p512, 512)
    exact_val = float(frac) * math.pi
    if abs(exact_val - theta_val) < 1e-5:
        lbl = f"{frac.numerator}pi/{frac.denominator}" if frac.numerator != 1 else f"pi/{frac.denominator}"
        return lbl, exact_val
    return f"{ratio:.8f}*pi", theta_val


# =============================================================================
# 2. Paper Estimator Replication & Bias Audit (Eqs. 5 & 6)
# =============================================================================

def replicate_and_audit_fig2(
    df_2a: pd.DataFrame,
    series_2b: List[Dict[str, Any]],
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    piv_g = df_2a.pivot(index="theta_idx", columns="N_orb", values="gbar")
    piv_s = df_2a.pivot(index="theta_idx", columns="N_orb", values="sigma_gbar")
    thetas = df_2a.groupby("theta_idx")["theta_rad"].first()
    theta_lbls = df_2a.groupby("theta_idx")["theta_label"].first()

    # Map published Fig 2b series by normalized label
    pub_map: Dict[str, List[Dict[str, Any]]] = {}
    for s in series_2b:
        clean_lbl = s["label"].replace(" ", "")
        pub_map[clean_lbl] = s["points"]

    rows = []
    pairs = [(7, 13), (13, 25), (25, 49), (49, 97), (69, 137), (97, 193)]
    fd_max_dx, fd_max_dy, fd_max_ds = 0.0, 0.0, 0.0

    for n1, n2 in pairs:
        key = f"({n1},{n2})"
        pub_pts = pub_map.get(key, [])
        dln_ell = 0.5 * math.log(n2 / n1)
        for k in piv_g.index:
            g1, g2 = float(piv_g.loc[k, n1]), float(piv_g.loc[k, n2])
            s1, s2 = float(piv_s.loc[k, n1]), float(piv_s.loc[k, n2])
            gav = 0.5 * (g1 + g2)
            sgav = 0.5 * math.hypot(s1, s2)
            bfd = (g2 - g1) / dln_ell
            sbfd = math.hypot(s1, s2) / dln_ell

            px, py, psy = (np.nan, np.nan, np.nan)
            if k < len(pub_pts):
                px = pub_pts[k]["x"]
                py = pub_pts[k]["y"]
                psy = pub_pts[k]["y_sigma"]
                fd_max_dx = max(fd_max_dx, abs(gav - px))
                fd_max_dy = max(fd_max_dy, abs(bfd - py))
                fd_max_ds = max(fd_max_ds, abs(sbfd - psy))

            rows.append({
                "estimator": "fd",
                "series": key,
                "theta_idx": int(k),
                "theta_label": theta_lbls.loc[k],
                "theta_rad": float(thetas.loc[k]),
                "recomp_gbar_av": gav,
                "recomp_sigma_gbar_av": sgav,
                "recomp_beta": bfd,
                "recomp_sigma_beta": sbfd,
                "pub_gbar_av": px,
                "pub_beta": py,
                "pub_sigma_beta": psy,
                "diff_gbar": gav - px,
                "diff_beta": bfd - py,
                "diff_sigma_beta": sbfd - psy,
                "fit_chi2_dof": np.nan,
            })

    # Fit estimator Eq. (6) for N_orb >= 25: {25, 49, 69, 97, 137, 193}
    fit_sizes = [25, 49, 69, 97, 137, 193]
    x_ln_ell = np.array([0.5 * math.log(n) for n in fit_sizes], dtype=float)
    pub_fit_key = next((k for k in pub_map if "fit" in k.lower() or "25" in k and "(" not in k), "")
    pub_fit_pts = pub_map.get(pub_fit_key, [])

    fit_variant_diffs = {
        "wls_lng_uncorr_err": [],
        "wls_lng_fullcov_err": [],
        "wls_lng_rescaled_err": [],
        "nls_powerlaw": [],
        "ols_lng": [],
        "linear_g_vs_lnell": [],
    }
    fit_chi2_list = []
    fit_window_sensitivity: Dict[int, List[Tuple[float, float, float]]] = {}

    for nmin in (7, 13, 25, 49, 69):
        sub_sizes = [n for n in sorted(piv_g.columns) if n >= nmin]
        xl = np.array([0.5 * math.log(n) for n in sub_sizes], dtype=float)
        win_res = []
        for k in piv_g.index:
            gs = np.array([piv_g.loc[k, n] for n in sub_sizes], dtype=float)
            ss = np.array([piv_s.loc[k, n] for n in sub_sizes], dtype=float)
            y_ln = np.log(gs)
            sy_ln = ss / gs
            w = 1.0 / (sy_ln ** 2)
            Sw = np.sum(w)
            Sx = np.sum(w * xl)
            Sy = np.sum(w * y_ln)
            Sxx = np.sum(w * xl * xl)
            Sxy = np.sum(w * xl * y_ln)
            denom = Sw * Sxx - Sx * Sx
            u_slope = (Sw * Sxy - Sx * Sy) / denom
            su_slope = math.sqrt(Sw / denom)
            gav = 0.5 * (gs[0] + gs[-1])
            beta_fit = gav * u_slope
            # Full Jacobian error propagation including gav dependence on gs[0] and gs[-1]
            du_dg = (w * (Sw * xl - Sx) / denom) / gs
            db_dg = gav * du_dg
            db_dg[0] += 0.5 * u_slope
            db_dg[-1] += 0.5 * u_slope
            sbeta_full = float(np.sqrt(np.sum((db_dg * ss) ** 2)))
            win_res.append((gav, float(beta_fit), sbeta_full))
        fit_window_sensitivity[nmin] = win_res

    for k in piv_g.index:
        gs = np.array([piv_g.loc[k, n] for n in fit_sizes], dtype=float)
        ss = np.array([piv_s.loc[k, n] for n in fit_sizes], dtype=float)
        gav = 0.5 * (gs[0] + gs[-1])
        gw_invvar = float(np.sum(gs / (ss ** 2)) / np.sum(1.0 / (ss ** 2)))

        # Variant 1: WLS on ln(g) with sigma_{ln g} = sigma_g / g
        y_ln = np.log(gs)
        sy_ln = ss / gs
        w = 1.0 / (sy_ln ** 2)
        Sw, Sx, Sy = np.sum(w), np.sum(w * x_ln_ell), np.sum(w * y_ln)
        Sxx, Sxy = np.sum(w * x_ln_ell ** 2), np.sum(w * x_ln_ell * y_ln)
        denom = Sw * Sxx - Sx * Sx
        u_wls = float((Sw * Sxy - Sx * Sy) / denom)
        ln_a_wls = float((Sxx * Sy - Sx * Sxy) / denom)
        su_wls = math.sqrt(Sw / denom)
        chi2_val = float(np.sum(((y_ln - (ln_a_wls + u_wls * x_ln_ell)) / sy_ln) ** 2))
        chi2_dof = chi2_val / (len(fit_sizes) - 2)
        fit_chi2_list.append(chi2_dof)

        beta_wls = gav * u_wls
        sbeta_uncorr = abs(gav) * su_wls
        du_dg = (w * (Sw * x_ln_ell - Sx) / denom) / gs
        db_dg = gav * du_dg
        db_dg[0] += 0.5 * u_wls
        db_dg[-1] += 0.5 * u_wls
        sbeta_fullcov = float(np.sqrt(np.sum((db_dg * ss) ** 2)))
        sbeta_rescaled = sbeta_uncorr * math.sqrt(max(chi2_dof, 0.0))

        # Variant 2: OLS (unweighted) on ln(g)
        u_ols = float(np.polyfit(x_ln_ell, y_ln, 1)[0])
        beta_ols = gav * u_ols

        # Variant 3: Nonlinear WLS g = a * ell^u
        res_nls = least_squares(
            lambda p: (p[0] * np.exp(p[1] * x_ln_ell) - gs) / ss,
            x0=[math.exp(ln_a_wls), u_wls],
        )
        beta_nls = gav * float(res_nls.x[1])

        # Variant 4: Direct linear WLS g = c0 + beta_lin * ln(ell) (no log transform)
        w_lin = 1.0 / (ss ** 2)
        Swl, Sxl, Syl = np.sum(w_lin), np.sum(w_lin * x_ln_ell), np.sum(w_lin * gs)
        Sxxl, Sxyl = np.sum(w_lin * x_ln_ell ** 2), np.sum(w_lin * x_ln_ell * gs)
        beta_direct_lin = float((Swl * Sxyl - Sxl * Syl) / (Swl * Sxxl - Sxl * Sxl))

        px, py, psy = (np.nan, np.nan, np.nan)
        if k < len(pub_fit_pts):
            px = pub_fit_pts[k]["x"]
            py = pub_fit_pts[k]["y"]
            psy = pub_fit_pts[k]["y_sigma"]
            fit_variant_diffs["wls_lng_uncorr_err"].append((abs(beta_wls - py), abs(sbeta_uncorr - psy)))
            fit_variant_diffs["wls_lng_fullcov_err"].append((abs(beta_wls - py), abs(sbeta_fullcov - psy)))
            fit_variant_diffs["wls_lng_rescaled_err"].append((abs(beta_wls - py), abs(sbeta_rescaled - psy)))
            fit_variant_diffs["nls_powerlaw"].append((abs(beta_nls - py), np.nan))
            fit_variant_diffs["ols_lng"].append((abs(beta_ols - py), np.nan))
            fit_variant_diffs["linear_g_vs_lnell"].append((abs(beta_direct_lin - py), np.nan))

        rows.append({
            "estimator": "fit_N>=25",
            "series": pub_fit_key or "fit_Norb>=25",
            "theta_idx": int(k),
            "theta_label": theta_lbls.loc[k],
            "theta_rad": float(thetas.loc[k]),
            "recomp_gbar_av": gav,
            "recomp_gbar_invvar_center": gw_invvar,
            "recomp_sigma_gbar_av": 0.5 * math.hypot(ss[0], ss[-1]),
            "recomp_beta": beta_wls,
            "recomp_beta_direct_lin": beta_direct_lin,
            "recomp_sigma_beta": sbeta_uncorr,
            "recomp_sigma_beta_fullcov": sbeta_fullcov,
            "pub_gbar_av": px,
            "pub_beta": py,
            "pub_sigma_beta": psy,
            "diff_gbar": gav - px,
            "diff_beta": beta_wls - py,
            "diff_sigma_beta": sbeta_uncorr - psy,
            "fit_chi2_dof": chi2_dof,
        })

    df_2b = pd.DataFrame(rows)
    variant_summary = {}
    for vname, pairs_d in fit_variant_diffs.items():
        if pairs_d:
            max_b = float(np.nanmax([p[0] for p in pairs_d]))
            max_s = float(np.nanmax([p[1] for p in pairs_d])) if not all(np.isnan(p[1]) for p in pairs_d) else None
            variant_summary[vname] = {"max_abs_diff_beta": max_b, "max_abs_diff_sigma": max_s}

    audit = {
        "fd_96pts_max_abs_diff": {
            "gbar_av": fd_max_dx,
            "beta_fd": fd_max_dy,
            "sigma_beta_fd": fd_max_ds,
        },
        "fit_16pts_variants": variant_summary,
        "fit_chi2_dof_stats": {
            "mean": float(np.mean(fit_chi2_list)),
            "max": float(np.max(fit_chi2_list)),
            "n_gt_2": int(sum(c > 2.0 for c in fit_chi2_list)),
        },
        "window_min_beta_summary": {
            f"N_orb>={nmin}": {
                "shallowest_beta": float(max(x[1] for x in vals)),
                "at_gbar_av": float(max(vals, key=lambda x: x[1])[0]),
                "sigma": float(max(vals, key=lambda x: x[1])[2]),
            }
            for nmin, vals in fit_window_sensitivity.items()
        },
    }
    return df_2b, audit


# =============================================================================
# 3. Unknown Finite-Size Correction Extrapolation & Zero/Slope Identifiability
# =============================================================================

def continuum_extrapolation_fixed_gbar(
    df_2a: pd.DataFrame,
    n_boot: int = 400,
    seed: int = 20261220,
) -> Dict[str, Any]:
    """
    Interpolate gbar(theta, ell) across theta to evaluate flow at fixed gbar0,
    accounting for exact Monte Carlo covariance via parametric bootstrap over the
    independent raw measurements Q(theta_k, N_orb).
    """
    rng = np.random.default_rng(seed)
    piv_g = df_2a.pivot(index="theta_idx", columns="N_orb", values="gbar")
    piv_s = df_2a.pivot(index="theta_idx", columns="N_orb", values="sigma_gbar")
    sizes = sorted(piv_g.columns)
    thetas = df_2a.groupby("theta_idx")["theta_rad"].first().to_numpy(dtype=float)

    # Disjoint (statistically independent!) pairs + paper's 6 dyadic pairs (with full bootstrap covariance)
    disjoint_pairs = [(7, 13), (25, 49), (69, 97), (137, 193)]
    dyadic_pairs = [(7, 13), (13, 25), (25, 49), (49, 97), (69, 137), (97, 193)]

    gbar_targets = [0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.54]

    def eval_pair_curves(g_mat: np.ndarray, pair_list: List[Tuple[int, int]]) -> np.ndarray:
        out = np.full((len(pair_list), len(gbar_targets)), np.nan, dtype=float)
        size_idx = {n: i for i, n in enumerate(sizes)}
        for pi, (n1, n2) in enumerate(pair_list):
            g1 = g_mat[:, size_idx[n1]]
            g2 = g_mat[:, size_idx[n2]]
            gav = 0.5 * (g1 + g2)
            bfd = (g2 - g1) / (0.5 * math.log(n2 / n1))
            # Sort by gav and smooth/monotone-interpolate across the 16 couplings
            order = np.argsort(gav)
            gx, by = gav[order], bfd[order]
            # Deduplicate / enforce strict increase via slight smoothing spline or linear interp
            gx_u, idx_u = np.unique(np.round(gx, 8), return_index=True)
            by_u = by[idx_u]
            for ti, gt in enumerate(gbar_targets):
                if gx_u[0] <= gt <= gx_u[-1]:
                    out[pi, ti] = float(np.interp(gt, gx_u, by_u))
        return out

    g_raw = piv_g.to_numpy(dtype=float)
    s_raw = piv_s.to_numpy(dtype=float)

    pt_dyadic = eval_pair_curves(g_raw, dyadic_pairs)
    boot_dyadic = np.zeros((n_boot, len(dyadic_pairs), len(gbar_targets)), dtype=float)
    for b in range(n_boot):
        g_sim = g_raw + rng.normal(0.0, s_raw)
        boot_dyadic[b] = eval_pair_curves(g_sim, dyadic_pairs)

    ell_mid_dyadic = np.array([(n1 * n2) ** 0.25 for (n1, n2) in dyadic_pairs], dtype=float)
    eta_grid = np.linspace(0.15, 3.0, 58)

    results_by_cut: Dict[str, Any] = {}
    for cut_name, min_pair_idx in [("all_pairs_(N>=7)", 0), ("mid_large_pairs_(N>=13)", 1), ("large_pairs_(N>=25)", 2)]:
        sub_ell = ell_mid_dyadic[min_pair_idx:]
        target_reports = {}
        for ti, gt in enumerate(gbar_targets):
            y_obs = pt_dyadic[min_pair_idx:, ti]
            b_samples = boot_dyadic[:, min_pair_idx:, ti]
            valid_mask = ~np.isnan(y_obs) & (np.mean(np.isnan(b_samples), axis=0) < 0.05)
            if np.sum(valid_mask) < 3:
                continue
            yv = y_obs[valid_mask]
            lv = sub_ell[valid_mask]
            bs = b_samples[:, valid_mask]
            # Keep clean bootstrap draws
            bs = bs[~np.any(np.isnan(bs), axis=1)]
            cov = np.cov(bs, rowvar=False) + 1e-10 * np.eye(len(yv))
            cov_inv = np.linalg.inv(cov)

            # Generalized least squares (GLS) accounting for exact shared-N_orb covariance!
            fixed_eta_fits = {}
            prof_chi2 = []
            prof_b_inf = []
            prof_b_se = []
            for eta in eta_grid:
                X = np.vstack([np.ones_like(lv), (lv / 7.0) ** (-eta)]).T
                xt_ci_x = X.T @ cov_inv @ X
                cov_p = np.linalg.inv(xt_ci_x)
                p_hat = cov_p @ (X.T @ cov_inv @ yv)
                resid = yv - X @ p_hat
                c2 = float(resid.T @ cov_inv @ resid)
                b_inf, b_se = float(p_hat[0]), float(math.sqrt(cov_p[0, 0]))
                prof_chi2.append(c2)
                prof_b_inf.append(b_inf)
                prof_b_se.append(b_se)
                if any(abs(eta - ref) < 1e-6 for ref in (0.5, 1.0, 1.5, 2.0)):
                    fixed_eta_fits[f"eta={eta:.1f}"] = {
                        "beta_inf": b_inf,
                        "se": b_se,
                        "c1_amp": float(p_hat[1]),
                        "chi2": c2,
                        "dof": int(len(yv) - 2),
                    }

            c2_arr = np.array(prof_chi2)
            binf_arr = np.array(prof_b_inf)
            bse_arr = np.array(prof_b_se)
            best_i = int(np.argmin(c2_arr))
            c2_min = float(c2_arr[best_i])
            # 95% profile interval over unknown eta in [0.15, 3.0] (Delta chi2 <= 3.841 on 1 parameter + nuisance eta)
            adm = c2_arr <= c2_min + 3.841459
            ci_low = float(np.min(binf_arr[adm] - 1.96 * bse_arr[adm]))
            ci_high = float(np.max(binf_arr[adm] + 1.96 * bse_arr[adm]))

            target_reports[f"gbar={gt:.2f}"] = {
                "n_pairs": int(len(yv)),
                "best_eta": float(eta_grid[best_i]),
                "best_beta_inf": float(binf_arr[best_i]),
                "best_se": float(bse_arr[best_i]),
                "min_chi2": c2_min,
                "profile_95ci_unknown_eta": [ci_low, ci_high],
                "can_cross_zero_within_95ci": bool(ci_high >= 0.0),
                "fixed_eta": fixed_eta_fits,
            }
        results_by_cut[cut_name] = target_reports

    # Also test fixed-eta continuum zero & slope drift across eta in [0.2, 2.0]
    zero_drift_scan = []
    for eta in (0.25, 0.35, 0.50, 0.75, 1.00, 1.50, 2.00):
        g_pts, b_pts, se_pts = [], [], []
        rep = results_by_cut.get("mid_large_pairs_(N>=13)", {})
        for ti, gt in enumerate(gbar_targets):
            y_obs = pt_dyadic[1:, ti]
            b_samples = boot_dyadic[:, 1:, ti]
            valid_mask = ~np.isnan(y_obs) & (np.mean(np.isnan(b_samples), axis=0) < 0.05)
            if np.sum(valid_mask) < 3:
                continue
            yv = y_obs[valid_mask]
            lv = ell_mid_dyadic[1:][valid_mask]
            bs = b_samples[:, valid_mask]
            bs = bs[~np.any(np.isnan(bs), axis=1)]
            cov_inv = np.linalg.inv(np.cov(bs, rowvar=False) + 1e-10 * np.eye(len(yv)))
            X = np.vstack([np.ones_like(lv), (lv / 7.0) ** (-eta)]).T
            cov_p = np.linalg.inv(X.T @ cov_inv @ X)
            p_hat = cov_p @ (X.T @ cov_inv @ yv)
            g_pts.append(gt)
            b_pts.append(float(p_hat[0]))
            se_pts.append(float(math.sqrt(cov_p[0, 0])))
        if len(g_pts) >= 4:
            # Fit quadratic to extrapolated beta_inf(gbar) to inspect max, zero, and slope
            gp = np.array(g_pts)
            bp = np.array(b_pts)
            sp = np.array(se_pts)
            poly_c, poly_cov = np.polyfit(gp, bp, 2, w=1.0 / sp, cov="unscaled")
            a2, a1, a0 = float(poly_c[0]), float(poly_c[1]), float(poly_c[2])
            disc = a1 * a1 - 4.0 * a2 * a0
            roots_real = []
            slopes_at_roots = []
            if disc >= 0 and abs(a2) > 1e-12:
                for sgn in (-1.0, 1.0):
                    r = (-a1 + sgn * math.sqrt(disc)) / (2.0 * a2)
                    if 0.05 <= r <= 0.95:
                        roots_real.append(round(r, 5))
                        slopes_at_roots.append(round(2.0 * a2 * r + a1, 5))
            zero_drift_scan.append({
                "eta": eta,
                "max_extrap_beta_inf": float(np.max(bp)),
                "quad_disc": disc,
                "real_zeros_in_0.05_0.95": roots_real,
                "slopes_at_zeros": slopes_at_roots,
            })

    return {
        "extrapolation_by_size_cut": results_by_cut,
        "zero_and_slope_drift_vs_eta": zero_drift_scan,
    }


# =============================================================================
# 4. Global RG-Trajectory ODE Integration & Model Selection (H1 vs H2 vs H3 vs H4)
# =============================================================================

def rk4_integrate_rg(
    g0: np.ndarray,
    taus: np.ndarray,
    beta_fn,
    n_steps: int = 28,
) -> np.ndarray:
    """Vectorized fixed-step RK4 integration of dg/dtau = beta_fn(g) from tau=0 to each tau_i."""
    out = np.empty((len(g0), len(taus)), dtype=float)
    for j, t_end in enumerate(taus):
        if abs(t_end) < 1e-14:
            out[:, j] = g0
            continue
        h = t_end / n_steps
        g = g0.copy()
        for _ in range(n_steps):
            k1 = beta_fn(g)
            k2 = beta_fn(g + 0.5 * h * k1)
            k3 = beta_fn(g + 0.5 * h * k2)
            k4 = beta_fn(g + h * k3)
            g = g + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            g = np.clip(g, -0.5, 1.5)
        out[:, j] = g
    return out


def run_global_rg_model_comparison(
    df_2a: pd.DataFrame,
    n_min: int = 25,
    holdout_n_max_train: Optional[int] = None,
) -> Dict[str, Any]:
    piv_g = df_2a.pivot(index="theta_idx", columns="N_orb", values="gbar")
    piv_s = df_2a.pivot(index="theta_idx", columns="N_orb", values="sigma_gbar")

    all_sizes = [n for n in sorted(piv_g.columns) if n >= n_min]
    if holdout_n_max_train is not None:
        train_sizes = [n for n in all_sizes if n <= holdout_n_max_train]
        test_sizes = [n for n in all_sizes if n > holdout_n_max_train]
    else:
        train_sizes = all_sizes
        test_sizes = []

    ell_ref = 7.0  # sqrt(49)
    taus_train = np.array([0.5 * math.log(n) - math.log(ell_ref) for n in train_sizes], dtype=float)
    taus_test = np.array([0.5 * math.log(n) - math.log(ell_ref) for n in test_sizes], dtype=float)

    G_train = piv_g[train_sizes].to_numpy(dtype=float)
    S_train = piv_s[train_sizes].to_numpy(dtype=float)
    G_test = piv_g[test_sizes].to_numpy(dtype=float) if test_sizes else np.empty((len(piv_g), 0))
    S_test = piv_s[test_sizes].to_numpy(dtype=float) if test_sizes else np.empty((len(piv_g), 0))

    n_th = G_train.shape[0]
    n_obs = G_train.size
    ref_idx = train_sizes.index(49) if 49 in train_sizes else len(train_sizes) // 2
    g0_init = G_train[:, ref_idx].copy()

    def fit_model(
        name: str,
        make_beta,
        p0_list: List[np.ndarray],
        lb_p: np.ndarray,
        ub_p: np.ndarray,
        with_fse: bool,
    ) -> Dict[str, Any]:
        # Parameter vector: [g0 (16), beta_params (P), optional FSE (c0, c1, eta)]
        lb_g0 = np.clip(g0_init - 0.15, 0.005, 0.90)
        ub_g0 = np.clip(g0_init + 0.15, 0.02, 0.98)
        if with_fse:
            lb = np.concatenate([lb_g0, lb_p, np.array([-0.25, -0.40, 0.20])])
            ub = np.concatenate([ub_g0, ub_p, np.array([0.25, 0.40, 3.00])])
        else:
            lb = np.concatenate([lb_g0, lb_p])
            ub = np.concatenate([ub_g0, ub_p])

        n_bp = len(lb_p)

        def predict(vec: np.ndarray, taus: np.ndarray) -> np.ndarray:
            g0 = vec[:n_th]
            bp = vec[n_th: n_th + n_bp]
            bfn = make_beta(bp)
            g_traj = rk4_integrate_rg(g0, taus, bfn)
            if with_fse:
                c0, c1, eta = vec[n_th + n_bp:]
                fse_scale = np.exp(-eta * taus)[None, :]
                g_traj = g_traj + (c0 + c1 * (g_traj - 0.35)) * fse_scale
            return g_traj

        best_res = None
        for bp0 in p0_list:
            if with_fse:
                for eta0 in (0.6, 1.4):
                    x0 = np.concatenate([g0_init, bp0, np.array([0.0, 0.0, eta0])])
                    x0 = np.clip(x0, lb + 1e-7, ub - 1e-7)
                    res = least_squares(
                        lambda v: ((predict(v, taus_train) - G_train) / S_train).ravel(),
                        x0=x0,
                        bounds=(lb, ub),
                        max_nfev=2500,
                        ftol=1e-10,
                        xtol=1e-10,
                    )
                    if best_res is None or res.cost < best_res.cost:
                        best_res = res
            else:
                x0 = np.clip(np.concatenate([g0_init, bp0]), lb + 1e-7, ub - 1e-7)
                res = least_squares(
                    lambda v: ((predict(v, taus_train) - G_train) / S_train).ravel(),
                    x0=x0,
                    bounds=(lb, ub),
                    max_nfev=2500,
                    ftol=1e-10,
                    xtol=1e-10,
                )
                if best_res is None or res.cost < best_res.cost:
                    best_res = res

        assert best_res is not None
        chi2_val = float(2.0 * best_res.cost)
        k_params = len(best_res.x)
        dof = int(n_obs - k_params)
        p_val = float(chi2_dist.sf(chi2_val, dof)) if dof > 0 else np.nan
        aic = chi2_val + 2.0 * k_params
        bic = chi2_val + k_params * math.log(n_obs)

        # Estimate parameter SEs from Gauss-Newton Jacobian
        J = best_res.jac
        try:
            _, svals, vt = np.linalg.svd(J, full_matrices=False)
            cond_J = float(svals[0] / max(svals[-1], 1e-16))
            s_inv2 = np.where(svals > 1e-12 * svals[0], 1.0 / (svals ** 2), 0.0)
            cov_x = (vt.T * s_inv2) @ vt
            se_x = np.sqrt(np.maximum(np.diag(cov_x), 0.0))
        except Exception:
            cond_J = np.nan
            se_x = np.full(k_params, np.nan)

        bp_hat = best_res.x[n_th: n_th + n_bp]
        bp_se = se_x[n_th: n_th + n_bp]
        fse_hat = best_res.x[n_th + n_bp:].tolist() if with_fse else None
        fse_se = se_x[n_th + n_bp:].tolist() if with_fse else None

        pred_test_chi2_per_pt = None
        if test_sizes:
            pred_t = predict(best_res.x, taus_test)
            pred_test_chi2_per_pt = float(np.mean(((pred_t - G_test) / S_test) ** 2))

        return {
            "model": name,
            "with_fse": with_fse,
            "n_obs": int(n_obs),
            "n_params": int(k_params),
            "dof": dof,
            "chi2": chi2_val,
            "chi2_dof": chi2_val / max(dof, 1),
            "p_value": p_val,
            "AIC": aic,
            "BIC": bic,
            "jacobian_cond": cond_J,
            "beta_params": [float(v) for v in bp_hat],
            "beta_params_se": [float(v) for v in bp_se],
            "fse_params_c0_c1_eta": fse_hat,
            "fse_params_se": fse_se,
            "holdout_pred_chi2_per_pt": pred_test_chi2_per_pt,
        }

    models_out = []
    for wf in (False, True):
        # Unified g=0 anchored RG polynomial: beta(g) = -g * (a0 + a1*g + a2*g^2)
        m_uni = fit_model(
            name="Unified_Anchored_Cubic_-g(a0+a1*g+a2*g^2)",
            make_beta=lambda p: (lambda g: -g * (p[0] + p[1] * g + p[2] * g * g)),
            p0_list=[np.array([0.8, -2.5, 2.5]), np.array([0.5, -1.0, 0.5])],
            lb_p=np.array([0.0, -15.0, -15.0]),
            ub_p=np.array([5.0, 15.0, 25.0]),
            with_fse=wf,
        )
        a0, a1, a2 = m_uni["beta_params"]
        disc = a1 * a1 - 4.0 * a0 * a2
        m_uni["discriminant_a1^2-4a0a2"] = disc
        if disc >= 0 and abs(a2) > 1e-10:
            r1 = (-a1 - math.sqrt(disc)) / (2.0 * a2)
            r2 = (-a1 + math.sqrt(disc)) / (2.0 * a2)
            m_uni["roots_g"] = [r1, r2]
        elif disc < 0 and abs(a2) > 1e-10:
            m_uni["complex_roots_re_im"] = [-a1 / (2.0 * a2), math.sqrt(-disc) / (2.0 * abs(a2))]
        models_out.append(m_uni)

        # H1a: In-range real fixed point g* in [0.15, 0.57]: beta(g) = s1*(g-g*) + b2*(g-g*)^2
        models_out.append(fit_model(
            name="H1a_InRange_RealFixedPoint",
            make_beta=lambda p: (lambda g: p[1] * (g - p[0]) + p[2] * (g - p[0]) ** 2),
            p0_list=[np.array([0.45, 0.3, -1.0]), np.array([0.52, -0.3, -1.0]), np.array([0.35, 0.2, -0.5])],
            lb_p=np.array([0.15, -4.0, -15.0]),
            ub_p=np.array([0.57, 4.0, 15.0]),
            with_fse=wf,
        ))

        # H1b: Out-of-range real fixed point g* in [0.57, 0.90]: beta(g) = s1*(g-g*) + b2*(g-g*)^2
        models_out.append(fit_model(
            name="H1b_OutOfRange_RealFixedPoint",
            make_beta=lambda p: (lambda g: p[1] * (g - p[0]) + p[2] * (g - p[0]) ** 2),
            p0_list=[np.array([0.65, 0.4, -1.0]), np.array([0.75, 0.3, -0.5])],
            lb_p=np.array([0.57, -4.0, -15.0]),
            ub_p=np.array([0.90, 4.0, 15.0]),
            with_fse=wf,
        ))

        # H2: Complex fixed point walking bottleneck: beta(g) = -eps - kappa*(g - gm)^2 (eps > 0, kappa > 0)
        models_out.append(fit_model(
            name="H2_ComplexFP_Walking_Quadratic",
            make_beta=lambda p: (lambda g: -p[0] - p[1] * (g - p[2]) ** 2),
            p0_list=[np.array([0.04, 1.5, 0.45]), np.array([0.06, 0.8, 0.52])],
            lb_p=np.array([1e-5, 1e-4, 0.15]),
            ub_p=np.array([0.50, 20.0, 0.60]),
            with_fse=wf,
        ))

        # H3: Monotonic / saturating Nordic-walking slow flow (no interior upturn): beta(g) = -a*g / (1 + b*g)
        models_out.append(fit_model(
            name="H3_Monotonic_Saturating_SlowFlow",
            make_beta=lambda p: (lambda g: -p[0] * g / (1.0 + p[1] * np.maximum(g, 0.0))),
            p0_list=[np.array([0.8, 3.0]), np.array([0.5, 1.0])],
            lb_p=np.array([1e-4, 0.0]),
            ub_p=np.array([10.0, 50.0]),
            with_fse=wf,
        ))

        # H4: Marginal collision double zero (eps = 0): beta(g) = -kappa*(g - g*)^2
        models_out.append(fit_model(
            name="H4_MarginalCollision_DoubleZero",
            make_beta=lambda p: (lambda g: -p[0] * (g - p[1]) ** 2),
            p0_list=[np.array([1.5, 0.52]), np.array([0.8, 0.60])],
            lb_p=np.array([1e-4, 0.15]),
            ub_p=np.array([25.0, 0.85]),
            with_fse=wf,
        ))

    return {
        "train_sizes": train_sizes,
        "test_sizes": test_sizes,
        "models": models_out,
    }


# =============================================================================
# 5. Effective Scaling Dimensions & Conditional FSS Identifiability Audit
# =============================================================================

def delta_phi_from_Q(Q: np.ndarray, gamma: float, gammap: float) -> Tuple[np.ndarray, float]:
    rho = math.sin(gammap * math.pi / 2.0) / math.sin(gamma * math.pi / 2.0)
    denom = 2.0 * math.log(rho)
    return np.log(np.clip(Q, 1e-12, None)) / denom, denom


def audit_exponents_identifiability(
    df_2a: pd.DataFrame,
    df_aux: pd.DataFrame,
) -> Dict[str, Any]:
    # 1. Non-parametric effective Delta_phi(theta, N_orb) on Fig 2a (Q_{7/8, 3/8})
    piv_d = df_2a.pivot(index="theta_idx", columns="N_orb", values="Delta_phi_eff")
    piv_ds = df_2a.pivot(index="theta_idx", columns="N_orb", values="sigma_Delta_phi_eff")

    # Check monotonicity with N_orb across all 16 couplings
    d_arr = piv_d.to_numpy(dtype=float)
    frac_decreasing_with_size = float(np.mean(np.diff(d_arr, axis=1) < 0.0))

    # Largest coupling (theta_16 = 255*pi/512) size evolution of Delta_phi_eff
    theta16_evolution = {
        int(n): [round(float(piv_d.loc[15, n]), 5), round(float(piv_ds.loc[15, n]), 5)]
        for n in sorted(piv_d.columns)
    }

    # Cross-observable spread of Delta_phi_eff at N_orb = 193 across available SO(5) ratios
    cross_obs_193 = {}
    if not df_aux.empty:
        sub193 = df_aux[(df_aux["N_orb"] == 193) & (df_aux["Delta_phi_eff"].notna())]
        for obs_name, grp in sub193.groupby("observable"):
            grp_s = grp.sort_values("theta_idx")
            cross_obs_193[obs_name] = {
                "theta_pi_over_4": float(grp_s.loc[grp_s["theta_idx"] == 7, "Delta_phi_eff"].iloc[0]) if 7 in grp_s["theta_idx"].values else None,
                "theta_max_255pi_512": float(grp_s.loc[grp_s["theta_idx"] == 15, "Delta_phi_eff"].iloc[0]) if 15 in grp_s["theta_idx"].values else None,
            }

    # 2. Conditional 2D Critical / Multicritical FSS Fit Audit on Q_{7/8,3/8}(theta, ell):
    # Q(theta, ell) = Q* + a1*x + a2*x^2 + ell^(-omega)*(b0 + b1*x), x = (theta - theta_c)*ell^(y_s)
    # Test across N_min in {7, 13, 25, 49} and theta >= pi/4 (high-coupling candidate region)
    fss_conditional_fits = []
    for nmin in (7, 13, 25, 49):
        sub = df_2a[(df_2a["N_orb"] >= nmin) & (df_2a["theta_idx"] >= 7)].copy()
        th = sub["theta_rad"].to_numpy(dtype=float)
        ell = sub["ell"].to_numpy(dtype=float)
        qv = sub["Q_78_38"].to_numpy(dtype=float)
        sq = sub["sigma_Q"].to_numpy(dtype=float)

        # Parameter vector: [theta_c, Q_star, y_s, omega, a1, a2, b0, b1]
        # Note unitarity requires Q_star <= sin(3pi/16)/sin(7pi/16) = 0.5664545, test BOTH unconstrained Q* and unitary Q*!
        for mode, q_ub in [("unconstrained_Q*", 0.99), ("unitary_Delta_phi>=0.5", 0.5664545)]:
            lb = np.array([0.70, 0.20, 0.05, 0.10, -5.0, -10.0, -5.0, -10.0])
            ub = np.array([2.40, q_ub, 3.00, 3.00, 5.0, 10.0, 5.0, 10.0])

            def fss_resid(p: np.ndarray) -> np.ndarray:
                tc, qs, ys, om, a1, a2, b0, b1 = p
                x = (th - tc) * ((ell / 7.0) ** ys)
                corr = (ell / 7.0) ** (-om)
                q_pred = qs + a1 * x + a2 * x * x + corr * (b0 + b1 * x)
                return (q_pred - qv) / sq

            best_r = None
            for tc0 in (1.25, 1.55, 1.80):
                for om0 in (0.45, 1.10):
                    p0 = np.clip(np.array([tc0, min(0.45, q_ub - 0.02), 0.8, om0, -0.1, 0.0, -0.05, 0.0]), lb + 1e-6, ub - 1e-6)
                    r = least_squares(fss_resid, x0=p0, bounds=(lb, ub), max_nfev=3000)
                    if best_r is None or r.cost < best_r.cost:
                        best_r = r

            assert best_r is not None
            c2 = float(2.0 * best_r.cost)
            dof = int(len(qv) - len(best_r.x))
            tc, qs, ys, om = (float(x) for x in best_r.x[:4])
            dphi, denom = delta_phi_from_Q(np.array([qs]), 7.0 / 8.0, 3.0 / 8.0)
            ds = 3.0 - ys

            # Jacobian SVD condition number & parameter correlation
            J = best_r.jac
            _, svals, vt = np.linalg.svd(J, full_matrices=False)
            cond_num = float(svals[0] / max(svals[-1], 1e-16))
            s_inv2 = np.where(svals > 1e-12 * svals[0], 1.0 / (svals ** 2), 0.0)
            cov_p = (vt.T * s_inv2) @ vt
            se_p = np.sqrt(np.maximum(np.diag(cov_p), 0.0))
            d_inv = np.where(se_p > 0, 1.0 / se_p, 0.0)
            corr_p = cov_p * np.outer(d_inv, d_inv)

            fss_conditional_fits.append({
                "N_orb_min": nmin,
                "mode": mode,
                "n_pts": int(len(qv)),
                "dof": dof,
                "chi2": c2,
                "chi2_dof": c2 / max(dof, 1),
                "theta_c": tc,
                "theta_c_in_scanned_range": bool(tc <= float(np.max(th)) + 1e-6),
                "theta_c_se": float(se_p[0]),
                "Q_star": qs,
                "Delta_phi": float(dphi[0]),
                "Delta_phi_se": float(se_p[1] / (qs * abs(denom))),
                "Delta_s_if_unstable": ds,
                "Delta_s_se": float(se_p[2]),
                "omega": om,
                "omega_se": float(se_p[3]),
                "jacobian_cond": cond_num,
                "corr_thetac_Qstar": float(corr_p[0, 1]),
                "corr_Qstar_omega": float(corr_p[1, 3]),
                "corr_ys_omega": float(corr_p[2, 3]),
            })

    # 3. Also audit apparent crossings of R_A (from Fig. E1) across adjacent size pairs!
    ra_crossings = []
    if not df_aux.empty and "R_A" in df_aux["observable"].values:
        sub_ra = df_aux[df_aux["observable"] == "R_A"]
        piv_ra = sub_ra.pivot(index="theta_idx", columns="N_orb", values="value")
        th_ra = sub_ra.groupby("theta_idx")["theta_rad"].first().to_numpy(dtype=float)
        pairs = [(7, 13), (13, 25), (25, 49), (49, 97), (69, 137), (97, 193)]
        for n1, n2 in pairs:
            if n1 in piv_ra.columns and n2 in piv_ra.columns:
                diff = (piv_ra[n2] - piv_ra[n1]).to_numpy(dtype=float)
                cross_th = None
                cross_ra = None
                for i in range(len(diff) - 1):
                    if diff[i] * diff[i + 1] <= 0.0 and diff[i] != diff[i + 1]:
                        w_interp = abs(diff[i]) / abs(diff[i + 1] - diff[i])
                        cross_th = float(th_ra[i] + w_interp * (th_ra[i + 1] - th_ra[i]))
                        v1 = piv_ra[n1].to_numpy(dtype=float)
                        cross_ra = float(v1[i] + w_interp * (v1[i + 1] - v1[i]))
                        break
                ra_crossings.append({
                    "pair": f"({n1},{n2})",
                    "crossing_theta_rad": cross_th,
                    "crossing_R_A": cross_ra,
                    "min_diff_R_A(N2)-R_A(N1)": float(np.min(diff)),
                })

    return {
        "frac_Delta_phi_eff_decreasing_with_size": frac_decreasing_with_size,
        "theta_max_Delta_phi_eff_vs_Norb": theta16_evolution,
        "cross_observable_Delta_phi_eff_Norb193": cross_obs_193,
        "conditional_2D_FSS_fits": fss_conditional_fits,
        "R_A_crossing_drift": ra_crossings,
    }


# =============================================================================
# 6. Synthetic Injection-Recovery Power Test on Exact Fig. 2(a) Grid & Noise
# =============================================================================

def run_synthetic_power_audit(
    df_2a: pd.DataFrame,
    n_trials: int = 120,
    seed: int = 20261221,
) -> Dict[str, Any]:
    """
    Quantify statistical distinguishability at N_orb in {25..193} using the exact
    empirical noise matrix sigma_{k,i} of Fig. 2(a):
      Truth A: Real fixed point g* = 0.54 (unitary, Delta_phi ~= 0.68), y_s = 0.8 (Delta_s = 2.2),
               masked by slow FSE c0 * (ell/7)^(-omega) with omega = 0.50 so beta^fd < 0 for all N_orb <= 193!
      Truth B: Pure complex-FP walking flow beta(g) = -eps - kappa*(g - gm)^2 (no real fixed point, FSE = 0)
               fitted to the empirical N_orb >= 25 data.
    """
    rng = np.random.default_rng(seed)
    piv_g = df_2a.pivot(index="theta_idx", columns="N_orb", values="gbar")
    piv_s = df_2a.pivot(index="theta_idx", columns="N_orb", values="sigma_gbar")
    sizes = [25, 49, 69, 97, 137, 193]
    taus = np.array([0.5 * math.log(n) - math.log(7.0) for n in sizes], dtype=float)
    G_emp = piv_g[sizes].to_numpy(dtype=float)
    S_emp = piv_s[sizes].to_numpy(dtype=float)
    g0_emp = G_emp[:, sizes.index(49)].copy()

    # Construct Truth B from best empirical H2 walking fit (FSE=0)
    res_b = least_squares(
        lambda v: ((rk4_integrate_rg(v[:16], taus, lambda g: -v[16] - v[17] * (g - v[18]) ** 2) - G_emp) / S_emp).ravel(),
        x0=np.concatenate([g0_emp, np.array([0.04, 1.2, 0.48])]),
        bounds=(
            np.concatenate([np.clip(g0_emp - 0.1, 0.01, 0.9), [1e-5, 1e-4, 0.15]]),
            np.concatenate([np.clip(g0_emp + 0.1, 0.02, 0.95), [0.4, 20.0, 0.60]]),
        ),
    )
    G_truth_walking = rk4_integrate_rg(
        res_b.x[:16], taus, lambda g: -res_b.x[16] - res_b.x[17] * (g - res_b.x[18]) ** 2
    )

    # Construct Truth A: genuine unitary real fixed point g* = 0.54 (Delta_phi ~= 0.684 >= 0.5),
    # slope s1 = +0.75 (Delta_s = 2.25), b2 = -1.6, PLUS slow FSE amplitude +0.095*(ell/7)^(-0.55)
    # (positive FSE decaying with ell makes gbar(ell) decrease faster, so beta^fd < 0 everywhere up to N_orb=193!)
    g0_a = np.linspace(0.06, 0.535, 16)
    G_asym_a = rk4_integrate_rg(g0_a, taus, lambda g: 0.75 * (g - 0.54) - 1.6 * (g - 0.54) ** 2)
    fse_a = (0.095 * (G_asym_a / 0.54)) * (np.exp(-0.55 * taus)[None, :])
    G_truth_realfp_fse = G_asym_a + fse_a

    # Check how often Truth A exhibits NO positive beta^fd on (97, 193)
    dln_last = 0.5 * math.log(193.0 / 97.0)
    truth_a_max_beta_97_193 = float(np.max((G_truth_realfp_fse[:, -1] - G_truth_realfp_fse[:, -3]) / dln_last))

    false_no_zero_rate_on_truth_A = 0
    walking_fits_truth_A_chi2dof = []
    realfp_fse_fits_truth_B_chi2dof = []

    for _ in range(n_trials):
        # Sample from Truth A (real FP + slow FSE)
        Ga_sim = G_truth_realfp_fse + rng.normal(0.0, S_emp)
        bfd_last = (Ga_sim[:, -1] - Ga_sim[:, -3]) / dln_last
        if np.all(bfd_last < 0.0):
            false_no_zero_rate_on_truth_A += 1
        # Fit pure walking H2 (no FSE, 19 params, dof = 96 - 19 = 77) to Truth A!
        r_walk_on_a = least_squares(
            lambda v: ((rk4_integrate_rg(v[:16], taus, lambda g: -v[16] - v[17] * (g - v[18]) ** 2) - Ga_sim) / S_emp).ravel(),
            x0=np.concatenate([Ga_sim[:, 1], np.array([0.04, 1.2, 0.50])]),
            bounds=(
                np.concatenate([np.clip(Ga_sim[:, 1] - 0.15, 0.005, 0.9), [1e-5, 1e-4, 0.15]]),
                np.concatenate([np.clip(Ga_sim[:, 1] + 0.15, 0.02, 0.98), [0.5, 25.0, 0.65]]),
            ),
            max_nfev=800,
        )
        walking_fits_truth_A_chi2dof.append(float(2.0 * r_walk_on_a.cost) / (96 - 19))

        # Sample from Truth B (true complex-FP walking) and fit Real-FP + FSE (22 params, dof = 74)
        Gb_sim = G_truth_walking + rng.normal(0.0, S_emp)
        r_fp_on_b = least_squares(
            lambda v: ((
                rk4_integrate_rg(v[:16], taus, lambda g: v[17] * (g - v[16]) + v[18] * (g - v[16]) ** 2)
                + (v[19] + v[20] * (Gb_sim[:, [1]] - 0.35)) * np.exp(-v[21] * taus)[None, :]
                - Gb_sim
            ) / S_emp).ravel(),
            x0=np.concatenate([Gb_sim[:, 1], np.array([0.53, 0.6, -1.2, 0.05, 0.05, 0.6])]),
            bounds=(
                np.concatenate([np.clip(Gb_sim[:, 1] - 0.15, 0.005, 0.9), [0.35, -3.0, -10.0, -0.3, -0.4, 0.2]]),
                np.concatenate([np.clip(Gb_sim[:, 1] + 0.15, 0.02, 0.98), [0.566, 3.0, 10.0, 0.3, 0.4, 3.0]]),
            ),
            max_nfev=800,
        )
        realfp_fse_fits_truth_B_chi2dof.append(float(2.0 * r_fp_on_b.cost) / (96 - 22))

    return {
        "n_trials": n_trials,
        "truth_A_unitary_realFP_with_omega0.55_FSE": {
            "g_star_true": 0.54,
            "Delta_phi_true": 0.684,
            "Delta_s_true": 2.25,
            "omega_true": 0.55,
            "noiseless_max_beta_fd_97_193": truth_a_max_beta_97_193,
            "prob_all_beta_fd_97_193_negative": false_no_zero_rate_on_truth_A / n_trials,
            "pure_walking_H2_fit_mean_chi2_dof": float(np.mean(walking_fits_truth_A_chi2dof)),
            "prob_pure_walking_H2_unrejected_p_gt_0.05": float(
                np.mean([chi2_dist.sf(c * 77, 77) > 0.05 for c in walking_fits_truth_A_chi2dof])
            ),
        },
        "truth_B_complexFP_walking": {
            "eps_true": float(res_b.x[16]),
            "kappa_true": float(res_b.x[17]),
            "gm_true": float(res_b.x[18]),
            "realFP_plus_FSE_fit_mean_chi2_dof": float(np.mean(realfp_fse_fits_truth_B_chi2dof)),
            "prob_realFP_plus_FSE_unrejected_p_gt_0.05": float(
                np.mean([chi2_dist.sf(c * 74, 74) > 0.05 for c in realfp_fse_fits_truth_B_chi2dof])
            ),
        },
    }


# =============================================================================
# 7. Auxiliary Figures Extraction (Fig. S1, Fig. E1, Fig. S2)
# =============================================================================

def extract_auxiliary_so5_figures(eprint_dir: Path) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    aux_rows = []
    diag: Dict[str, Any] = {}

    # 1. Fig. S1: 4 rows x 2 cols -> Q_{1,1/2}, Q_{1,7/12}, Q_{7/8,1/2}, Q_{7/8,3/8}
    figs1_path = eprint_dir / "figs1.pdf"
    if figs1_path.exists():
        p_s1 = parse_pdf_page_primitives(figs1_path)
        boxes_s1 = sorted(p_s1["clip_boxes"], key=lambda b: (-round(b[1], 1), round(b[0], 1)))
        s1_ratios = [("Q_1_1/2", 1.0, 0.5), ("Q_1_7/12", 1.0, 7.0 / 12.0), ("Q_7/8_1/2", 7.0 / 8.0, 0.5), ("Q_7/8_3/8_S1", 7.0 / 8.0, 3.0 / 8.0)]
        col0_boxes = sorted([b for b in boxes_s1 if b[0] < 120.0], key=lambda b: -b[1])
        legend_col0 = None
        for r_idx, box in enumerate(col0_boxes[:4]):
            cal = calibrate_subplot_axes(box, p_s1)
            series, lmap = extract_panel_series(box, cal, p_s1, fallback_legend=legend_col0)
            if legend_col0 is None and lmap:
                legend_col0 = lmap
            obs_name, gam, gamp = s1_ratios[r_idx]
            for s in series:
                try:
                    norb = int(s["label"])
                except ValueError:
                    continue
                for pt in s["points"]:
                    lbl_th, th_ex = snap_theta_exact(pt["x"])
                    dphi, denom = delta_phi_from_Q(np.array([pt["y"]]), gam, gamp)
                    sdphi = pt["y_sigma"] / (max(pt["y"], 1e-12) * abs(denom))
                    aux_rows.append({
                        "source_file": "figs1.pdf",
                        "observable": obs_name,
                        "N_orb": norb,
                        "theta_idx": pt["point_idx"],
                        "theta_label": lbl_th,
                        "theta_rad": th_ex,
                        "value": pt["y"],
                        "sigma": pt["y_sigma"],
                        "Delta_phi_eff": float(dphi[0]),
                        "sigma_Delta_phi_eff": float(sdphi),
                    })
        diag["figs1_panels_col0"] = len(col0_boxes)

    # 2. Fig. E1: 3 rows x 2 cols -> R_A, R_{012}, R_{0123}
    fige1_path = eprint_dir / "fige1.pdf"
    if fige1_path.exists():
        p_e1 = parse_pdf_page_primitives(fige1_path)
        boxes_e1 = sorted(p_e1["clip_boxes"], key=lambda b: (-round(b[1], 1), round(b[0], 1)))
        col0_e1 = sorted([b for b in boxes_e1 if b[0] < 120.0], key=lambda b: -b[1])
        e1_names = ["R_A", "R_012", "R_0123"]
        legend_e1 = None
        for r_idx, box in enumerate(col0_e1[:3]):
            cal = calibrate_subplot_axes(box, p_e1)
            series, lmap = extract_panel_series(box, cal, p_e1, fallback_legend=legend_e1)
            if legend_e1 is None and lmap:
                legend_e1 = lmap
            obs_name = e1_names[r_idx]
            for s in series:
                try:
                    norb = int(s["label"])
                except ValueError:
                    continue
                for pt in s["points"]:
                    lbl_th, th_ex = snap_theta_exact(pt["x"])
                    val, sig = pt["y"], pt["y_sigma"]
                    dphi, sdphi = (np.nan, np.nan)
                    if obs_name == "R_012" and val > -1.9:
                        dphi = 6.0 / (val + 2.0)
                        sdphi = 6.0 * sig / ((val + 2.0) ** 2)
                    elif obs_name == "R_0123" and val > -2.9:
                        dphi = 12.0 / (val + 3.0)
                        sdphi = 12.0 * sig / ((val + 3.0) ** 2)
                    aux_rows.append({
                        "source_file": "fige1.pdf",
                        "observable": obs_name,
                        "N_orb": norb,
                        "theta_idx": pt["point_idx"],
                        "theta_label": lbl_th,
                        "theta_rad": th_ex,
                        "value": val,
                        "sigma": sig,
                        "Delta_phi_eff": dphi,
                        "sigma_Delta_phi_eff": sdphi,
                    })
        diag["fige1_panels_col0"] = len(col0_e1)

    # 3. Fig. S2: Normalized two-point correlator C_A(r)/C_A(0) vs r*sqrt(N_orb) at N_orb = 193
    figs2_path = eprint_dir / "figs2.pdf"
    if figs2_path.exists():
        p_s2 = parse_pdf_page_primitives(figs2_path)
        if p_s2["clip_boxes"]:
            b_s2 = p_s2["clip_boxes"][0]
            cal_s2 = calibrate_subplot_axes(b_s2, p_s2)
            series_s2, _ = extract_panel_series(b_s2, cal_s2, p_s2)
            s2_slopes = {}
            for s in series_s2:
                # Fit large-distance chord power-law C(r)/C(0) ~ r^(-2*Delta_phi_eff) for r*sqrt(Norb) in [12, 26]
                xs = np.array([pt["x"] for pt in s["points"]], dtype=float)
                ys = np.array([pt["y"] for pt in s["points"]], dtype=float)
                mask = (xs >= 12.0) & (xs <= 26.5) & (ys > 0)
                if np.sum(mask) >= 4:
                    slope, _ = np.polyfit(np.log(xs[mask]), np.log(ys[mask]), 1)
                    s2_slopes[s["label"]] = round(float(-0.5 * slope), 5)
            diag["figs2_N193_tail_Delta_phi_eff"] = s2_slopes

    return pd.DataFrame(aux_rows), diag


# =============================================================================
# 8. Main Driver & Complete Deliverables Export
# =============================================================================

def main() -> None:
    configure_utf8()
    cwd = Path.cwd()
    eprint_dir = cwd / "raw" / "eprint_src"
    fig2_path = eprint_dir / "fig2.pdf"
    if not fig2_path.exists():
        raise FileNotFoundError(f"Missing primary figure source: {fig2_path}")

    # --- Module 1: Parse Fig. 2 (Main SO(5) figure) ---
    prim2 = parse_pdf_page_primitives(fig2_path)
    boxes2 = sorted(prim2["clip_boxes"], key=lambda b: b[0])
    if len(boxes2) < 2:
        raise RuntimeError(f"Expected 2 panels in fig2.pdf, found {boxes2}")
    box_2a, box_2b = boxes2[0], boxes2[1]
    cal_2a = calibrate_subplot_axes(box_2a, prim2)
    cal_2b = calibrate_subplot_axes(box_2b, prim2)

    series_2a, _ = extract_panel_series(box_2a, cal_2a, prim2)
    series_2b, _ = extract_panel_series(box_2b, cal_2b, prim2)

    rows_2a = []
    for s in series_2a:
        norb = int(s["label"])
        s_mon = 0.5 * (norb - 1)
        ell = math.sqrt(norb)
        for pt in s["points"]:
            th_lbl, th_exact = snap_theta_exact(pt["x"])
            u_val = math.cos(th_exact)
            vn_val = math.sin(th_exact)
            v_over_u = 2.0 * math.tan(th_exact)  # N=2 => V/U = 2*tan(theta)
            q_val = pt["y"]
            q_sig = pt["y_sigma"]
            dphi, denom = delta_phi_from_Q(np.array([q_val]), 7.0 / 8.0, 3.0 / 8.0)
            sdphi = q_sig / (max(q_val, 1e-12) * abs(denom))
            rows_2a.append({
                "N_orb": norb,
                "s_monopole": s_mon,
                "ell": round(ell, 8),
                "theta_idx": pt["point_idx"],
                "theta_label": th_lbl,
                "theta_extracted_rad": pt["x"],
                "theta_rad": th_exact,
                "theta_snap_resid": abs(pt["x"] - th_exact),
                "U_cos_theta": u_val,
                "V_over_2_sin_theta": vn_val,
                "V_over_U": v_over_u,
                "Q_78_38": q_val,
                "sigma_Q": q_sig,
                "gbar": 1.0 - q_val,
                "sigma_gbar": q_sig,
                "Delta_phi_eff": float(dphi[0]),
                "sigma_Delta_phi_eff": float(sdphi),
                "pdf_x_pt": pt["x_pt"],
                "pdf_y_pt": pt["y_pt"],
                "pdf_ylo_pt": pt["ylo_pt"],
                "pdf_yhi_pt": pt["yhi_pt"],
                "errbar_mid_diff_pt": pt["mid_diff_pt"],
            })

    df_2a = pd.DataFrame(rows_2a).sort_values(["N_orb", "theta_idx"]).reset_index(drop=True)
    df_2a.to_csv(cwd / "so5_fig2a_Q78_38_table.csv", index=False, encoding="utf-8")

    # --- Auxiliary SO(5) figures extraction & cross-check ---
    df_aux, aux_diag = extract_auxiliary_so5_figures(eprint_dir)
    if not df_aux.empty:
        df_aux.to_csv(cwd / "so5_auxiliary_observables_table.csv", index=False, encoding="utf-8")

    s1_q78_38_max_diff = None
    if not df_aux.empty and "Q_7/8_3/8_S1" in df_aux["observable"].values:
        m_chk = pd.merge(
            df_2a[["N_orb", "theta_idx", "Q_78_38"]],
            df_aux[df_aux["observable"] == "Q_7/8_3/8_S1"][["N_orb", "theta_idx", "value"]],
            on=["N_orb", "theta_idx"],
        )
        if not m_chk.empty:
            s1_q78_38_max_diff = float(np.max(np.abs(m_chk["Q_78_38"] - m_chk["value"])))

    # --- Module 2: Replicate & Audit Fig. 2(b) flow estimators ---
    df_2b, estimator_audit = replicate_and_audit_fig2(df_2a, series_2b)
    df_2b.to_csv(cwd / "so5_fig2b_published_vs_recomputed.csv", index=False, encoding="utf-8")

    # --- Module 3: Unknown FSE Continuum Extrapolation ---
    fse_extrap = continuum_extrapolation_fixed_gbar(df_2a, n_boot=400)

    # --- Module 4: Global RG-Trajectory ODE Model Comparison + Holdout Validation ---
    rg_models_N25 = run_global_rg_model_comparison(df_2a, n_min=25, holdout_n_max_train=None)
    rg_models_N13 = run_global_rg_model_comparison(df_2a, n_min=13, holdout_n_max_train=None)
    rg_models_holdout = run_global_rg_model_comparison(df_2a, n_min=13, holdout_n_max_train=97)

    # --- Module 5: Exponent Identifiability & Synthetic Power Test ---
    exp_audit = audit_exponents_identifiability(df_2a, df_aux)
    power_audit = run_synthetic_power_audit(df_2a, n_trials=120)

    full_results = {
        "provenance": {
            "paper_arxiv": "2612.27410v1",
            "primary_figure": "raw/eprint_src/fig2.pdf",
            "fig2_sha256": prim2["sha256"],
            "calibration_2a": cal_2a,
            "calibration_2b": cal_2b,
            "n_points_2a": int(len(df_2a)),
            "sizes_N_orb": sorted(df_2a["N_orb"].unique().tolist()),
            "couplings_theta": df_2a[df_2a["N_orb"] == 7]["theta_label"].tolist(),
            "max_theta_snap_resid_rad": float(df_2a["theta_snap_resid"].max()),
            "max_errbar_mid_diff_pt_2a": float(df_2a["errbar_mid_diff_pt"].max()),
            "cross_check_fig2a_vs_figs1_max_diff": s1_q78_38_max_diff,
            "auxiliary_figures": aux_diag,
        },
        "module2_estimator_audit": estimator_audit,
        "module3_fse_continuum_extrapolation": fse_extrap,
        "module4_global_rg_models_N_ge_25": rg_models_N25,
        "module4_global_rg_models_N_ge_13": rg_models_N13,
        "module4_holdout_train_le_97_test_137_193": rg_models_holdout,
        "module5_exponents_audit": exp_audit,
        "module5_synthetic_power_audit": power_audit,
    }
    (cwd / "so5_analysis_results.json").write_text(
        json.dumps(full_results, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    # Export complete Markdown tables for verifiable audit
    md_lines = [
        "# arXiv:2612.27410v1 SO(5) 主图完整取数与统计检验详表",
        "",
        f"- 原始图源文件：`raw/eprint_src/fig2.pdf`（SHA-256: `{prim2['sha256']}`）",
        f"- 提取点数：{len(df_2a)} 组独立观测（8 个尺寸 × 16 个耦合角），误差棒中心对称最大偏差 `{df_2a['errbar_mid_diff_pt'].max():.2e}` pt，与补充图 `figs1.pdf` 交叉核对最大差值 `{s1_q78_38_max_diff}`。",
        "",
        "## 表 1：图 2(a) $Q_{7/8,3/8}(\\theta, N_{\\mathrm{orb}}) \\pm \\sigma_Q$ 完整提取表（128 点）",
        "",
        "| $N_{\\mathrm{orb}}$ | $\\ell=\\sqrt{N_{\\mathrm{orb}}}$ | $\\theta$ | $\\theta$ (rad) | $Q_{7/8,3/8}$ | $\\sigma_Q$ | $\\bar g = 1-Q$ | $\\Delta_{\\phi,\\mathrm{eff}}$ | $\\sigma_{\\Delta_{\\phi,\\mathrm{eff}}}$ |",
        "|---:|---:|:---|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in df_2a.iterrows():
        md_lines.append(
            f"| {int(r['N_orb'])} | {r['ell']:.4f} | `{r['theta_label']}` | {r['theta_rad']:.6f} | "
            f"{r['Q_78_38']:.6f} | {r['sigma_Q']:.6f} | {r['gbar']:.6f} | "
            f"{r['Delta_phi_eff']:.5f} | {r['sigma_Delta_phi_eff']:.5f} |"
        )
    (cwd / "so5_phase1_report_tables.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    # Print concise, high-information summary to stdout
    s_lines = [
        "=== PHASE 1B QUANTITATIVE AUDIT SUMMARY (arXiv:2612.27410v1, SO(5) / Sp(2)) ===",
        f"[1] EXTRACTION & CALIBRATION (raw/eprint_src/fig2.pdf, sha256={prim2['sha256'][:16]}...):",
        f"  - Panel 2a points extracted: {len(df_2a)} (sizes={sorted(df_2a['N_orb'].unique().tolist())}, 16 couplings pi/32..255pi/512)",
        f"  - Max tick calibration residual: 2a_x={cal_2a['x_cal']['max_tick_residual']:.2e}, 2a_y={cal_2a['y_cal']['max_tick_residual']:.2e}, 2b_x={cal_2b['x_cal']['max_tick_residual']:.2e}, 2b_y={cal_2b['y_cal']['max_tick_residual']:.2e}",
        f"  - Max theta grid snap residual: {df_2a['theta_snap_resid'].max():.2e} rad | Max errorbar midpoint asymmetry: {df_2a['errbar_mid_diff_pt'].max():.2e} pt",
        f"  - Cross-figure check |Q_fig2a - Q_figs1|: {s1_q78_38_max_diff}",
        f"  - Panel 2b series extracted: {[(s['label'], len(s['points'])) for s in series_2b]}",
        "",
        "[2] REPLICATION OF PAPER FLOW ESTIMATORS (Eq. 5 fd & Eq. 6 fit):",
        f"  - Eq.(5) 96 finite-diff points max |recomputed - plotted|: d_gbar={estimator_audit['fd_96pts_max_abs_diff']['gbar_av']:.3e}, d_beta={estimator_audit['fd_96pts_max_abs_diff']['beta_fd']:.3e}, d_sigma={estimator_audit['fd_96pts_max_abs_diff']['sigma_beta_fd']:.3e}",
        f"  - Eq.(6) 16 fit points variant comparison: {json.dumps(estimator_audit['fit_16pts_variants'])}",
        f"  - Eq.(6) log-linear fit chi2/dof across 16 couplings: mean={estimator_audit['fit_chi2_dof_stats']['mean']:.3f}, max={estimator_audit['fit_chi2_dof_stats']['max']:.3f}, count(>2)={estimator_audit['fit_chi2_dof_stats']['n_gt_2']}",
        f"  - Window sensitivity of shallowest beta^fit: {json.dumps(estimator_audit['window_min_beta_summary'])}",
        "",
        "[3] CONTINUUM EXTRAPOLATION UNDER UNKNOWN FSE EXPONENT eta IN [0.15, 3.0] (GLS with exact pair covariance):",
    ]
    for cut_k, rep_d in fse_extrap["extrapolation_by_size_cut"].items():
        s_lines.append(f"  * Cut {cut_k}:")
        for gk, gv in rep_d.items():
            ci = gv["profile_95ci_unknown_eta"]
            e1 = gv["fixed_eta"].get("eta=1.0", {})
            s_lines.append(
                f"    {gk}: best_eta={gv['best_eta']:.2f}, beta_inf={gv['best_beta_inf']:.4f}+/-{gv['best_se']:.4f} | "
                f"eta=1.0 -> {e1.get('beta_inf', np.nan):.4f}+/-{e1.get('se', np.nan):.4f} | "
                f"unknown-eta 95% profile CI=[{ci[0]:.4f}, {ci[1]:.4f}], crosses_0={gv['can_cross_zero_within_95ci']}"
            )
    s_lines.append(f"  * Zero & slope drift vs assumed eta (N>=13): {json.dumps(fse_extrap['zero_and_slope_drift_vs_eta'])}")

    s_lines.append("\n[4] GLOBAL RG-TRAJECTORY ODE MODEL SELECTION (Raw independent data, N_orb >= 25):")
    for m in rg_models_N25["models"]:
        extra = ""
        if "discriminant_a1^2-4a0a2" in m:
            extra = f" | disc={m['discriminant_a1^2-4a0a2']:.4f}, roots={m.get('roots_g') or m.get('complex_roots_re_im')}"
        s_lines.append(
            f"  - {m['model']} (FSE={m['with_fse']}): chi2/dof={m['chi2']:.2f}/{m['dof']} ({m['chi2_dof']:.3f}, p={m['p_value']:.3f}), "
            f"AIC={m['AIC']:.2f}, BIC={m['BIC']:.2f}, params={[round(x,4) for x in m['beta_params']]}"
            f"{' fse=' + str([round(x,3) for x in m['fse_params_c0_c1_eta']]) if m['with_fse'] else ''}{extra}"
        )

    s_lines.append("\n[4b] HOLDOUT PREDICTION (Train N_orb in [13..97] -> Predict N_orb in {137, 193}):")
    for m in rg_models_holdout["models"]:
        s_lines.append(
            f"  - {m['model']} (FSE={m['with_fse']}): train_chi2/dof={m['chi2_dof']:.3f}, holdout_MSE_chi2_per_pt={m['holdout_pred_chi2_per_pt']:.3f}"
        )

    s_lines.append("\n[5] EXPONENTS (Delta_phi, Delta_s, omega) IDENTIFIABILITY & R_A CROSSING DRIFT:")
    s_lines.append(f"  - Fraction of (theta, size-step) with Delta_phi_eff decreasing as N_orb grows: {exp_audit['frac_Delta_phi_eff_decreasing_with_size']:.4f}")
    s_lines.append(f"  - theta_max=255pi/512 Delta_phi_eff(N_orb): {exp_audit['theta_max_Delta_phi_eff_vs_Norb']}")
    s_lines.append(f"  - Cross-observable Delta_phi_eff at N_orb=193: {json.dumps(exp_audit['cross_observable_Delta_phi_eff_Norb193'])}")
    s_lines.append(f"  - Fig. S2 (N_orb=193) chord-distance power-law tail Delta_phi_eff: {json.dumps(aux_diag.get('figs2_N193_tail_Delta_phi_eff', {}))}")
    s_lines.append(f"  - R_A apparent crossing drift across size pairs: {json.dumps(exp_audit['R_A_crossing_drift'])}")
    s_lines.append("  - Forced 2D critical FSS fits on Q_{7/8,3/8} (theta >= pi/4):")
    for cf in exp_audit["conditional_2D_FSS_fits"]:
        s_lines.append(
            f"    N>={cf['N_orb_min']} [{cf['mode']}]: chi2/dof={cf['chi2_dof']:.3f}, theta_c={cf['theta_c']:.3f}+/-{cf['theta_c_se']:.3f} "
            f"(in_range={cf['theta_c_in_scanned_range']}), Delta_phi={cf['Delta_phi']:.3f}+/-{cf['Delta_phi_se']:.3f}, "
            f"Delta_s={cf['Delta_s_if_unstable']:.3f}+/-{cf['Delta_s_se']:.3f}, omega={cf['omega']:.3f}+/-{cf['omega_se']:.3f}, "
            f"cond(J)={cf['jacobian_cond']:.1e}, corr(Q*,om)={cf['corr_Qstar_omega']:.3f}"
        )

    s_lines.append("\n[6] SYNTHETIC INJECTION-RECOVERY STATISTICAL POWER AUDIT (120 MC trials on Fig 2a noise grid):")
    s_lines.append(f"  - {json.dumps(power_audit)}")

    out_txt = "\n".join(s_lines) + "\n"
    (cwd / "phase1_analysis_summary.txt").write_text(out_txt, encoding="utf-8")
    print(out_txt)


if __name__ == "__main__":
    main()
```

### 代执行命令（在 `e:\codexfiles\dqcp_vstmixing\gemini_carbon_fuzzy_mc` 内）
```powershell
python phase1_extract_and_analyze.py
```

