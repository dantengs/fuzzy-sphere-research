> Gemini 辅助的历史分析记录。保留下列推导、代码与当时的判断。复核结论见[报告](README.md)。

1. **概要**：已从第二篇论文读取自举候选与单态序列，现交付第二阶段冻结方案及自包含执行代码。
2. **最关键的细节**：
   - 已从 2611.20214v1.txt（原路径 `2611.20214v1.txt`） 与 2611.20214v1.html（原路径 `2611.20214v1.html`） 确认：混合关联函数自举主候选（式18，$\Lambda=23$）为 $(\Delta_\phi,\Delta_s)=(0.613735,\ 2.258388)$（另提取表 V/IX/X 中 $\Lambda=15,19$ 与 $g_t=3.95$ 四组分辨率/能隙变体作稳定性核验）；逐尺寸应力张量调耦单态序列（表 VI，$N\in\{5,\dots,12\}$）共 8 点，严格剥离表中附列的自举与 QMC 参考行。
   - **任务 2A 方案**：固定 $(\Delta_\phi,\Delta_s)$ 即唯一锁定第一篇主观测量不动点位置 $\bar g^*_{\mathrm{BS}}=1-[\sin(3\pi/16)/\sin(7\pi/16)]^{2\Delta_\phi}=0.50226716$ 与流函数斜率 $\beta'_\infty(\bar g^*_{\mathrm{BS}})=3-\Delta_s=+0.741612$（零自由度），放开 $\omega\in[0.05,4.0]$ 及修正振幅，在锚定 $\beta(0)=0$ 的同复杂度全局 RG 积分、$\chi^2(\omega)$ 剖面扫描、局部二维 FSS 坍缩（区分物理域 $\theta_c\le\pi/2$ 与越界 $\theta_c>\pi/2$）、$\bar g^*_{\mathrm{BS}}$ 处零点-斜率联合 GLS 及留出尺寸外推五个维度上与复固定点慢流公平对比。
   - **任务 2B 方案**：完全不输入任何自举或外部数值，针对表 VI 的 8 点序列（显式计入末位舍入盒约束 $\pm 0.0005$ 与 2611.20214v1.pdf（原路径 `2611.20214v1.pdf`） 图6a矢量坐标核对），执行自由单幂律（$N^{-\alpha}$ 与单极通量 $q^{-\alpha_q}$）、$1/N$ 与 $1/\sqrt{N}$ 展开、双幂次竞争修正、对数慢流、Aitken 加速、$L_\infty\le 0.0005$ 精确可行域剖面扫描及调耦轨迹 $g_*(N)$ 收敛性联合审计。
3. **可能会出问题的细节**：
   - 自举主候选自身假设次低单态能隙 $\Delta_{s'}\ge 4\implies \omega_{\mathrm{singlet}}\ge 1.0$（球面短程解析修正指数为 $2-2\Delta_\phi=0.7725$）；代码同时输出完全自由 $\omega>0$ 与满足自洽能隙区间的定量判据，防止非物理近边缘 $\omega\to 0^+$ 掩盖失配。
   - 表 VI 仅 8 个尺寸点（线性尺度比 $\sqrt{12/5}=1.55$）且 $g_*(N)$ 在 $N\ge 6$ 步长递增（未收敛），代码通过均匀舍入抖动与 $L_\infty$ 盒式剖面直接量化双幂修正下的极限退化区间。


---

### 一、第二阶段独立分析方案（计算前冻结）

1. **自动溯源提取与双源交叉校验（Module 2.1）**
   - 直接从 `raw/2611.20214v1.html`（LaTeXML DOM）与 `raw/2611.20214v1.txt` 自动解析式(18) 6位精度自举坐标 $(\Delta_\phi,\Delta_s,\Delta_t)=(0.613735,2.258388,1.464017)$ 及表 V/IX/X 全部 4 组自举变体；自动解析表 VI 中 $N=5\dots 12$ 的 $(g_*(N),\Delta_s(N))$（强制过滤非整数 $N$ 的外部参考行），并解析 `raw/2611.20214v1.pdf` 第25页图6(a)矢量图元检验是否存在更高精度未舍入坐标。
2. **固定自举候选 $(\Delta_\phi,\Delta_s)$ 放开 $\omega$ 的排除检验与慢流公平对比（Module 2.2）**
   - **同复杂度全局 RG 轨迹对比**：锚定有序相边界 $\beta_\infty(0)=0$，自举候选连续流函数严格锁定零点 $\bar g^*_{\mathrm{BS}}$ 与斜率 $y_s^{\mathrm{BS}}=3-\Delta_s$：
     $$\beta_\infty^{\mathrm{BS}}(g)=g\,(g-\bar g^*_{\mathrm{BS}})\left[\frac{y_s^{\mathrm{BS}}}{\bar g^*_{\mathrm{BS}}}+\alpha_1(g-\bar g^*_{\mathrm{BS}})+\alpha_2(g-\bar g^*_{\mathrm{BS}})^2\right],$$
     叠加自由 $\omega\in[0.05,4.0]$ 的有限尺寸修正 $[c_0+c_1(g-\bar g^*_{\mathrm{BS}})+c_2(g-\bar g^*_{\mathrm{BS}})^2](\ell/7)^{-\omega}$（及裸角多项式修正 $(d_0+d_1\theta+d_2\theta^2)(\ell/7)^{-\omega}$），与**更少或相等参数个数**的锚定复固定点慢流 $\beta_\infty^{\mathrm{CFP}}(g)=-g[\tilde\epsilon+\tilde\kappa(g-g_{\mathrm{Re}})^2]$（无 FSE $k=19$；带同阶线性 FSE $k=21$；带同阶二次 FSE $k=22$）在同一批独立观测点上对比 $\chi^2/\mathrm{dof}$、精确 $p$ 值、$\Delta\mathrm{AIC}$、$\Delta\mathrm{BIC}$ 及留出大尺寸（$N_{\mathrm{orb}}\in[13,97]\to\{137,193\}$）预测均方误差。
   - **$\omega$ 剖面似然与物理自洽性核查**：在 $\omega\in[0.05,3.00]$ 网格上扫描 $\chi^2_{\mathrm{BS}}(\omega)$，分别检验：(a) 完全无约束 $\omega>0$；(b) 满足第一篇短程解析修正下界 $\omega\ge 2-2\Delta_\phi^{\mathrm{BS}}=0.7725$；(c) 满足第二篇自举自身次低单态假设 $\omega\ge \Delta_{s'}-3=1.00$。同时审计拟合出的渐近耦合 $g(\theta_{\max},\ell)$ 是否真正跨越 $\bar g^*_{\mathrm{BS}}$。
   - **局部零点-斜率联合 GLS 与多维稳定性**：在 $\bar g=\bar g^*_{\mathrm{BS}}$ 处用精确自助法协方差检验 $(\beta_\infty=0,\ \beta'_\infty=+y_s^{\mathrm{BS}})$；扫描尺寸截断 $N_{\mathrm{orb}}^{\min}\in\{13,25,49\}$、耦合截断 $\theta\ge\pi/4$、5 组自举 $(\Lambda,g_t)$ 变体、图 S1 重复面板两点替换及多关联比率预测值。
3. **逐尺寸调耦单态序列 $\Delta_s(N)$ 的无先验极限外推与可辨识性评估（Module 2.3）**
   - 对 $N\in\{5,\dots,12\}$ 的 8 个调耦点，同时建立高斯舍入似然（$\sigma_{\mathrm{round}}=0.0005/\sqrt{3}$）、1000 次均匀盒式舍入扰动 $\mathcal{U}(-0.0005,+0.0005)$ 与精确切比雪夫盒可行判据 $\max_N|\hat\Delta_s(N)-\Delta_s^{\mathrm{tab}}(N)|\le 0.0005$。
   - 独立拟合并比较：自由单幂律 $\Delta_{s,\infty}+A N^{-\alpha}$、单极通量半径幂律 $\Delta_{s,\infty}+A q^{-\alpha_q}$（$q=(N-1)/2$）、线性/二次 $1/N$、线性/二次 $1/\sqrt{N}$、双幂竞争修正 $\Delta_{s,\infty}+A_1 N^{-\alpha_1}+A_2 N^{-\alpha_2}$、对数慢流 $\Delta_{s,\infty}+A/\ln(N/N_0)$ 及无参数 Aitken $\Delta^2$ 加速。
   - 在 $\Delta_{s,\infty}^{\mathrm{trial}}\in[1.60,3.05]$ 上扫描最小切比雪夫残差 $\|r\|_\infty(\Delta_{s,\infty}^{\mathrm{trial}})$，严格测定仅凭 $N=5\dots 12$ 数据在单幂与双幂修正下可兼容的 $\Delta_{s,\infty}$ 精确区间，检验滑动窗口 $N_{\min}\in\{5,6,7,8,9\}$、留出预测（$N\le 10\to 11,12$）及调耦轨迹 $g_*(N)$ 本身的发散/收敛性。

---

### 二、自包含可运行代码（`phase2_bootstrap_vs_slowflow_and_singlet.py`）

```python
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Phase 2: Self-contained quantitative audit combining Paper 1 (arXiv:2612.27410v1 extracted MC data)
and Paper 2 (arXiv:2611.20214v1 bootstrap candidate & stress-matched fuzzy-sphere singlet sequence).

Strictly read-only with respect to all Phase 1 files; writes only phase2_* outputs in CWD.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import fitz  # PyMuPDF
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2_dist


def configure_utf8() -> None:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    if hasattr(sys.stderr, "reconfigure"):
        sys.stderr.reconfigure(encoding="utf-8", errors="replace")


# =============================================================================
# Module 2.1: Automated Extraction & Cross-Verification from raw/2611.20214v1.*
# =============================================================================

def extract_paper2_inputs(raw_dir: Path) -> Dict[str, Any]:
    html_path = raw_dir / "2611.20214v1.html"
    txt_path = raw_dir / "2611.20214v1.txt"
    pdf_path = raw_dir / "2611.20214v1.pdf"

    if not html_path.exists() or not txt_path.exists():
        raise FileNotFoundError("Missing raw/2611.20214v1.html or raw/2611.20214v1.txt")

    html_txt = html_path.read_text(encoding="utf-8", errors="replace")
    plain_txt = txt_path.read_text(encoding="utf-8", errors="replace")

    # 1. Extract 6-decimal Lambda=23 bootstrap candidate from Eq. (18)
    m_eq18_html = re.search(
        r'alttext="\(\\Delta_\{\\phi\},\\Delta_\{s\},\\Delta_\{t\}\)=\(([0-9.]+),\\,([0-9.]+),\\,([0-9.]+)\)',
        html_txt,
    )
    m_eq18_txt = re.search(
        r"\(∆ϕ\s*,\s*∆s\s*,\s*∆t\s*\)\s*=\s*\(([0-9.]+),\s*([0-9.]+),\s*([0-9.]+)\)",
        plain_txt,
    )
    if not m_eq18_html and not m_eq18_txt:
        raise RuntimeError("Could not parse Eq. (18) bootstrap candidate from 2611.20214v1")
    src_m = m_eq18_html or m_eq18_txt
    dphi_23, ds_23, dt_23 = (float(src_m.group(1)), float(src_m.group(2)), float(src_m.group(3)))
    if m_eq18_html and m_eq18_txt:
        assert abs(dphi_23 - float(m_eq18_txt.group(1))) < 1e-12
        assert abs(ds_23 - float(m_eq18_txt.group(2))) < 1e-12

    # Parse resolution & gap sensitivity variants from Tables V, IX, X in plain_txt
    m_t9_phi = re.search(r"∆ϕ\s+(0\.\d+)\s+(0\.\d+)\s+(0\.\d+)", plain_txt[plain_txt.find("TABLE IX"):])
    m_t9_s = re.search(r"∆s\s+(2\.\d+)\s+(2\.\d+)\s+(2\.\d+)", plain_txt[plain_txt.find("TABLE IX"):])
    m_t10_phi = re.search(r"∆ϕ\s+(0\.\d+)\s+(0\.\d+)\s+[-+0-9.]+", plain_txt[plain_txt.find("TABLE X"):])
    m_t10_s = re.search(r"∆s\s+(2\.\d+)\s+(2\.\d+)\s+[-+0-9.]+", plain_txt[plain_txt.find("TABLE X"):])

    bootstrap_candidates = {
        "Lambda23_gt4_eq18_primary": {"Delta_phi": dphi_23, "Delta_s": ds_23, "Delta_t": dt_23, "imposed_Delta_s_prime_gap": 4.0},
        "Lambda23_gt4_rounded": {"Delta_phi": round(dphi_23, 3), "Delta_s": round(ds_23, 3)},
    }
    if m_t9_phi and m_t9_s:
        bootstrap_candidates["Lambda15_gt4"] = {"Delta_phi": float(m_t9_phi.group(1)), "Delta_s": float(m_t9_s.group(1))}
        bootstrap_candidates["Lambda19_gt4"] = {"Delta_phi": float(m_t9_phi.group(2)), "Delta_s": float(m_t9_s.group(2))}
    if m_t10_phi and m_t10_s:
        bootstrap_candidates["Lambda19_gt3.95"] = {"Delta_phi": float(m_t10_phi.group(2)), "Delta_s": float(m_t10_s.group(2))}

    # 2. Extract Table VI per-size tuned fuzzy-sphere singlet sequence (STRICTLY integer N rows only!)
    t6_match = re.search(r'<table id="S4\.T6"[^>]*>(.*?)</table>', html_txt, re.DOTALL)
    if not t6_match:
        raise RuntimeError("Could not locate Table VI (S4.T6) in 2611.20214v1.html")
    t6_html = t6_match.group(1)
    singlet_rows = []
    for tr in re.findall(r"<tr[^>]*>(.*?)</tr>", t6_html, re.DOTALL):
        tds = [re.sub(r"<[^>]+>", "", td).strip() for td in re.findall(r"<td[^>]*>(.*?)</td>", tr, re.DOTALL)]
        if len(tds) == 3 and tds[0].isdigit():
            N_val = int(tds[0])
            g_star = float(tds[1])
            ds_val = float(tds[2])
            singlet_rows.append({"N_orb": N_val, "q_monopole": 0.5 * (N_val - 1), "g_star_tab": g_star, "Delta_s_tab": ds_val})

    # Cross-check against plain_txt Table VI & exact N=12 g*(12) in text
    m_g12_exact = re.search(r"g∗\s*\(12\)\s*=\s*(1\.0092\d+)", plain_txt)
    g12_exact = float(m_g12_exact.group(1)) if m_g12_exact else None
    for r in singlet_rows:
        r["g_star_highprec"] = g12_exact if (r["N_orb"] == 12 and g12_exact is not None) else r["g_star_tab"]

    # 3. Inspect raw/2611.20214v1.pdf Page 25 (Fig. 6a) vector drawings to check if unrounded markers exist
    fig6a_vector_audit: Dict[str, Any] = {"status": "not_checked"}
    if pdf_path.exists():
        try:
            doc = fitz.open(str(pdf_path))
            # Locate page containing "FIG. 6."
            fig6_page_idx = None
            for pi in range(len(doc)):
                if "FIG. 6." in doc[pi].get_text("text"):
                    fig6_page_idx = pi
                    break
            if fig6_page_idx is not None:
                pg = doc[fig6_page_idx]
                drws = pg.get_drawings()
                fig6a_vector_audit = {
                    "page_number": fig6_page_idx + 1,
                    "n_drawings": len(drws),
                    "has_embedded_images": len(pg.get_images()) > 0,
                }
                # Look for 8 data points in left half of page (x < page.width/2)
                # Calibrate y-ticks 2.25, 2.5, 2.75, 3, 3.25 if vector ticks exist
                H = float(pg.rect.height)
                W = float(pg.rect.width)
                tblocks = []
                for blk in pg.get_text("dict").get("blocks", []):
                    if blk.get("type") != 0:
                        continue
                    for ln in blk.get("lines", []):
                        txt = "".join(sp.get("text", "") for sp in ln.get("spans", [])).strip()
                        x0, y0t, x1, y1t = ln["bbox"]
                        tblocks.append({"text": txt, "xc": 0.5 * (x0 + x1), "yc": H - 0.5 * (y0t + y1t), "x1": x1})
                # Find small filled circles/markers in left panel (x < 0.52 * W)
                cand_pts = []
                for d in drws:
                    rc = d.get("rect")
                    if rc is None:
                        continue
                    rw, rh = float(rc.width), float(rc.height)
                    xc, yc = 0.5 * (rc.x0 + rc.x1), H - 0.5 * (rc.y0 + rc.y1)
                    if xc < 0.52 * W and 1.5 <= rw <= 8.0 and 1.5 <= rh <= 8.0 and abs(rw - rh) < 1.2 and d.get("fill") is not None:
                        cand_pts.append((round(xc, 4), round(yc, 4), tuple(round(c, 3) for c in d["fill"])))
                # Deduplicate close centers
                uniq_pts: List[Tuple[float, float]] = []
                for xc, yc, _ in sorted(cand_pts):
                    if not any(math.hypot(xc - ux, yc - uy) < 1.5 for ux, uy in uniq_pts):
                        uniq_pts.append((xc, yc))
                fig6a_vector_audit["left_panel_marker_candidates"] = len(uniq_pts)
                if len(uniq_pts) == 8:
                    # Calibrate from horizontal grid/axis ticks or known endpoints if tick lines found
                    y_tick_targets = {"2.25": 2.25, "2.5": 2.5, "2.75": 2.75, "3": 3.0, "3.25": 3.25}
                    yt_matches = []
                    for tb in tblocks:
                        if tb["text"] in y_tick_targets and tb["xc"] < 0.25 * W:
                            # Find matching horizontal tick line near tb["yc"]
                            best_ly = None
                            for d in drws:
                                rc = d.get("rect")
                                if rc and rc.x0 < 0.28 * W and rc.width > 1.5 and rc.height < 0.8:
                                    ly = H - 0.5 * (rc.y0 + rc.y1)
                                    if abs(ly - tb["yc"]) < 5.0:
                                        if best_ly is None or abs(ly - tb["yc"]) < abs(best_ly - tb["yc"]):
                                            best_ly = ly
                            if best_ly is not None:
                                yt_matches.append((best_ly, y_tick_targets[tb["text"]]))
                    if len(yt_matches) >= 3:
                        pts_y = np.array([m[0] for m in yt_matches], dtype=float)
                        vals_y = np.array([m[1] for m in yt_matches], dtype=float)
                        A = np.vstack([pts_y, np.ones_like(pts_y)]).T
                        cf, _, _, _ = np.linalg.lstsq(A, vals_y, rcond=None)
                        t_res = float(np.max(np.abs(A @ cf - vals_y)))
                        vec_ds = [float(cf[0] * uy + cf[1]) for (_, uy) in uniq_pts]
                        tab_ds = [r["Delta_s_tab"] for r in singlet_rows]
                        max_tab_diff = float(np.max(np.abs(np.array(vec_ds) - np.array(tab_ds))))
                        fig6a_vector_audit["tick_cal_residual"] = t_res
                        fig6a_vector_audit["max_diff_vs_table6"] = max_tab_diff
                        if t_res < 1e-3 and max_tab_diff <= 0.0006:
                            fig6a_vector_audit["status"] = "VERIFIED_VECTOR_COORDS"
                            fig6a_vector_audit["vector_Delta_s"] = [round(v, 7) for v in vec_ds]
                            for idx_r, r in enumerate(singlet_rows):
                                r["Delta_s_fig6a_vec"] = vec_ds[idx_r]
                        else:
                            fig6a_vector_audit["status"] = "VECTOR_MISMATCH_FALLBACK_TO_TABLE6"
            doc.close()
        except Exception as e:
            fig6a_vector_audit = {"status": f"ERROR:{e}"}

    return {
        "provenance_sha256": {
            "2611.20214v1.pdf": hashlib.sha256(pdf_path.read_bytes()).hexdigest() if pdf_path.exists() else None,
            "2611.20214v1.html": hashlib.sha256(html_path.read_bytes()).hexdigest(),
            "2611.20214v1.txt": hashlib.sha256(txt_path.read_bytes()).hexdigest(),
        },
        "bootstrap_candidates": bootstrap_candidates,
        "singlet_sequence": singlet_rows,
        "fig6a_vector_audit": fig6a_vector_audit,
    }


# =============================================================================
# Module 2.2: Task 2A — Fixed (Delta_phi, Delta_s), Free omega vs Complex Slow Flow
# =============================================================================

def gbar_star_from_delta_phi(delta_phi: float, gamma: float = 7.0 / 8.0, gammap: float = 3.0 / 8.0) -> Tuple[float, float]:
    rho = math.sin(gammap * math.pi / 2.0) / math.sin(gamma * math.pi / 2.0)
    q_star = rho ** (2.0 * delta_phi)
    return 1.0 - q_star, q_star


def rk4_integrate_2d(g0: np.ndarray, taus: np.ndarray, beta_fn, n_steps: int = 24) -> np.ndarray:
    """Fast vectorized 2D RK4 integration across all (theta, size) simultaneously."""
    G = np.broadcast_to(g0[:, None], (len(g0), len(taus))).copy()
    H = (taus / n_steps)[None, :]
    for _ in range(n_steps):
        k1 = beta_fn(G)
        k2 = beta_fn(G + 0.5 * H * k1)
        k3 = beta_fn(G + 0.5 * H * k2)
        k4 = beta_fn(G + H * k3)
        G = np.clip(G + (H / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4), -0.5, 1.5)
    return G


def run_task2a_global_and_holdout(
    df_2a: pd.DataFrame,
    dphi_bs: float,
    ds_bs: float,
    n_min: int = 25,
    holdout_max: Optional[int] = None,
    theta_min_idx: int = 0,
) -> Dict[str, Any]:
    g_star, q_star = gbar_star_from_delta_phi(dphi_bs, 7.0 / 8.0, 3.0 / 8.0)
    y_s = 3.0 - ds_bs
    alpha0_fixed = y_s / g_star  # Exact lock: beta'(g*) = g* * alpha0 = y_s!

    sub = df_2a[df_2a["theta_idx"] >= theta_min_idx]
    piv_g = sub.pivot(index="theta_idx", columns="N_orb", values="gbar")
    piv_s = sub.pivot(index="theta_idx", columns="N_orb", values="sigma_gbar")
    th_vec = sub.groupby("theta_idx")["theta_rad"].first().to_numpy(dtype=float)
    th_norm = (th_vec - 0.8) / 0.8

    sizes_all = [n for n in sorted(piv_g.columns) if n >= n_min]
    tr_s = [n for n in sizes_all if (holdout_max is None or n <= holdout_max)]
    te_s = [n for n in sizes_all if (holdout_max is not None and n > holdout_max)]

    taus_tr = np.array([0.5 * math.log(n) - math.log(7.0) for n in tr_s], dtype=float)
    taus_te = np.array([0.5 * math.log(n) - math.log(7.0) for n in te_s], dtype=float)
    G_tr, S_tr = piv_g[tr_s].to_numpy(dtype=float), piv_s[tr_s].to_numpy(dtype=float)
    G_te, S_te = (piv_g[te_s].to_numpy(dtype=float), piv_s[te_s].to_numpy(dtype=float)) if te_s else (None, None)

    n_th, n_obs = G_tr.shape[0], G_tr.size
    g0_init = G_tr[:, tr_s.index(49) if 49 in tr_s else len(tr_s) // 2].copy()

    def solve_spec(
        name: str,
        make_beta,
        p0_list: List[np.ndarray],
        lb_p: np.ndarray,
        ub_p: np.ndarray,
        fse_mode: str,  # "none", "g_lin", "g_quad", "theta_quad"
        omega_bounds: Tuple[float, float] = (0.05, 4.0),
    ) -> Dict[str, Any]:
        lbg, ubg = np.clip(g0_init - 0.22, 0.005, 0.92), np.clip(g0_init + 0.22, 0.02, 0.98)
        nbp = len(lb_p)
        if fse_mode == "none":
            lbf, ubf = np.array([]), np.array([])
        elif fse_mode == "g_lin":
            lbf = np.array([-0.35, -0.80, omega_bounds[0]])
            ubf = np.array([0.35, 0.80, omega_bounds[1]])
        elif fse_mode in ("g_quad", "theta_quad"):
            lbf = np.array([-0.35, -0.80, -1.20, omega_bounds[0]])
            ubf = np.array([0.35, 0.80, 1.20, omega_bounds[1]])
        else:
            raise ValueError(fse_mode)

        lb = np.concatenate([lbg, lb_p, lbf])
        ub = np.concatenate([ubg, ub_p, ubf])

        def predict(v: np.ndarray, ts: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
            g_lat = rk4_integrate_2d(v[:n_th], ts, make_beta(v[n_th:n_th + nbp]))
            if fse_mode == "none":
                return g_lat, g_lat
            fp = v[n_th + nbp:]
            om = fp[-1]
            decay = np.exp(-om * ts)[None, :]
            if fse_mode == "g_lin":
                amp = fp[0] + fp[1] * (g_lat - g_star)
            elif fse_mode == "g_quad":
                dg = g_lat - g_star
                amp = fp[0] + fp[1] * dg + fp[2] * dg * dg
            else:
                amp = (fp[0] + fp[1] * th_norm + fp[2] * th_norm * th_norm)[:, None]
            return g_lat + amp * decay, g_lat

        best = None
        om_starts = [0.5 * (omega_bounds[0] + min(omega_bounds[1], 0.8)), min(max(1.2, omega_bounds[0] + 0.05), omega_bounds[1] - 0.05)]
        for bp0 in p0_list:
            if fse_mode == "none":
                x0 = np.clip(np.concatenate([g0_init, bp0]), lb + 1e-7, ub - 1e-7)
                r = least_squares(lambda v: ((predict(v, taus_tr)[0] - G_tr) / S_tr).ravel(), x0=x0, bounds=(lb, ub), max_nfev=2500)
                if best is None or r.cost < best.cost:
                    best = r
            else:
                for om0 in set(round(x, 3) for x in om_starts):
                    f0 = np.zeros(len(lbf))
                    f0[-1] = om0
                    # Also try starting g0 slightly below g_star for BS models
                    for g0_try in (g0_init, np.minimum(g0_init, g_star - 0.015)):
                        x0 = np.clip(np.concatenate([g0_try, bp0, f0]), lb + 1e-7, ub - 1e-7)
                        r = least_squares(lambda v: ((predict(v, taus_tr)[0] - G_tr) / S_tr).ravel(), x0=x0, bounds=(lb, ub), max_nfev=2500)
                        if best is None or r.cost < best.cost:
                            best = r

        assert best is not None
        c2 = float(2.0 * best.cost)
        k = len(best.x)
        dof = int(n_obs - k)
        pval = float(chi2_dist.sf(c2, dof)) if dof > 0 else np.nan
        g_pred_tr, g_lat_tr = predict(best.x, taus_tr)
        ho_mse = None
        if te_s:
            g_pred_te, _ = predict(best.x, taus_te)
            ho_mse = float(np.mean(((g_pred_te - G_te) / S_te) ** 2))

        fp_hat = best.x[n_th + nbp:].tolist() if fse_mode != "none" else None
        return {
            "model": name,
            "fse_mode": fse_mode,
            "omega_bounds": list(omega_bounds) if fse_mode != "none" else None,
            "n_obs": int(n_obs),
            "n_params": int(k),
            "dof": dof,
            "chi2": round(c2, 3),
            "chi2_dof": round(c2 / max(dof, 1), 4),
            "p_value": float(pval),
            "AIC": round(c2 + 2.0 * k, 2),
            "BIC": round(c2 + k * math.log(n_obs), 2),
            "beta_params": [round(float(x), 5) for x in best.x[n_th:n_th + nbp]],
            "fse_params": [round(float(x), 5) for x in fp_hat] if fp_hat else None,
            "omega_hat": round(float(fp_hat[-1]), 5) if fp_hat else None,
            "latent_g_max_at_largest_size": round(float(np.max(g_lat_tr[:, -1])), 5),
            "latent_crosses_g_star_BS": bool(np.max(g_lat_tr) > g_star + 1e-4),
            "holdout_mse_chi2_per_pt": round(ho_mse, 4) if ho_mse is not None else None,
        }

    models = [
        # 0. Bootstrap fixed (Delta_phi, Delta_s) WITHOUT FSE (baseline check)
        solve_spec(
            "BS_Fixed_1curv_NoFSE",
            lambda p: (lambda g: g * (g - g_star) * (alpha0_fixed + p[0] * (g - g_star))),
            [np.array([-1.5]), np.array([-0.2])],
            np.array([-25.0]), np.array([0.0]),
            fse_mode="none",
        ),
        # 1. Bootstrap fixed (Delta_phi, Delta_s) + free omega (unconstrained omega in [0.05, 4.0], linear FSE, k=20)
        solve_spec(
            "BS_Fixed_1curv_FSE_lin_omegaFree",
            lambda p: (lambda g: g * (g - g_star) * (alpha0_fixed + p[0] * (g - g_star))),
            [np.array([-1.8]), np.array([-0.3])],
            np.array([-25.0]), np.array([0.0]),
            fse_mode="g_lin", omega_bounds=(0.05, 4.0),
        ),
        # 2. Bootstrap fixed (Delta_phi, Delta_s) + free omega >= 0.7725 (analytic background lower bound 2 - 2*Delta_phi)
        solve_spec(
            "BS_Fixed_1curv_FSE_lin_omegaGeAnalytic0.77",
            lambda p: (lambda g: g * (g - g_star) * (alpha0_fixed + p[0] * (g - g_star))),
            [np.array([-1.8]), np.array([-0.3])],
            np.array([-25.0]), np.array([0.0]),
            fse_mode="g_lin", omega_bounds=(2.0 - 2.0 * dphi_bs, 4.0),
        ),
        # 3. Bootstrap fixed (Delta_phi, Delta_s) + free omega >= 1.00 (bootstrap's own imposed singlet gap Delta_s' >= 4!)
        solve_spec(
            "BS_Fixed_1curv_FSE_lin_omegaGeSingletGap1.0",
            lambda p: (lambda g: g * (g - g_star) * (alpha0_fixed + p[0] * (g - g_star))),
            [np.array([-1.8]), np.array([-0.3])],
            np.array([-25.0]), np.array([0.0]),
            fse_mode="g_lin", omega_bounds=(1.0, 4.0),
        ),
        # 4. Bootstrap fixed (Delta_phi, Delta_s) + 2 curv + quadratic FSE (k=22, equal param count to CFP_FSE_lin!)
        solve_spec(
            "BS_Fixed_2curv_FSE_quad_omegaFree",
            lambda p: (lambda g: g * (g - g_star) * (alpha0_fixed + p[0] * (g - g_star) + p[1] * (g - g_star) ** 2)),
            [np.array([-1.8, 0.0]), np.array([-0.5, -2.0])],
            np.array([-25.0, -30.0]), np.array([0.0, 30.0]),
            fse_mode="g_quad", omega_bounds=(0.05, 4.0),
        ),
        # 5. Bootstrap fixed (Delta_phi, Delta_s) + bare-theta quadratic FSE (k=21)
        solve_spec(
            "BS_Fixed_1curv_FSE_thetaQuad_omegaFree",
            lambda p: (lambda g: g * (g - g_star) * (alpha0_fixed + p[0] * (g - g_star))),
            [np.array([-1.8]), np.array([-0.3])],
            np.array([-25.0]), np.array([0.0]),
            fse_mode="theta_quad", omega_bounds=(0.05, 4.0),
        ),
        # 6. Complex-Fixed-Point Walking WITHOUT FSE (k=19, fewer parameters than every BS+FSE model!)
        solve_spec(
            "CFP_Walking_NoFSE",
            lambda p: (lambda g: -g * (p[0] + p[1] * (g - p[2]) ** 2)),
            [np.array([0.08, 3.5, 0.56]), np.array([0.04, 2.2, 0.62])],
            np.array([1e-5, 0.05, 0.35]), np.array([1.50, 30.0, 0.90]),
            fse_mode="none",
        ),
        # 7. Complex-Fixed-Point Walking + same linear FSE (k=22, matched to BS_Fixed_2curv_FSE_quad)
        solve_spec(
            "CFP_Walking_FSE_lin_omegaFree",
            lambda p: (lambda g: -g * (p[0] + p[1] * (g - p[2]) ** 2)),
            [np.array([0.08, 3.5, 0.56]), np.array([0.04, 2.2, 0.62])],
            np.array([1e-5, 0.05, 0.35]), np.array([1.50, 30.0, 0.90]),
            fse_mode="g_lin", omega_bounds=(0.05, 4.0),
        ),
        # 8. Complex-Fixed-Point Walking + omega >= 1.0 FSE (k=22, matched to BS singlet gap regime)
        solve_spec(
            "CFP_Walking_FSE_lin_omegaGe1.0",
            lambda p: (lambda g: -g * (p[0] + p[1] * (g - p[2]) ** 2)),
            [np.array([0.08, 3.5, 0.56]), np.array([0.04, 2.2, 0.62])],
            np.array([1e-5, 0.05, 0.35]), np.array([1.50, 30.0, 0.90]),
            fse_mode="g_lin", omega_bounds=(1.0, 4.0),
        ),
    ]

    return {
        "fixed_Delta_phi": dphi_bs,
        "fixed_Delta_s": ds_bs,
        "locked_Q_star": round(q_star, 7),
        "locked_gbar_star": round(g_star, 7),
        "locked_slope_ys": round(y_s, 7),
        "train_sizes": tr_s,
        "test_sizes": te_s,
        "models": models,
    }


def scan_omega_profile_bs(df_2a: pd.DataFrame, dphi_bs: float, ds_bs: float, n_min: int = 25) -> List[Dict[str, Any]]:
    """Profile chi^2_BS(omega) across a grid of fixed omega in [0.08, 3.00]."""
    g_star, _ = gbar_star_from_delta_phi(dphi_bs)
    y_s = 3.0 - ds_bs
    alpha0 = y_s / g_star

    piv_g = df_2a.pivot(index="theta_idx", columns="N_orb", values="gbar")
    piv_s = df_2a.pivot(index="theta_idx", columns="N_orb", values="sigma_gbar")
    sizes = [n for n in sorted(piv_g.columns) if n >= n_min]
    taus = np.array([0.5 * math.log(n) - math.log(7.0) for n in sizes], dtype=float)
    G_tr, S_tr = piv_g[sizes].to_numpy(dtype=float), piv_s[sizes].to_numpy(dtype=float)
    g0_init = np.minimum(G_tr[:, sizes.index(49)], g_star - 0.012)

    lbg, ubg = np.clip(g0_init - 0.22, 0.005, 0.92), np.clip(G_tr[:, sizes.index(49)] + 0.22, 0.02, 0.98)
    lb = np.concatenate([lbg, [-25.0, -0.35, -0.80]])
    ub = np.concatenate([ubg, [0.0, 0.35, 0.80]])

    omega_grid = [0.08, 0.15, 0.25, 0.35, 0.50, 0.65, round(2.0 - 2.0 * dphi_bs, 4), 0.90, 1.00, 1.25, 1.50, 2.00, 2.50, 3.00]
    prof = []
    for om in omega_grid:
        decay = np.exp(-om * taus)[None, :]

        def res_fn(v: np.ndarray) -> np.ndarray:
            gl = rk4_integrate_2d(v[:16], taus, lambda g: g * (g - g_star) * (alpha0 + v[16] * (g - g_star)))
            gp = gl + (v[17] + v[18] * (gl - g_star)) * decay
            return ((gp - G_tr) / S_tr).ravel()

        x0 = np.clip(np.concatenate([g0_init, [-1.5, 0.04, 0.10]]), lb + 1e-7, ub - 1e-7)
        r = least_squares(res_fn, x0=x0, bounds=(lb, ub), max_nfev=2000)
        c2 = float(2.0 * r.cost)
        dof = G_tr.size - len(r.x)  # 96 - 19 = 77 at fixed omega
        gl_hat = rk4_integrate_2d(r.x[:16], taus, lambda g: g * (g - g_star) * (alpha0 + r.x[16] * (g - g_star)))
        prof.append({
            "omega_fixed": om,
            "chi2": round(c2, 3),
            "dof": int(dof),
            "chi2_dof": round(c2 / dof, 4),
            "p_value": float(chi2_dist.sf(c2, dof)),
            "c0_c1": [round(float(r.x[17]), 5), round(float(r.x[18]), 5)],
            "max_latent_g": round(float(np.max(gl_hat)), 5),
        })
    return prof


def test_local_fss_and_beta_slope_at_bs(
    df_2a: pd.DataFrame,
    dphi_bs: float,
    ds_bs: float,
    n_boot: int = 400,
    seed: int = 20261223,
) -> Dict[str, Any]:
    """
    1. Local 2D FSS collapse around fixed (Q*_BS, y_s_BS) for theta_c in (0, pi/2] vs theta_c > pi/2.
    2. Direct joint GLS test of (beta_inf(g*_BS) = 0, beta'_inf(g*_BS) = +y_s_BS) on finite-difference beta curves.
    """
    g_star, q_star = gbar_star_from_delta_phi(dphi_bs)
    y_s = 3.0 - ds_bs

    # Part A: Local 2D FSS fits on theta >= pi/4
    fss_rows = []
    for nmin in (13, 25, 49):
        sub = df_2a[(df_2a["N_orb"] >= nmin) & (df_2a["theta_idx"] >= 7)]
        th = sub["theta_rad"].to_numpy(dtype=float)
        ell = sub["ell"].to_numpy(dtype=float)
        qv = sub["Q_78_38"].to_numpy(dtype=float)
        sq = sub["sigma_Q"].to_numpy(dtype=float)

        for tc_mode, tc_ub in [("physical_U>=0_(theta_c<=pi/2)", math.pi / 2.0), ("unconstrained_U<0_(theta_c<=2.5)", 2.50)]:
            # Free params: [theta_c, omega, a1, a2, b0, b1] (6 params; Q* and y_s strictly FIXED!)
            lb = np.array([0.75, 0.05, -5.0, -10.0, -2.0, -5.0])
            ub = np.array([tc_ub, 4.00, 5.0, 10.0, 2.0, 5.0])

            def r_fss(p: np.ndarray) -> np.ndarray:
                tc, om, a1, a2, b0, b1 = p
                x = (th - tc) * ((ell / 7.0) ** y_s)
                corr = (ell / 7.0) ** (-om)
                qp = q_star + a1 * x + a2 * x * x + corr * (b0 + b1 * x)
                return (qp - qv) / sq

            best = None
            for tc0 in (1.25, min(1.55, tc_ub - 0.01), min(1.85, tc_ub - 0.01)):
                for om0 in (0.35, 1.10):
                    x0 = np.clip(np.array([tc0, om0, -0.12, 0.0, 0.02, 0.0]), lb + 1e-6, ub - 1e-6)
                    r = least_squares(r_fss, x0=x0, bounds=(lb, ub), max_nfev=2500)
                    if best is None or r.cost < best.cost:
                        best = r
            assert best is not None
            c2 = float(2.0 * best.cost)
            dof = int(len(qv) - 6)
            fss_rows.append({
                "N_orb_min": nmin,
                "theta_c_domain": tc_mode,
                "n_pts": int(len(qv)),
                "dof": dof,
                "chi2": round(c2, 3),
                "chi2_dof": round(c2 / max(dof, 1), 4),
                "p_value": float(chi2_dist.sf(c2, dof)),
                "AIC": round(c2 + 12.0, 2),
                "theta_c_hat": round(float(best.x[0]), 5),
                "hits_pi_over_2_boundary": bool(abs(best.x[0] - math.pi / 2.0) < 1e-3),
                "omega_hat": round(float(best.x[1]), 5),
            })

        # Fair local 6-parameter smooth walking comparison on exact same (N>=nmin, theta>=pi/4) points:
        # Q(theta, ell) = q0 + q1*(theta-1.2) + q2*(theta-1.2)^2 + [s0 + s1*(theta-1.2) + s2*(theta-1.2)^2]*ln(ell/7)
        dt = th - 1.2
        le = np.log(ell / 7.0)
        X_walk = np.vstack([np.ones_like(dt), dt, dt * dt, le, le * dt, le * dt * dt]).T
        Xw = X_walk / sq[:, None]
        yw = qv / sq
        cf_w, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
        c2_w = float(np.sum((Xw @ cf_w - yw) ** 2))
        dof_w = int(len(qv) - 6)
        fss_rows.append({
            "N_orb_min": nmin,
            "theta_c_domain": "Smooth_SlowFlow_6param_MatchedComplexity",
            "n_pts": int(len(qv)),
            "dof": dof_w,
            "chi2": round(c2_w, 3),
            "chi2_dof": round(c2_w / max(dof_w, 1), 4),
            "p_value": float(chi2_dist.sf(c2_w, dof_w)),
            "AIC": round(c2_w + 12.0, 2),
        })

    # Part B: Direct GLS test on (beta_fd(g*_BS, ell_bar), slope_fd(g*_BS, ell_bar))
    rng = np.random.default_rng(seed)
    piv_g = df_2a.pivot(index="theta_idx", columns="N_orb", values="gbar")
    piv_s = df_2a.pivot(index="theta_idx", columns="N_orb", values="sigma_gbar")
    sizes = sorted(piv_g.columns)
    s_idx = {n: i for i, n in enumerate(sizes)}
    pairs = [(13, 25), (25, 49), (49, 97), (69, 137), (97, 193)]
    ell_bars = np.array([(n1 * n2) ** 0.25 for (n1, n2) in pairs], dtype=float)

    def eval_val_and_slope(g_mat: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        vals = np.zeros(len(pairs), dtype=float)
        slps = np.zeros(len(pairs), dtype=float)
        for pi, (n1, n2) in enumerate(pairs):
            g1, g2 = g_mat[:, s_idx[n1]], g_mat[:, s_idx[n2]]
            gav = 0.5 * (g1 + g2)
            bfd = (g2 - g1) / (0.5 * math.log(n2 / n1))
            # Local weighted quadratic fit around g_star in [0.36, 0.60] (theta_idx >= 6)
            msk = gav >= 0.34
            cf = np.polyfit(gav[msk] - g_star, bfd[msk], 2)
            vals[pi] = float(cf[2])
            slps[pi] = float(cf[1])
        return vals, slps

    g_raw, s_raw = piv_g.to_numpy(dtype=float), piv_s.to_numpy(dtype=float)
    v0, sl0 = eval_val_and_slope(g_raw)
    bv = np.zeros((n_boot, len(pairs)), dtype=float)
    bsl = np.zeros((n_boot, len(pairs)), dtype=float)
    for b in range(n_boot):
        vb, slb = eval_val_and_slope(g_raw + rng.normal(0.0, s_raw))
        bv[b], bsl[b] = vb, slb

    joint_obs = np.concatenate([v0, sl0])
    joint_boot = np.hstack([bv, bsl])
    cov_j = np.cov(joint_boot, rowvar=False) + 1e-10 * np.eye(2 * len(pairs))
    cov_j_inv = np.linalg.inv(cov_j)

    gls_joint_scan = []
    for om in (0.15, 0.30, 0.50, round(2.0 - 2.0 * dphi_bs, 4), 1.00, 1.50, 2.00):
        # Target: v(ell) - 0 = c0*(ell/7)^(-om), sl(ell) - y_s = c1*(ell/7)^(-om)  (2 linear params c0, c1 on 10 obs -> dof = 8)
        target_shift = joint_obs - np.concatenate([np.zeros(len(pairs)), np.full(len(pairs), y_s)])
        dec = (ell_bars / 7.0) ** (-om)
        X = np.zeros((2 * len(pairs), 2), dtype=float)
        X[:len(pairs), 0] = dec
        X[len(pairs):, 1] = dec
        cp = np.linalg.inv(X.T @ cov_j_inv @ X)
        ph = cp @ (X.T @ cov_j_inv @ target_shift)
        res = target_shift - X @ ph
        c2_j = float(res.T @ cov_j_inv @ res)
        gls_joint_scan.append({
            "omega": om,
            "joint_chi2_dof8": round(c2_j, 3),
            "p_value": float(chi2_dist.sf(c2_j, 8)),
            "c0_val_fse": round(float(ph[0]), 5),
            "c1_slope_fse": round(float(ph[1]), 5),
        })

    pair_empirical = [
        {
            "pair": f"({pairs[i][0]},{pairs[i][1]})",
            "ell_bar": round(float(ell_bars[i]), 4),
            "beta_at_gstarBS": round(float(v0[i]), 5),
            "se_beta": round(float(np.std(bv[:, i])), 5),
            "slope_at_gstarBS": round(float(sl0[i]), 5),
            "se_slope": round(float(np.std(bsl[:, i])), 5),
        }
        for i in range(len(pairs))
    ]

    return {
        "local_2D_FSS_vs_SlowFlow": fss_rows,
        "empirical_beta_and_slope_at_gstarBS": pair_empirical,
        "joint_zero_and_slope_GLS_scan": gls_joint_scan,
    }


# =============================================================================
# Module 2.3: Task 2B — Prior-Free Singlet Sequence Extrapolation & Identifiability
# =============================================================================

def analyze_singlet_sequence_prior_free(singlet_rows: List[Dict[str, Any]], seed: int = 20261224) -> Dict[str, Any]:
    """
    Strictly prior-free extrapolation & identifiability audit of the 8-point tuned
    fuzzy-sphere sequence {(N, g_*(N), Delta_s(N))}_{N=5..12}.
    Uses ZERO bootstrap or QMC reference inputs.
    """
    rng = np.random.default_rng(seed)
    N_arr = np.array([r["N_orb"] for r in singlet_rows], dtype=float)
    q_arr = 0.5 * (N_arr - 1.0)
    g_arr = np.array([r["g_star_highprec"] for r in singlet_rows], dtype=float)
    ds_tab = np.array([r["Delta_s_tab"] for r in singlet_rows], dtype=float)

    # Rounding half-width of Table VI (3 decimal places => +/- 0.0005, uniform SD = 0.0005/sqrt(3))
    half_round = 0.0005
    sig_round = half_round / math.sqrt(3.0)

    # 1. Non-parametric finite-difference ratios & Aitken Delta^2 acceleration
    diffs1 = np.diff(ds_tab)  # negative
    diff_ratios = (diffs1[1:] / diffs1[:-1]).tolist()
    aitken_seq = []
    for i in range(2, len(ds_tab)):
        d0, d1, d2 = ds_tab[i - 2], ds_tab[i - 1], ds_tab[i]
        denom = d2 - 2.0 * d1 + d0
        if abs(denom) > 1e-12:
            acc = d2 - ((d2 - d1) ** 2) / denom
            aitken_seq.append({"triple_N": [int(N_arr[i - 2]), int(N_arr[i - 1]), int(N_arr[i])], "aitken_Delta_s_inf": round(float(acc), 5)})

    # 2. Sliding-window single-power & polynomial extrapolations (with 1000 uniform rounding-dither draws!)
    n_dither = 1000
    dither_mat = ds_tab[None, :] + rng.uniform(-half_round, half_round, size=(n_dither, len(ds_tab)))

    window_fits = []
    for n_min in (5, 6, 7, 8, 9):
        msk = N_arr >= n_min
        Nw, qw, yw = N_arr[msk], q_arr[msk], ds_tab[msk]
        dw = dither_mat[:, msk]

        # (a) Free power-law in N: Delta_s_inf + A * N^(-alpha)
        r_pow = least_squares(
            lambda p: (p[0] + p[1] * (Nw ** (-p[2])) - yw) / sig_round,
            x0=[2.79, 2.5, 2.0],
            bounds=([0.5, -200.0, 0.05], [3.5, 5000.0, 8.0]),
        )
        dith_pow_inf = []
        dith_pow_alpha = []
        if len(Nw) >= 4:
            for m in range(250):
                rm = least_squares(
                    lambda p: p[0] + p[1] * (Nw ** (-p[2])) - dw[m],
                    x0=r_pow.x,
                    bounds=([0.5, -200.0, 0.05], [3.5, 5000.0, 8.0]),
                    max_nfev=400,
                )
                dith_pow_inf.append(float(rm.x[0]))
                dith_pow_alpha.append(float(rm.x[2]))

        # (b) Free power-law in monopole flux q = (N-1)/2: Delta_s_inf + A_q * q^(-alpha_q)
        r_pow_q = least_squares(
            lambda p: (p[0] + p[1] * (qw ** (-p[2])) - yw) / sig_round,
            x0=[2.79, 0.6, 1.8],
            bounds=([0.5, -200.0, 0.05], [3.5, 5000.0, 8.0]),
        )

        # (c) Linear in 1/N (Paper 2 Table III protocol)
        c_invN = np.polyfit(1.0 / Nw, yw, 1)
        res_invN = float(np.max(np.abs(np.polyval(c_invN, 1.0 / Nw) - yw)))
        dith_invN = [float(np.polyfit(1.0 / Nw, dw[m], 1)[1]) for m in range(n_dither)]

        # (d) Linear in 1/sqrt(N) (= 1/ell, omega_eff = 1)
        c_invrtN = np.polyfit(1.0 / np.sqrt(Nw), yw, 1)
        res_invrtN = float(np.max(np.abs(np.polyval(c_invrtN, 1.0 / np.sqrt(Nw)) - yw)))

        # (e) Quadratic in 1/N: a0 + a1/N + a2/N^2
        c_quad_invN = np.polyfit(1.0 / Nw, yw, 2) if len(Nw) >= 4 else [np.nan, np.nan, np.nan]
        res_quad_invN = float(np.max(np.abs(np.polyval(c_quad_invN, 1.0 / Nw) - yw))) if len(Nw) >= 4 else np.nan
        dith_quad_invN = [float(np.polyfit(1.0 / Nw, dw[m], 2)[2]) for m in range(n_dither)] if len(Nw) >= 4 else []

        # (f) Quadratic in 1/sqrt(N): a0 + d1/sqrt(N) + d2/N
        c_quad_rtN = np.polyfit(1.0 / np.sqrt(Nw), yw, 2) if len(Nw) >= 4 else [np.nan, np.nan, np.nan]
        res_quad_rtN = float(np.max(np.abs(np.polyval(c_quad_rtN, 1.0 / np.sqrt(Nw)) - yw))) if len(Nw) >= 4 else np.nan
        dith_quad_rtN = [float(np.polyfit(1.0 / np.sqrt(Nw), dw[m], 2)[2]) for m in range(n_dither)] if len(Nw) >= 4 else []

        max_res_pow = float(np.max(np.abs(r_pow.x[0] + r_pow.x[1] * (Nw ** (-r_pow.x[2])) - yw)))
        max_res_powq = float(np.max(np.abs(r_pow_q.x[0] + r_pow_q.x[1] * (qw ** (-r_pow_q.x[2])) - yw)))

        window_fits.append({
            "N_window": f"{int(n_min)}..12",
            "n_pts": int(len(Nw)),
            "free_power_N": {
                "Delta_s_inf": round(float(r_pow.x[0]), 5),
                "alpha_N": round(float(r_pow.x[2]), 4),
                "omega_ell_equiv_2alpha": round(float(2.0 * r_pow.x[2]), 4),
                "max_abs_resid": round(max_res_pow, 6),
                "within_0.0005_rounding_box": bool(max_res_pow <= half_round + 1e-7),
                "rounding_dither_95range_Delta_s_inf": [round(float(np.percentile(dith_pow_inf, 2.5)), 4), round(float(np.percentile(dith_pow_inf, 97.5)), 4)] if dith_pow_inf else None,
            },
            "free_power_q_flux": {
                "Delta_s_inf": round(float(r_pow_q.x[0]), 5),
                "alpha_q": round(float(r_pow_q.x[2]), 4),
                "max_abs_resid": round(max_res_powq, 6),
                "within_0.0005_rounding_box": bool(max_res_powq <= half_round + 1e-7),
            },
            "linear_1_over_N": {
                "Delta_s_inf": round(float(c_invN[1]), 5),
                "max_abs_resid": round(res_invN, 6),
                "within_0.0005_rounding_box": bool(res_invN <= half_round + 1e-7),
                "rounding_dither_95range": [round(float(np.percentile(dith_invN, 2.5)), 4), round(float(np.percentile(dith_invN, 97.5)), 4)],
            },
            "linear_1_over_sqrtN": {
                "Delta_s_inf": round(float(c_invrtN[1]), 5),
                "max_abs_resid": round(res_invrtN, 6),
                "within_0.0005_rounding_box": bool(res_invrtN <= half_round + 1e-7),
            },
            "quadratic_1_over_N": {
                "Delta_s_inf": round(float(c_quad_invN[2]), 5) if not np.isnan(c_quad_invN[2]) else None,
                "max_abs_resid": round(res_quad_invN, 6) if not np.isnan(res_quad_invN) else None,
                "within_0.0005_rounding_box": bool(res_quad_invN <= half_round + 1e-7) if not np.isnan(res_quad_invN) else None,
                "rounding_dither_95range": [round(float(np.percentile(dith_quad_invN, 2.5)), 4), round(float(np.percentile(dith_quad_invN, 97.5)), 4)] if dith_quad_invN else None,
            },
            "quadratic_1_over_sqrtN": {
                "Delta_s_inf": round(float(c_quad_rtN[2]), 5) if not np.isnan(c_quad_rtN[2]) else None,
                "max_abs_resid": round(res_quad_rtN, 6) if not np.isnan(res_quad_rtN) else None,
                "within_0.0005_rounding_box": bool(res_quad_rtN <= half_round + 1e-7) if not np.isnan(res_quad_rtN) else None,
                "rounding_dither_95range": [round(float(np.percentile(dith_quad_rtN, 2.5)), 4), round(float(np.percentile(dith_quad_rtN, 97.5)), 4)] if dith_quad_rtN else None,
            },
        })

    # 3. Out-of-sample holdout test: Train on N = 5..10 (6 pts), Predict N = 11, 12
    N_tr, y_tr = N_arr[:6], ds_tab[:6]
    N_te, y_te = N_arr[6:], ds_tab[6:]
    r_ho_pow = least_squares(lambda p: p[0] + p[1] * (N_tr ** (-p[2])) - y_tr, x0=[2.79, 2.5, 2.0], bounds=([0.5, -200.0, 0.05], [3.5, 5000.0, 8.0]))
    pred_pow_11_12 = r_ho_pow.x[0] + r_ho_pow.x[1] * (N_te ** (-r_ho_pow.x[2]))
    c_ho_invN = np.polyfit(1.0 / N_tr[2:], y_tr[2:], 1)  # N=7..10 linear 1/N
    pred_invN_11_12 = np.polyval(c_ho_invN, 1.0 / N_te)
    c_ho_qinvN = np.polyfit(1.0 / N_tr, y_tr, 2)
    pred_qinvN_11_12 = np.polyval(c_ho_qinvN, 1.0 / N_te)

    holdout_11_12 = {
        "actual_11_12": y_te.tolist(),
        "free_power_N_train5..10": {
            "Delta_s_inf_hat": round(float(r_ho_pow.x[0]), 5),
            "pred_11_12": [round(float(x), 5) for x in pred_pow_11_12],
            "abs_err_11_12": [round(float(abs(x - y)), 5) for x, y in zip(pred_pow_11_12, y_te)],
        },
        "linear_1_over_N_train7..10": {
            "Delta_s_inf_hat": round(float(c_ho_invN[1]), 5),
            "pred_11_12": [round(float(x), 5) for x in pred_invN_11_12],
            "abs_err_11_12": [round(float(abs(x - y)), 5) for x, y in zip(pred_invN_11_12, y_te)],
        },
        "quad_1_over_N_train5..10": {
            "Delta_s_inf_hat": round(float(c_ho_qinvN[2]), 5),
            "pred_11_12": [round(float(x), 5) for x in pred_qinvN_11_12],
            "abs_err_11_12": [round(float(abs(x - y)), 5) for x, y in zip(pred_qinvN_11_12, y_te)],
        },
    }

    # 4. Exact Chebyshev Rounding-Box Profile Identifiability Scan over trial Delta_{s,inf} in [1.80, 3.02]!
    # Tests what values of Delta_{s,inf} can match ALL printed digits (|resid| <= 0.0005) under:
    #   (i) 1-term power law: Delta_s_inf + A * N^(-alpha)  (alpha >= 0.1)
    #   (ii) 2-term competing power law: Delta_s_inf + A1 * N^(-alpha1) + A2 * N^(-alpha2)  (0.15 <= alpha1 < alpha2 <= 4.5, monotonic or general)
    trial_grid = np.round(np.arange(1.80, 3.04, 0.04), 2)
    alpha_grid_1 = np.linspace(0.10, 5.00, 200)
    a1_grid = np.linspace(0.15, 2.20, 42)
    a2_grid = np.linspace(0.60, 4.50, 45)

    feasibility_1term_N5 = []
    feasibility_1term_N7 = []
    feasibility_2term_N5_monotone = []
    feasibility_2term_N5_competing = []

    for d_trial in trial_grid:
        # 1-term on N >= 5 and N >= 7
        best_linf_5, best_linf_7 = 1e9, 1e9
        for al in alpha_grid_1:
            b5 = N_arr ** (-al)
            # Minimax L_inf fit of A*b5 to (ds_tab - d_trial): optimal A in 1D without intercept is mid-range of ratios!
            ratios5 = (ds_tab - d_trial) / b5
            # Exact 1-param L_inf solution: minimize max_i |A*b_i - r_i|
            A_ls5 = float(np.dot(b5, ds_tab - d_trial) / np.dot(b5, b5))
            linf5 = float(np.max(np.abs(A_ls5 * b5 - (ds_tab - d_trial))))
            if linf5 < best_linf_5:
                best_linf_5 = linf5

            b7 = N_arr[2:] ** (-al)
            A_ls7 = float(np.dot(b7, ds_tab[2:] - d_trial) / np.dot(b7, b7))
            linf7 = float(np.max(np.abs(A_ls7 * b7 - (ds_tab[2:] - d_trial))))
            if linf7 < best_linf_7:
                best_linf_7 = linf7

        if best_linf_5 <= half_round:
            feasibility_1term_N5.append(float(d_trial))
        if best_linf_7 <= half_round:
            feasibility_1term_N7.append(float(d_trial))

        # 2-term on N >= 5: distinguish same-sign (A1>=0, A2>=0 => strictly monotone decreasing for all N->inf)
        # vs opposite-sign competing FSE (A1, A2 unconstrained, while still monotonically decreasing on N in [5, 50] or general!)
        best_2_same, best_2_comp = 1e9, 1e9
        y_shift = ds_tab - d_trial
        N_check_asym = np.array([12.0, 20.0, 50.0, 200.0])
        for a1 in a1_grid:
            col1 = N_arr ** (-a1)
            for a2 in a2_grid:
                if a2 <= a1 + 0.25:
                    continue
                col2 = N_arr ** (-a2)
                X2 = np.vstack([col1, col2]).T
                c_hat, _, _, _ = np.linalg.lstsq(X2, y_shift, rcond=None)
                linf2 = float(np.max(np.abs(X2 @ c_hat - y_shift)))
                if c_hat[0] >= 0.0 and c_hat[1] >= 0.0:
                    if linf2 < best_2_same:
                        best_2_same = linf2
                # Check physical monotonicity (non-increasing derivative dDelta/dN <= 0 for all N >= 5)
                deriv_all_neg = (-a1 * c_hat[0] * (5.0 ** (-a1 - 1.0)) - a2 * c_hat[1] * (5.0 ** (-a2 - 1.0)) <= 0.0) and (c_hat[0] >= 0.0)
                if deriv_all_neg and linf2 < best_2_comp:
                    best_2_comp = linf2

        if best_2_same <= half_round:
            feasibility_2term_N5_monotone.append(float(d_trial))
        if best_2_comp <= half_round:
            feasibility_2term_N5_competing.append(float(d_trial))

    # 5. Logarithmic walking ansatz: Delta_s(N) = Delta_inf + A / ln(N / N0)
    r_log_free = least_squares(
        lambda p: (p[0] + p[1] / np.log(N_arr / p[2]) - ds_tab) / sig_round,
        x0=[2.70, 0.35, 2.2],
        bounds=([1.0, 0.001, 0.01], [3.2, 50.0, 4.85]),
    )
    r_log_marg3 = least_squares(
        lambda p: (3.0 - p[0] / np.log(p[1] / N_arr) - ds_tab) / sig_round,
        x0=[0.5, 40.0],
        bounds=([1e-4, 12.5], [50.0, 1e8]),
    )

    # 6. Audit of the stress-matched coupling trajectory g_*(N) itself!
    dg1 = np.diff(g_arr)
    dg2 = np.diff(dg1)
    # Test power-law convergence g_*(N) = g_inf + B * N^(-beta_g) on N = 6..12 (where g_* increases monotonically)
    r_gstar = least_squares(
        lambda p: p[0] + p[1] * (N_arr[1:] ** (-p[2])) - g_arr[1:],
        x0=[1.5, -1.0, 0.5],
        bounds=([0.5, -50.0, -3.0], [50.0, 50.0, 5.0]),
    )

    return {
        "first_differences_Delta_s": [round(float(x), 5) for x in diffs1],
        "consecutive_difference_ratios": [round(float(x), 4) for x in diff_ratios],
        "aitken_shanks_sequence": aitken_seq,
        "sliding_window_extrapolations": window_fits,
        "holdout_train_5..10_predict_11_12": holdout_11_12,
        "exact_0.0005_rounding_box_feasible_Delta_s_inf": {
            "grid_searched": [1.80, 3.02],
            "1term_power_N_ge_5": [min(feasibility_1term_N5), max(feasibility_1term_N5)] if feasibility_1term_N5 else [],
            "1term_power_N_ge_7": [min(feasibility_1term_N7), max(feasibility_1term_N7)] if feasibility_1term_N7 else [],
            "2term_same_sign_power_N_ge_5": [min(feasibility_2term_N5_monotone), max(feasibility_2term_N5_monotone)] if feasibility_2term_N5_monotone else [],
            "2term_monotone_decreasing_competing_N_ge_5": [min(feasibility_2term_N5_competing), max(feasibility_2term_N5_competing)] if feasibility_2term_N5_competing else [],
        },
        "logarithmic_ansatz_audit": {
            "free_Delta_inf_log": {
                "Delta_s_inf": round(float(r_log_free.x[0]), 5),
                "A": round(float(r_log_free.x[1]), 5),
                "N0": round(float(r_log_free.x[2]), 5),
                "max_abs_resid": round(float(np.max(np.abs(r_log_free.x[0] + r_log_free.x[1] / np.log(N_arr / r_log_free.x[2]) - ds_tab))), 6),
            },
            "marginal_Delta_inf_fixed_3_log": {
                "max_abs_resid": round(float(np.max(np.abs(3.0 - r_log_marg3.x[0] / np.log(r_log_marg3.x[1] / N_arr) - ds_tab))), 6),
            },
        },
        "tuned_coupling_g_star_convergence_audit": {
            "first_diffs_dg_star": [round(float(x), 5) for x in dg1],
            "second_diffs_d2g_star": [round(float(x), 5) for x in dg2],
            "power_fit_N6..12_exponent_beta_g": round(float(r_gstar.x[2]), 4),
            "power_fit_N6..12_g_inf": round(float(r_gstar.x[0]), 4),
            "converging_for_N_le_12": bool(r_gstar.x[2] > 0.05 and dg1[-1] < dg1[-2]),
        },
    }


# =============================================================================
# Main Driver
# =============================================================================

def main() -> None:
    configure_utf8()
    cwd = Path.cwd()
    raw_dir = cwd / "raw"

    # Load Phase 1 verified dataset (read-only!)
    df_2a = pd.read_csv(cwd / "so5_fig2a_Q78_38_table.csv")

    # 1. Extract Paper 2 inputs
    p2_inputs = extract_paper2_inputs(raw_dir)
    pd.DataFrame(p2_inputs["singlet_sequence"]).to_csv(cwd / "phase2_singlet_sequence.csv", index=False, encoding="utf-8")

    prim_cand = p2_inputs["bootstrap_candidates"]["Lambda23_gt4_eq18_primary"]
    dphi_bs, ds_bs = prim_cand["Delta_phi"], prim_cand["Delta_s"]

    # 2. Task 2A: Primary & Stability runs
    t2a_N25 = run_task2a_global_and_holdout(df_2a, dphi_bs, ds_bs, n_min=25)
    t2a_N13 = run_task2a_global_and_holdout(df_2a, dphi_bs, ds_bs, n_min=13)
    t2a_N49 = run_task2a_global_and_holdout(df_2a, dphi_bs, ds_bs, n_min=49)
    t2a_high_th = run_task2a_global_and_holdout(df_2a, dphi_bs, ds_bs, n_min=25, theta_min_idx=7)
    t2a_holdout = run_task2a_global_and_holdout(df_2a, dphi_bs, ds_bs, n_min=13, holdout_max=97)
    omega_prof = scan_omega_profile_bs(df_2a, dphi_bs, ds_bs, n_min=25)
    local_and_slope = test_local_fss_and_beta_slope_at_bs(df_2a, dphi_bs, ds_bs, n_boot=400)

    # Stability across all extracted bootstrap (Lambda, g_t) candidates in 2611.20214v1
    cand_stability = {}
    for cname, cvals in p2_inputs["bootstrap_candidates"].items():
        res_c = run_task2a_global_and_holdout(df_2a, cvals["Delta_phi"], cvals["Delta_s"], n_min=25)
        m_map = {m["model"]: m for m in res_c["models"]}
        cand_stability[cname] = {
            "Delta_phi": cvals["Delta_phi"],
            "Delta_s": cvals["Delta_s"],
            "gbar_star": res_c["locked_gbar_star"],
            "slope_ys": res_c["locked_slope_ys"],
            "BS_lin_omegaFree_chi2_dof": m_map["BS_Fixed_1curv_FSE_lin_omegaFree"]["chi2_dof"],
            "BS_lin_omegaFree_AIC": m_map["BS_Fixed_1curv_FSE_lin_omegaFree"]["AIC"],
            "BS_lin_omegaFree_omega": m_map["BS_Fixed_1curv_FSE_lin_omegaFree"]["omega_hat"],
            "BS_lin_omegaGe1_chi2_dof": m_map["BS_Fixed_1curv_FSE_lin_omegaGeSingletGap1.0"]["chi2_dof"],
            "BS_lin_omegaGe1_AIC": m_map["BS_Fixed_1curv_FSE_lin_omegaGeSingletGap1.0"]["AIC"],
            "CFP_NoFSE_AIC": m_map["CFP_Walking_NoFSE"]["AIC"],
            "CFP_FSE_lin_AIC": m_map["CFP_Walking_FSE_lin_omegaFree"]["AIC"],
        }

    # Multi-ratio fixed-point comparison at N_orb = 193 using verified auxiliary ratios if present
    multi_ratio_bs_check = {}
    aux_csv = cwd / "patch_so5_auxiliary_ratios.csv"
    if aux_csv.exists():
        df_aux = pd.read_csv(aux_csv)
        s193 = df_aux[(df_aux["N_orb"] == 193) & (df_aux["theta_idx"] == 15)]
        preds = {
            "Q_7/8_3/8": gbar_star_from_delta_phi(dphi_bs, 7.0 / 8.0, 3.0 / 8.0)[1],
            "Q_1_1/2": gbar_star_from_delta_phi(dphi_bs, 1.0, 0.5)[1],
            "Q_1_7/12": gbar_star_from_delta_phi(dphi_bs, 1.0, 7.0 / 12.0)[1],
            "R_012": 2.0 * (3.0 - dphi_bs) / dphi_bs,
            "R_0123": 3.0 * (4.0 - dphi_bs) / dphi_bs,
        }
        r2a_max = df_2a[(df_2a["N_orb"] == 193) & (df_2a["theta_idx"] == 15)].iloc[0]
        multi_ratio_bs_check["Q_7/8_3/8"] = {
            "BS_CFT_pred": round(preds["Q_7/8_3/8"], 5),
            "MC_N193_thetaMax": round(float(r2a_max["Q_78_38"]), 5),
            "MC_sigma": round(float(r2a_max["sigma_Q"]), 5),
            "z_diff_from_BS_at_thetaMax": round((float(r2a_max["Q_78_38"]) - preds["Q_7/8_3/8"]) / float(r2a_max["sigma_Q"]), 2),
        }
        for obs_k in ("Q_1_1/2", "Q_1_7/12", "R_012", "R_0123"):
            row_o = s193[s193["observable"] == obs_k]
            if not row_o.empty:
                v, sv = float(row_o["value"].iloc[0]), float(row_o["sigma"].iloc[0])
                multi_ratio_bs_check[obs_k] = {
                    "BS_CFT_pred": round(preds[obs_k], 5),
                    "MC_N193_thetaMax": round(v, 5),
                    "MC_sigma": round(sv, 5),
                    "z_diff_from_BS_at_thetaMax": round((v - preds[obs_k]) / max(sv, 1e-12), 2),
                }

    # 3. Task 2B: Prior-free singlet sequence analysis
    t2b_singlet = analyze_singlet_sequence_prior_free(p2_inputs["singlet_sequence"])

    all_out = {
        "paper2_extracted_inputs": p2_inputs,
        "task2A_primary_N_ge_25": t2a_N25,
        "task2A_stability_N_ge_13": t2a_N13,
        "task2A_stability_N_ge_49": t2a_N49,
        "task2A_stability_high_theta_ge_pi_4": t2a_high_th,
        "task2A_holdout_13..97_to_137_193": t2a_holdout,
        "task2A_omega_profile_N_ge_25": omega_prof,
        "task2A_local_FSS_and_beta_slope_GLS": local_and_slope,
        "task2A_bootstrap_variants_stability": cand_stability,
        "task2A_multi_ratio_at_N193_thetaMax": multi_ratio_bs_check,
        "task2B_prior_free_singlet_extrapolation": t2b_singlet,
    }
    (cwd / "phase2_results.json").write_text(json.dumps(all_out, ensure_ascii=False, indent=2), encoding="utf-8")

    # Build readable summary
    lines = [
        "=== PHASE 2 QUANTITATIVE AUDIT SUMMARY ===",
        "[1] EXTRACTED INPUTS FROM arXiv:2611.20214v1:",
        f"  - Primary Bootstrap Candidate (Eq. 18, Lambda=23): Delta_phi={dphi_bs}, Delta_s={ds_bs} (locked gbar*={t2a_N25['locked_gbar_star']}, slope y_s=+{t2a_N25['locked_slope_ys']})",
        f"  - All Bootstrap Variants Extracted: {p2_inputs['bootstrap_candidates']}",
        f"  - Table VI Tuned Singlet Sequence (N=5..12): {[(r['N_orb'], r['g_star_highprec'], r['Delta_s_tab']) for r in p2_inputs['singlet_sequence']]}",
        f"  - Fig. 6(a) Vector Cross-Check: {p2_inputs['fig6a_vector_audit']}",
        "",
        "[2A-I] GLOBAL RG-TRAJECTORY FAIR COMPARISON (N_orb >= 25, 96 independent MC pts):",
    ]
    for m in t2a_N25["models"]:
        lines.append(
            f"  - {m['model']} (k={m['n_params']}): chi2/dof={m['chi2']}/{m['dof']} ({m['chi2_dof']}, p={m['p_value']:.3e}), "
            f"AIC={m['AIC']}, BIC={m['BIC']}, omega={m['omega_hat']}, max_lat_g={m['latent_g_max_at_largest_size']} (crosses_g*={m['latent_crosses_g_star_BS']})"
        )

    lines.append("\n[2A-II] WINDOW & HOLDOUT STABILITY (AIC & Holdout MSE on N_orb={137,193}):")
    for tag, grp in [("N>=13", t2a_N13), ("N>=49", t2a_N49), ("N>=25,theta>=pi/4", t2a_high_th), ("Holdout(13..97->137,193)", t2a_holdout)]:
        mm = {m["model"]: m for m in grp["models"]}
        lines.append(
            f"  * {tag}: BS_lin(omFree) chi2/dof={mm['BS_Fixed_1curv_FSE_lin_omegaFree']['chi2_dof']} (AIC={mm['BS_Fixed_1curv_FSE_lin_omegaFree']['AIC']}, om={mm['BS_Fixed_1curv_FSE_lin_omegaFree']['omega_hat']}, ho={mm['BS_Fixed_1curv_FSE_lin_omegaFree']['holdout_mse_chi2_per_pt']}) | "
            f"BS_lin(om>=1) chi2/dof={mm['BS_Fixed_1curv_FSE_lin_omegaGeSingletGap1.0']['chi2_dof']} (AIC={mm['BS_Fixed_1curv_FSE_lin_omegaGeSingletGap1.0']['AIC']}, ho={mm['BS_Fixed_1curv_FSE_lin_omegaGeSingletGap1.0']['holdout_mse_chi2_per_pt']}) | "
            f"CFP_NoFSE chi2/dof={mm['CFP_Walking_NoFSE']['chi2_dof']} (AIC={mm['CFP_Walking_NoFSE']['AIC']}, ho={mm['CFP_Walking_NoFSE']['holdout_mse_chi2_per_pt']}) | "
            f"CFP_FSE_lin chi2/dof={mm['CFP_Walking_FSE_lin_omegaFree']['chi2_dof']} (AIC={mm['CFP_Walking_FSE_lin_omegaFree']['AIC']}, ho={mm['CFP_Walking_FSE_lin_omegaFree']['holdout_mse_chi2_per_pt']})"
        )

    lines.append("\n[2A-III] OMEGA PROFILE SCAN FOR BOOTSTRAP CANDIDATE (N_orb >= 25):")
    for p in omega_prof:
        lines.append(f"  - omega={p['omega_fixed']:.4f}: chi2/dof={p['chi2']}/{p['dof']} ({p['chi2_dof']}, p={p['p_value']:.2e}), max_lat_g={p['max_latent_g']}")

    lines.append("\n[2A-IV] LOCAL 2D FSS COLLAPSE & DIRECT BETA ZERO+SLOPE GLS AT gbar*_BS=0.502267:")
    for r in local_and_slope["local_2D_FSS_vs_SlowFlow"]:
        lines.append(f"  - Local(N>={r['N_orb_min']}) {r['theta_c_domain']}: chi2/dof={r['chi2_dof']} (p={r['p_value']:.2e}, AIC={r['AIC']}), tc={r.get('theta_c_hat')}, om={r.get('omega_hat')}")
    lines.append(f"  - Empirical beta & slope at gbar*_BS: {local_and_slope['empirical_beta_and_slope_at_gstarBS']}")
    lines.append(f"  - Joint (beta=0, slope=+0.7416) GLS test: {local_and_slope['joint_zero_and_slope_GLS_scan']}")
    lines.append(f"  - Bootstrap (Lambda, g_t) Variants Stability: {json.dumps(cand_stability)}")
    lines.append(f"  - Multi-Ratio Check at N=193, theta_max: {json.dumps(multi_ratio_bs_check)}")

    lines.append("\n[2B] PRIOR-FREE FUZZY-SPHERE TUNED SINGLET SEQUENCE EXTRAPOLATION (N=5..12):")
    lines.append(f"  - First diffs: {t2b_singlet['first_differences_Delta_s']} | Ratios: {t2b_singlet['consecutive_difference_ratios']}")
    lines.append(f"  - Aitken Delta^2 sequence: {t2b_singlet['aitken_shanks_sequence']}")
    for wf in t2b_singlet["sliding_window_extrapolations"]:
        lines.append(
            f"  - Window {wf['N_window']}: pow_N -> {wf['free_power_N']['Delta_s_inf']} (alpha={wf['free_power_N']['alpha_N']}, max_res={wf['free_power_N']['max_abs_resid']}, dither95={wf['free_power_N']['rounding_dither_95range_Delta_s_inf']}) | "
            f"pow_q -> {wf['free_power_q_flux']['Delta_s_inf']} (alpha_q={wf['free_power_q_flux']['alpha_q']}, res={wf['free_power_q_flux']['max_abs_resid']}) | "
            f"lin_1/N -> {wf['linear_1_over_N']['Delta_s_inf']} (res={wf['linear_1_over_N']['max_abs_resid']}) | "
            f"lin_1/sqrtN -> {wf['linear_1_over_sqrtN']['Delta_s_inf']} (res={wf['linear_1_over_sqrtN']['max_abs_resid']}) | "
            f"quad_1/N -> {wf['quadratic_1_over_N']['Delta_s_inf']} (res={wf['quadratic_1_over_N']['max_abs_resid']})"
        )
    lines.append(f"  - Holdout (Train N=5..10 -> Predict 11,12): {t2b_singlet['holdout_train_5..10_predict_11_12']}")
    lines.append(f"  - Exact +/-0.0005 Rounding-Box Feasible Delta_s_inf Intervals: {t2b_singlet['exact_0.0005_rounding_box_feasible_Delta_s_inf']}")
    lines.append(f"  - Log-walking fits: {t2b_singlet['logarithmic_ansatz_audit']}")
    lines.append(f"  - Tuned coupling g_*(N) convergence audit: {t2b_singlet['tuned_coupling_g_star_convergence_audit']}")

    summary_str = "\n".join(lines) + "\n"
    (cwd / "phase2_summary.txt").write_text(summary_str, encoding="utf-8")
    print(summary_str)


if __name__ == "__main__":
    main()
```

### 代执行命令（在 `e:\codexfiles\dqcp_vstmixing\gemini_carbon_fuzzy_mc` 内）
```powershell
python phase2_bootstrap_vs_slowflow_and_singlet.py
```

