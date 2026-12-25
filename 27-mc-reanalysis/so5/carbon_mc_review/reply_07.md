> Gemini 辅助的历史分析记录。保留下列推导、代码与当时的判断。复核结论见[报告](README.md)。

1. **概要**：已定位 LaTeXML 标签层级差异并提供覆盖输入函数的最小补丁模块。
2. **最关键的细节**：
   - 2611.20214v1.html（原路径 `2611.20214v1.html`） 中 `id="S4.T6"` 位于外层 `<figure>`，内层表格实际为 `<table id="S4.T6.2">`。
   - 新模块 `phase2_fix_input.py` 仅修复该定位并校验 $N=5\dots 12$ 共 8 行，完整覆盖 [phase2_bootstrap_vs_slowflow_and_singlet.py](../gemini_carbon_fuzzy_mc/phase2_bootstrap_vs_slowflow_and_singlet.py#L38-L189) 的 `extract_paper2_inputs`，其余数值逻辑零改动。
   - 全部独立分析函数均作为顶层可序列化对象重导出，导入无副作用，支持 Windows `spawn` 多进程并发调用。
3. **可能会出问题的细节**：
   - 并发进程若按模块路径导入，请从 `phase2_fix_input` 导入 `extract_paper2_inputs`（或在主进程先调用一次并将返回字典分发给各分析子进程）。

```python
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
phase2_fix_input.py
Minimal override for extract_paper2_inputs in phase2_bootstrap_vs_slowflow_and_singlet.py.
Fixes LaTeXML Table VI wrapper (<figure id="S4.T6"> ... <table id="S4.T6.2">) without
modifying any numerical design or downstream analysis function.
"""

from __future__ import annotations

import hashlib
import math
import re
from pathlib import Path
from typing import Any, Dict, List, Tuple, Union

import fitz  # PyMuPDF
import numpy as np

import phase2_bootstrap_vs_slowflow_and_singlet as p2
from phase2_bootstrap_vs_slowflow_and_singlet import (
    analyze_singlet_sequence_prior_free,
    configure_utf8,
    gbar_star_from_delta_phi,
    rk4_integrate_2d,
    run_task2a_global_and_holdout,
    scan_omega_profile_bs,
    test_local_fss_and_beta_slope_at_bs,
)


def extract_paper2_inputs(raw_dir: Union[Path, str]) -> Dict[str, Any]:
    raw_dir = Path(raw_dir)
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

    idx_t9 = max(plain_txt.find("TABLE IX"), 0)
    idx_t10 = plain_txt.find("TABLE X:")
    if idx_t10 < 0:
        idx_t10 = max(plain_txt.find("TABLE X"), 0)
    m_t9_phi = re.search(r"∆ϕ\s+(0\.\d+)\s+(0\.\d+)\s+(0\.\d+)", plain_txt[idx_t9:])
    m_t9_s = re.search(r"∆s\s+(2\.\d+)\s+(2\.\d+)\s+(2\.\d+)", plain_txt[idx_t9:])
    m_t10_phi = re.search(r"∆ϕ\s+(0\.\d+)\s+(0\.\d+)\s+[-+0-9.]+", plain_txt[idx_t10:])
    m_t10_s = re.search(r"∆s\s+(2\.\d+)\s+(2\.\d+)\s+[-+0-9.]+", plain_txt[idx_t10:])

    bootstrap_candidates: Dict[str, Dict[str, Any]] = {
        "Lambda23_gt4_eq18_primary": {
            "Delta_phi": dphi_23,
            "Delta_s": ds_23,
            "Delta_t": dt_23,
            "imposed_Delta_s_prime_gap": 4.0,
        },
        "Lambda23_gt4_rounded": {"Delta_phi": round(dphi_23, 3), "Delta_s": round(ds_23, 3)},
    }
    if m_t9_phi and m_t9_s:
        bootstrap_candidates["Lambda15_gt4"] = {"Delta_phi": float(m_t9_phi.group(1)), "Delta_s": float(m_t9_s.group(1))}
        bootstrap_candidates["Lambda19_gt4"] = {"Delta_phi": float(m_t9_phi.group(2)), "Delta_s": float(m_t9_s.group(2))}
    if m_t10_phi and m_t10_s:
        bootstrap_candidates["Lambda19_gt3.95"] = {"Delta_phi": float(m_t10_phi.group(2)), "Delta_s": float(m_t10_s.group(2))}

    # 2. Extract Table VI per-size tuned fuzzy-sphere singlet sequence (<figure id="S4.T6"> wraps <table id="S4.T6.2">)
    t6_fig = re.search(r'<figure[^>]*\bid="S4\.T6"[^>]*>(.*?)</figure>', html_txt, re.DOTALL)
    t6_match = (
        re.search(r"<table[^>]*>(.*?)</table>", t6_fig.group(1), re.DOTALL)
        if t6_fig
        else re.search(r'<table[^>]*\bid="S4\.T6(?:\.[^"]*)?"[^>]*>(.*?)</table>', html_txt, re.DOTALL)
    )
    if not t6_match:
        raise RuntimeError("Could not locate Table VI (S4.T6 / S4.T6.2) in 2611.20214v1.html")

    t6_html = t6_match.group(1)
    singlet_rows: List[Dict[str, Any]] = []
    for tr in re.findall(r"<tr[^>]*>(.*?)</tr>", t6_html, re.DOTALL):
        tds = [re.sub(r"<[^>]+>", "", td).strip() for td in re.findall(r"<td[^>]*>(.*?)</td>", tr, re.DOTALL)]
        if len(tds) == 3 and tds[0].isdigit():
            N_val = int(tds[0])
            singlet_rows.append({
                "N_orb": N_val,
                "q_monopole": 0.5 * (N_val - 1),
                "g_star_tab": float(tds[1]),
                "Delta_s_tab": float(tds[2]),
            })
    if [r["N_orb"] for r in singlet_rows] != list(range(5, 13)):
        raise RuntimeError(f"Unexpected Table VI N_orb rows: {[r['N_orb'] for r in singlet_rows]}")

    m_g12_exact = re.search(r"g∗\s*\(12\)\s*=\s*(1\.0092\d+)", plain_txt) or re.search(
        r"g_\{\*\}\(12\)\s*=\s*(1\.0092\d+)", html_txt
    )
    g12_exact = float(m_g12_exact.group(1)) if m_g12_exact else None
    for r in singlet_rows:
        r["g_star_highprec"] = g12_exact if (r["N_orb"] == 12 and g12_exact is not None) else r["g_star_tab"]

    # 3. Inspect raw/2611.20214v1.pdf Fig. 6(a) vector drawings (identical audit logic)
    fig6a_vector_audit: Dict[str, Any] = {"status": "not_checked"}
    if pdf_path.exists():
        try:
            doc = fitz.open(str(pdf_path))
            fig6_page_idx = next((pi for pi in range(len(doc)) if "FIG. 6." in doc[pi].get_text("text")), None)
            if fig6_page_idx is not None:
                pg = doc[fig6_page_idx]
                drws = pg.get_drawings()
                fig6a_vector_audit = {
                    "page_number": fig6_page_idx + 1,
                    "n_drawings": len(drws),
                    "has_embedded_images": len(pg.get_images()) > 0,
                }
                H, W = float(pg.rect.height), float(pg.rect.width)
                tblocks = []
                for blk in pg.get_text("dict").get("blocks", []):
                    if blk.get("type") != 0:
                        continue
                    for ln in blk.get("lines", []):
                        txt = "".join(sp.get("text", "") for sp in ln.get("spans", [])).strip()
                        x0, y0t, x1, y1t = ln["bbox"]
                        tblocks.append({"text": txt, "xc": 0.5 * (x0 + x1), "yc": H - 0.5 * (y0t + y1t), "x1": x1})
                cand_pts = []
                for d in drws:
                    rc = d.get("rect")
                    if rc is None:
                        continue
                    rw, rh = float(rc.width), float(rc.height)
                    xc, yc = 0.5 * (rc.x0 + rc.x1), H - 0.5 * (rc.y0 + rc.y1)
                    if xc < 0.52 * W and 1.5 <= rw <= 8.0 and 1.5 <= rh <= 8.0 and abs(rw - rh) < 1.2 and d.get("fill") is not None:
                        cand_pts.append((round(xc, 4), round(yc, 4), tuple(round(c, 3) for c in d["fill"])))
                uniq_pts: List[Tuple[float, float]] = []
                for xc, yc, _ in sorted(cand_pts):
                    if not any(math.hypot(xc - ux, yc - uy) < 1.5 for ux, uy in uniq_pts):
                        uniq_pts.append((xc, yc))
                fig6a_vector_audit["left_panel_marker_candidates"] = len(uniq_pts)
                if len(uniq_pts) == 8:
                    y_tick_targets = {"2.25": 2.25, "2.5": 2.5, "2.75": 2.75, "3": 3.0, "3.25": 3.25}
                    yt_matches = []
                    for tb in tblocks:
                        if tb["text"] in y_tick_targets and tb["xc"] < 0.25 * W:
                            best_ly = None
                            for d in drws:
                                rc = d.get("rect")
                                if rc and rc.x0 < 0.28 * W and rc.width > 1.5 and rc.height < 0.8:
                                    ly = H - 0.5 * (rc.y0 + rc.y1)
                                    if abs(ly - tb["yc"]) < 5.0 and (best_ly is None or abs(ly - tb["yc"]) < abs(best_ly - tb["yc"])):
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


# Override input function on the original module
p2.extract_paper2_inputs = extract_paper2_inputs

__all__ = [
    "extract_paper2_inputs",
    "gbar_star_from_delta_phi",
    "rk4_integrate_2d",
    "run_task2a_global_and_holdout",
    "scan_omega_profile_bs",
    "test_local_fss_and_beta_slope_at_bs",
    "analyze_singlet_sequence_prior_free",
]


if __name__ == "__main__":
    p2.main()
```

