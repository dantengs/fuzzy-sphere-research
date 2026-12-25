import json
import math
import re
from collections import defaultdict
from pathlib import Path

import fitz
import numpy as np
from scipy.optimize import least_squares

PANELS_SPEC = [
    ("fig2.pdf", "fig2_a", "Fig2(a) Q_{7/8,3/8}", (7 / 8, 3 / 8), [0.5, 0.9]),
    ("figs1.pdf", "figs1_r0", "FigS1(r0) Q_{1,1/2}", (1.0, 1 / 2), [0.5, 0.9]),
    ("figs1.pdf", "figs1_r1", "FigS1(r1) Q_{1,7/12}", (1.0, 7 / 12), [0.6, 0.9]),
    ("figs1.pdf", "figs1_r2", "FigS1(r2) Q_{7/8,1/2}", (7 / 8, 1 / 2), [0.5, 0.9]),
    ("figs1.pdf", "figs1_r3", "FigS1(r3) Q_{7/8,3/8}", (7 / 8, 3 / 8), [0.4, 0.9]),
]
S1_KEYS = ["figs1_r0", "figs1_r1", "figs1_r2", "figs1_r3"]
NORBS = np.array([7, 13, 25, 49, 69, 97, 137, 193], dtype=float)
ELLS = np.sqrt(NORBS)
ELL_REF = math.sqrt(193.0)
T_ALL = np.log(ELLS / ELL_REF)
THETAS = np.array([k * math.pi / 32.0 for k in range(1, 16)] + [255.0 * math.pi / 512.0])

DELTA_PHI_MC = 0.613735
YS_MC = 3.0 - 2.258388  # +0.741612


# ============================================================================
# 1. Exact Vector Re-Extraction (Fixing Nearest-RGB Error-Bar Matching)
# ============================================================================
def to_rgb(col):
    if col is None:
        return None
    if len(col) == 1:
        return (float(col[0]), float(col[0]), float(col[0]))
    if len(col) == 3:
        return tuple(float(v) for v in col)
    if len(col) == 4:
        c, m, y, k = [float(v) for v in col]
        return ((1 - c) * (1 - k), (1 - m) * (1 - k), (1 - y) * (1 - k))
    return None


def dedup_pts(pts, tol=1e-7):
    out = [pts[0]]
    for p in pts[1:]:
        if math.hypot(p[0] - out[-1][0], p[1] - out[-1][1]) > tol:
            out.append(p)
    return out


def color_dist(c1, c2):
    if c1 is None or c2 is None:
        return 9.0
    return max(abs(a - b) for a, b in zip(c1, c2))


def extract_pdf_prims(pdf_path: Path):
    doc = fitz.open(str(pdf_path))
    page = doc[0]
    pw, ph = float(page.rect.width), float(page.rect.height)
    prims = []
    for d in page.get_drawings():
        dashes = d.get("dashes")
        is_dashed = bool(dashes) and not str(dashes).strip().startswith("[]")
        stroke = to_rgb(d.get("color"))
        lw = float(d.get("width") or 0.0)
        subpaths, closed_flags, curved_flags = [], [], []
        cur, cur_curved = [], False
        for item in d.get("items", []):
            op = item[0]
            if op == "re":
                if cur:
                    subpaths.append(cur)
                    closed_flags.append(bool(d.get("closePath")))
                    curved_flags.append(cur_curved)
                    cur, cur_curved = [], False
                r = item[1]
                x0, y0, x1, y1 = r.x0, ph - r.y1, r.x1, ph - r.y0
                subpaths.append([(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)])
                closed_flags.append(True)
                curved_flags.append(False)
            elif op in ("l", "c"):
                p_s = (float(item[1].x), ph - float(item[1].y))
                p_e = (float(item[-1].x), ph - float(item[-1].y))
                if not cur or math.hypot(p_s[0] - cur[-1][0], p_s[1] - cur[-1][1]) > 1e-3:
                    if cur:
                        subpaths.append(cur)
                        closed_flags.append(bool(d.get("closePath")))
                        curved_flags.append(cur_curved)
                    cur = [p_s, p_e]
                    cur_curved = op == "c"
                else:
                    cur.append(p_e)
                    if op == "c":
                        cur_curved = True
        if cur:
            is_cl = bool(d.get("closePath")) or (
                len(cur) >= 4 and math.hypot(cur[0][0] - cur[-1][0], cur[0][1] - cur[-1][1]) < 1e-3
            )
            subpaths.append(cur)
            closed_flags.append(is_cl)
            curved_flags.append(cur_curved)
        for sp, cl, cv in zip(subpaths, closed_flags, curved_flags):
            prims.append({"pts": sp, "closed": cl, "curved": cv, "stroke": stroke, "width": lw, "dashed": is_dashed})
    doc.close()
    return pw, ph, prims


def find_axes_boxes(pw, ph, prims):
    cand, h_segs, v_segs = [], [], []
    for pr in prims:
        pts = dedup_pts(pr["pts"])
        if len(pts) < 2:
            continue
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        x0, x1, y0, y1 = min(xs), max(xs), min(ys), max(ys)
        w, h = x1 - x0, y1 - y0
        if w > 0.92 * pw and h > 0.92 * ph:
            continue
        if pr["closed"] and not pr["curved"] and 4 <= len(pts) <= 6:
            if 0.10 * pw < w < 0.90 * pw and 0.08 * ph < h < 0.98 * ph:
                is_blk = pr["stroke"] is not None and max(pr["stroke"]) < 0.15
                cand.append((x0, y0, x1, y1, 2 if is_blk else 1))
        if len(pts) == 2 and not pr["curved"] and pr["stroke"] is not None and max(pr["stroke"]) < 0.15 and not pr["dashed"]:
            if abs(pts[0][1] - pts[1][1]) < 0.05 and 0.10 * pw < w < 0.90 * pw:
                h_segs.append((x0, x1, 0.5 * (pts[0][1] + pts[1][1])))
            elif abs(pts[0][0] - pts[1][0]) < 0.05 and 0.08 * ph < h < 0.98 * ph:
                v_segs.append((y0, y1, 0.5 * (pts[0][0] + pts[1][0])))
    for i in range(len(h_segs)):
        for j in range(i + 1, len(h_segs)):
            xa0, xa1, ya = h_segs[i]
            xb0, xb1, yb = h_segs[j]
            if abs(xa0 - xb0) < 0.5 and abs(xa1 - xb1) < 0.5 and 0.08 * ph < abs(ya - yb) < 0.98 * ph:
                yb0, yb1 = min(ya, yb), max(ya, yb)
                has_l = any(abs(xv - xa0) < 0.5 and abs(yv0 - yb0) < 0.5 and abs(yv1 - yb1) < 0.5 for yv0, yv1, xv in v_segs)
                has_r = any(abs(xv - xa1) < 0.5 and abs(yv0 - yb0) < 0.5 and abs(yv1 - yb1) < 0.5 for yv0, yv1, xv in v_segs)
                if has_l and has_r:
                    cand.append((0.5 * (xa0 + xb0), yb0, 0.5 * (xa1 + xb1), yb1, 3))
    cand.sort(key=lambda b: -b[4])
    boxes = []
    for x0, y0, x1, y1, _ in cand:
        if not any(max(abs(x0 - bx0), abs(y0 - by0), abs(x1 - bx1), abs(y1 - by1)) < 1.5 for bx0, by0, bx1, by1 in boxes):
            boxes.append((x0, y0, x1, y1))
    rows = []
    for b in sorted(boxes, key=lambda t: -t[1]):
        if not rows or abs(b[1] - rows[-1][0][1]) > 10.0:
            rows.append([b])
        else:
            rows[-1].append(b)
    for r in rows:
        r.sort(key=lambda t: t[0])
    return rows


def extract_panel_a(box_a, prims, gamma_pair, yticks_a):
    X0, Y0, X1, Y1 = box_a
    W, H = X1 - X0, Y1 - Y0
    r_ratio = math.sin(gamma_pair[1] * math.pi / 2.0) / math.sin(gamma_pair[0] * math.pi / 2.0)
    h_raw, y_tick_cands, curves, v_segs = [], [], [], []
    for pr in prims:
        pts = dedup_pts(pr["pts"])
        if len(pts) < 2:
            continue
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        px0, px1, py0, py1 = min(xs), max(xs), min(ys), max(ys)
        if px1 < X0 - 3 or px0 > X1 + 3 or py1 < Y0 - 3 or py0 > Y1 + 3:
            continue
        if len(pts) == 2 and not pr["curved"]:
            if abs(pts[0][1] - pts[1][1]) < 0.04:
                yv = 0.5 * (pts[0][1] + pts[1][1])
                seg_len = px1 - px0
                if Y0 + 0.4 < yv < Y1 - 0.4 and min(X1, px1) > max(X0, px0):
                    h_raw.append((yv, max(X0, px0), min(X1, px1)))
                if (
                    not pr["dashed"]
                    and pr["stroke"] is not None
                    and max(pr["stroke"]) < 0.15
                    and 0.4 <= seg_len <= 10.0
                    and px0 <= X0 + 0.4
                    and px1 >= X0 - 0.4
                    and Y0 - 0.4 <= yv <= Y1 + 0.4
                ):
                    y_tick_cands.append(yv)
            elif abs(pts[0][0] - pts[1][0]) < 0.04:
                xv = 0.5 * (pts[0][0] + pts[1][0])
                vlen = py1 - py0
                if X0 - 0.5 <= xv <= X1 + 0.5 and 0.0 < vlen < 0.92 * H and pr["stroke"] is not None:
                    is_xtick = max(pr["stroke"]) < 0.15 and (abs(py0 - Y0) < 0.25 or abs(py1 - Y1) < 0.25) and vlen <= 9.0
                    if not is_xtick:
                        v_segs.append((xv, py0, py1, pr["stroke"]))
        if (
            not pr["closed"]
            and not pr["curved"]
            and len(pts) == 16
            and (px1 - px0) > 0.65 * W
            and all(pts[i + 1][0] > pts[i][0] + 0.1 for i in range(15))
        ):
            curves.append((pts, pr["stroke"]))

    h_clusters = []
    for item in sorted(h_raw, key=lambda t: t[0]):
        if not h_clusters or abs(item[0] - h_clusters[-1][0][0]) > 0.2:
            h_clusters.append([item])
        else:
            h_clusters[-1].append(item)
    ref_ys = []
    for segs in h_clusters:
        ivs = sorted((a, b) for _, a, b in segs)
        merged = [list(ivs[0])]
        for a, b in ivs[1:]:
            if a <= merged[-1][1] + 8.0:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        if sum(b - a for a, b in merged) > 0.55 * W:
            ref_ys.append(sum(s[0] for s in segs) / len(segs))
    ref_ys.sort(reverse=True)
    y_unit_pt = ref_ys[0]

    yt_dedup = []
    for yv in sorted(y_tick_cands):
        if not yt_dedup or abs(yv - yt_dedup[-1]) > 0.3:
            yt_dedup.append(yv)
    best_cal = None
    for i in range(len(yt_dedup)):
        for j in range(i + 1, len(yt_dedup)):
            ay_t = (yticks_a[1] - yticks_a[0]) / (yt_dedup[j] - yt_dedup[i])
            by_t = yticks_a[0] - ay_t * yt_dedup[i]
            err = abs((ay_t * y_unit_pt + by_t) - r_ratio)
            if best_cal is None or err < best_cal[0]:
                best_cal = (err, ay_t, by_t)
    _, ay, by = best_cal

    # Merge split half-error-bars ONLY when sharing exact same RGB (tol 1e-3)
    by_col = defaultdict(list)
    for xv, ylo, yhi, col in v_segs:
        ckey = tuple(round(c, 4) for c in col)
        by_col[ckey].append((xv, ylo, yhi, col))
    merged_v = []
    for segs in by_col.values():
        segs.sort(key=lambda s: (round(s[0], 2), s[1]))
        cur = list(segs[0])
        for xv, ylo, yhi, col in segs[1:]:
            if abs(xv - cur[0]) < 0.05 and ylo <= cur[2] + 0.05:
                cur[0] = 0.5 * (cur[0] + xv)
                cur[1] = min(cur[1], ylo)
                cur[2] = max(cur[2], yhi)
            else:
                merged_v.append(tuple(cur))
                cur = [xv, ylo, yhi, col]
        merged_v.append(tuple(cur))

    curves.sort(key=lambda c: c[0][3][1])
    Q_mat = np.zeros((8, 16), dtype=float)
    S_mat = np.zeros((8, 16), dtype=float)
    for idx, (pts, col) in enumerate(curves):
        for k, (xv, yv) in enumerate(pts):
            Q_mat[idx, k] = ay * yv + by
            cands = []
            for xs_e, ylo, yhi, col_e in merged_v:
                cd = color_dist(col_e, col)
                if abs(xs_e - xv) < 0.20 and cd < 0.03 and (ylo - 0.15 <= yv <= yhi + 0.15):
                    asym = abs(0.5 * (ylo + yhi) - yv)
                    cands.append((round(cd, 4), asym, ylo, yhi))
            cands.sort(key=lambda t: (t[0], t[1]))
            _, asym, ylo, yhi = cands[0]
            half_h = 0.5 * (yhi - ylo) if asym < 0.2 else max(yhi - yv, yv - ylo)
            S_mat[idx, k] = abs(ay) * half_h
    return Q_mat, S_mat


def load_all_data():
    cache = {}
    for fname in ("fig2.pdf", "figs1.pdf"):
        pw, ph, prims = extract_pdf_prims(Path(fname))
        cache[fname] = (prims, find_axes_boxes(pw, ph, prims))
    row_idx_map = {"fig2_a": 0, "figs1_r0": 0, "figs1_r1": 1, "figs1_r2": 2, "figs1_r3": 3}
    datasets = {}
    for fname, key, label, gpair, yta in PANELS_SPEC:
        prims, rows = cache[fname]
        Q, S = extract_panel_a(rows[row_idx_map[key]][0], prims, gpair, yta)
        datasets[key] = {"label": label, "gpair": gpair, "Q": Q, "S": S}
    return datasets


# ============================================================================
# 2. WLS + ODR Effective-Variance + Birge Rescaled Beta(g_bar) Fits
# ============================================================================
def wls_linear(X, y, sig):
    Xw = X / sig[:, None]
    yw = y / sig
    cov = np.linalg.inv(Xw.T @ Xw)
    beta = cov @ (Xw.T @ yw)
    chi2 = float(np.sum(((y - X @ beta) / sig) ** 2))
    dof = max(1, len(y) - X.shape[1])
    birge = math.sqrt(max(1.0, chi2 / dof))
    se = np.sqrt(np.maximum(0.0, np.diag(cov)))
    return beta, se, se * birge, cov, cov * (birge ** 2), chi2, dof


def stage1_and_stage2_beta(Q, S, gpair, n_min):
    mask = NORBS >= n_min
    ln_l = 0.5 * np.log(NORBS[mask])
    X1 = np.stack([np.ones_like(ln_l), ln_l], axis=1)
    g_av, se_gav, b_val, se_b_raw, se_b_birge, c2_1 = [], [], [], [], [], []
    for k in range(16):
        gs = 1.0 - Q[mask, k]
        ds = S[mask, k]
        beta1, se1, seb1, _, _, chi2, dof = wls_linear(X1, np.log(gs), ds / gs)
        gav = 0.5 * (gs[0] + gs[-1])
        g_av.append(gav)
        se_gav.append(0.5 * math.hypot(ds[0], ds[-1]))
        b_val.append(beta1[1] * gav)
        se_b_raw.append(se1[1] * gav)
        se_b_birge.append(seb1[1] * gav)
        c2_1.append(chi2 / dof)
    g_av = np.array(g_av)
    se_gav = np.array(se_gav)
    b_val = np.array(b_val)
    se_b_raw = np.array(se_b_raw)
    se_b_birge = np.array(se_b_birge)

    # Cubic beta(g) = c1*g + c2*g^2 + c3*g^3 with ODR effective variance + Stage-2 Birge
    Xc = np.stack([g_av, g_av ** 2, g_av ** 3], axis=1)
    c_raw, _, _, cov_raw, _, chi2_raw, dof_c = wls_linear(Xc, b_val, se_b_raw)
    disc_raw = float(c_raw[1] ** 2 - 4 * c_raw[0] * c_raw[2])
    gr_raw = np.array([-4 * c_raw[2], 2 * c_raw[1], -4 * c_raw[0]])
    se_disc_raw = math.sqrt(max(0.0, float(gr_raw @ cov_raw @ gr_raw)))

    sig_eff = se_b_birge.copy()
    for _ in range(6):
        c_odr, _, _, cov_odr, cov_odr_b, chi2_odr, dof_c = wls_linear(Xc, b_val, sig_eff)
        slp = c_odr[0] + 2 * c_odr[1] * g_av + 3 * c_odr[2] * (g_av ** 2)
        sig_eff = np.hypot(se_b_birge, slp * se_gav)
    disc_odr = float(c_odr[1] ** 2 - 4 * c_odr[0] * c_odr[2])
    gr_odr = np.array([-4 * c_odr[2], 2 * c_odr[1], -4 * c_odr[0]])
    se_disc_odr_birge = math.sqrt(max(0.0, float(gr_odr @ cov_odr_b @ gr_odr)))
    if disc_odr >= 0 and abs(c_odr[2]) > 1e-12:
        r1 = (-c_odr[1] - math.sqrt(disc_odr)) / (2 * c_odr[2])
        r2 = (-c_odr[1] + math.sqrt(disc_odr)) / (2 * c_odr[2])
        roots_str = f"REAL({min(r1,r2):.4f},{max(r1,r2):.4f})"
    else:
        roots_str = f"COMPLEX({-c_odr[1]/(2*c_odr[2]):.4f}+-{math.sqrt(abs(disc_odr))/(2*abs(c_odr[2])):.4f}i)"

    r_rat = math.sin(gpair[1] * math.pi / 2) / math.sin(gpair[0] * math.pi / 2)
    g_unit = 1.0 - r_rat
    u_mask = g_av >= g_unit - 0.02
    idx_max = int(np.argmax(b_val[u_mask]))
    b_sub, sr_sub, sb_sub, g_sub = b_val[u_mask], se_b_raw[u_mask], se_b_birge[u_mask], g_av[u_mask]
    return {
        "n_pos": int(np.sum(b_val >= 0)),
        "max_beta_u": round(float(b_sub[idx_max]), 5),
        "z_max_raw": round(float(b_sub[idx_max] / sr_sub[idx_max]), 2),
        "z_max_birge": round(float(b_sub[idx_max] / sb_sub[idx_max]), 2),
        "g_at_max": round(float(g_sub[idx_max]), 4),
        "g_max_obs": round(float(np.max(g_av)), 4),
        "mean_stage1_rchi2": round(float(np.mean(c2_1)), 2),
        "z_disc_unscaled": round(disc_raw / se_disc_raw, 2),
        "z_disc_raw_birge2": round((disc_raw / se_disc_raw) / math.sqrt(max(1.0, chi2_raw / dof_c)), 2),
        "disc_odr": round(disc_odr, 4),
        "z_disc_odr_birge": round(disc_odr / se_disc_odr_birge, 2),
        "cubic_odr_rchi2": round(chi2_odr / dof_c, 2),
        "roots_odr": roots_str,
    }


# ============================================================================
# 3. Single-Panel Local Window W8 (theta >= pi/4) Riccati RG + FS Models
# ============================================================================
def riccati_linear_flow(u_th, t, ys, b2):
    # Exact for both ys > 0 (IR-unstable MC) and ys < 0 (IR-stable DQCP)
    ey = np.exp(ys * t)[:, None]
    phi = (ey - 1.0) / ys if abs(ys) > 1e-5 else t[:, None]
    u = u_th[None, :]
    denom = 1.0 - b2 * u * phi
    denom_s = np.where(denom > 0.05, denom, 0.05)
    pen = np.where(denom > 0.05, 0.0, (0.05 - denom) * 50.0)
    return (u * ey) / denom_s, pen


def riccati_cfp_flow(u_th, t, beta0, kappa):
    # Strict complex fixed point: dy/dt = -beta0 - kappa * y^2 (beta0 > 0, kappa > 0)
    alpha = math.sqrt(beta0 * kappa)
    at = np.clip(alpha * t, -1.48, 1.48)
    tau = (np.tan(at) / alpha)[:, None]
    u = u_th[None, :]
    denom = 1.0 + kappa * u * tau
    denom_s = np.where(denom > 0.05, denom, 0.05)
    pen = np.where(denom > 0.05, 0.0, (0.05 - denom) * 50.0)
    return (u - beta0 * tau) / denom_s, pen


def fit_stats(chi2_v, n_pts, k_p, extra=None):
    dof = n_pts - k_p
    out = {
        "chi2": round(chi2_v, 2),
        "k": k_p,
        "dof": dof,
        "rchi2": round(chi2_v / dof, 3),
        "aic": round(chi2_v + 2 * k_p, 2),
    }
    if extra:
        out.update(extra)
    return out


def fit_local_w8_models(Q, S, gpair, n_min, rng):
    mask = NORBS >= n_min
    Q_sub = Q[mask, 7:16]
    S_sub = S[mask, 7:16]
    t_sub = T_ALL[mask]
    dth = THETAS[7:16] - THETAS[15]
    n_pts = Q_sub.size
    r0 = math.sin(gpair[1] * math.pi / 2) / math.sin(gpair[0] * math.pi / 2)
    g_mc = 1.0 - r0 ** (2 * DELTA_PHI_MC)
    g_079 = 1.0 - r0 ** (2 * 0.79)
    g_end_mean = float(np.mean(1.0 - Q_sub[-1, -2:]))

    def solve_multi(res_fn, lb, ub, seeds):
        best_c2, best_x = float("inf"), None
        for s in seeds:
            x0 = np.clip(s, lb + 1e-6, ub - 1e-6)
            sol = least_squares(res_fn, x0, bounds=(lb, ub), method="trf", ftol=1e-10, xtol=1e-10, gtol=1e-10, max_nfev=900)
            c2 = float(np.sum(sol.fun ** 2))
            if c2 < best_c2:
                best_c2, best_x = c2, sol.x
        return best_c2, best_x

    res_out = {}

    # (a) MC_boot_noFS (k=4)
    lb = np.array([-0.45, -1.5, -2.5, -3.0])
    ub = np.array([0.35, 0.5, 2.5, 3.0])
    seeds = [np.array([-0.01, -0.25, 0.0, 0.0])] + [rng.uniform(lb * 0.4, ub * 0.4) for _ in range(7)]
    c2, px = solve_multi(
        lambda p: (((1.0 - (g_mc + riccati_linear_flow(p[0] + p[1] * dth + p[2] * dth ** 2, t_sub, YS_MC, p[3])[0]) - Q_sub) / S_sub)
                   + riccati_linear_flow(p[0] + p[1] * dth + p[2] * dth ** 2, t_sub, YS_MC, p[3])[1]).ravel(),
        lb, ub, seeds,
    )
    res_out["MC_noFS(4p)"] = fit_stats(c2, n_pts, 4)

    # (b) CFP_strict_noFS (k=6): strict beta0 >= 0.005, kappa >= 0.05
    lb = np.array([0.08, 0.005, 0.05, -0.35, -1.5, -2.5])
    ub = np.array([0.85, 0.40, 20.0, 0.35, 0.5, 2.5])
    seeds = [np.array([g_end_mean, 0.04, 1.5, 0.0, -0.25, 0.0])] + [
        np.array([rng.uniform(0.2, 0.65), rng.uniform(0.01, 0.12), rng.uniform(0.1, 6.0), rng.uniform(-0.1, 0.1), rng.uniform(-0.5, -0.05), rng.uniform(-0.3, 0.3)])
        for _ in range(7)
    ]
    c2, px = solve_multi(
        lambda p: (((1.0 - (p[0] + riccati_cfp_flow(p[3] + p[4] * dth + p[5] * dth ** 2, t_sub, p[1], p[2])[0]) - Q_sub) / S_sub)
                   + riccati_cfp_flow(p[3] + p[4] * dth + p[5] * dth ** 2, t_sub, p[1], p[2])[1]).ravel(),
        lb, ub, seeds,
    )
    res_out["CFP_noFS(6p)"] = fit_stats(c2, n_pts, 6, {"b0": round(float(px[1]), 4)})

    # (c) MC_boot_FS (k=8, omega in [1, 4])
    lb = np.array([-0.45, -1.5, -2.5, -3.0, 1.0, -0.5, -1.5, -2.0])
    ub = np.array([0.35, 0.5, 2.5, 3.0, 4.0, 0.5, 1.5, 2.0])
    seeds = [np.array([-0.01, -0.25, 0.0, 0.0, 1.3, 0.02, 0.0, 0.0])] + [
        np.array([rng.uniform(-0.1, 0.06), rng.uniform(-0.5, -0.05), rng.uniform(-0.4, 0.4), rng.uniform(-1, 1), rng.uniform(1.0, 2.5), rng.uniform(-0.05, 0.1), rng.uniform(-0.2, 0.2), rng.uniform(-0.2, 0.2)])
        for _ in range(9)
    ]

    def res_mc_fs(p):
        u = p[0] + p[1] * dth + p[2] * (dth ** 2)
        y, pen = riccati_linear_flow(u, t_sub, YS_MC, p[3])
        fs = np.exp(-p[4] * t_sub)[:, None] * (p[5] + p[6] * dth + p[7] * (dth ** 2))[None, :]
        return (((1.0 - (g_mc + y + fs) - Q_sub) / S_sub) + pen).ravel()

    c2, px = solve_multi(res_mc_fs, lb, ub, seeds)
    res_out["MC_FS(8p)"] = fit_stats(c2, n_pts, 8, {"u_end": round(float(px[0]), 4), "om": round(float(px[4]), 2)})

    # (d) CFP_strict_FS (matched k=8, strict beta0 >= 0.005, kappa >= 0.05, omega in [1, 4])
    lb = np.array([0.08, 0.005, 0.05, -0.35, -1.5, 1.0, -0.5, -1.5])
    ub = np.array([0.85, 0.40, 20.0, 0.35, 0.5, 4.0, 0.5, 1.5])
    seeds = [np.array([g_end_mean, 0.03, 1.5, 0.0, -0.25, 1.4, 0.02, 0.0])] + [
        np.array([rng.uniform(0.2, 0.65), rng.uniform(0.008, 0.10), rng.uniform(0.1, 6.0), rng.uniform(-0.1, 0.1), rng.uniform(-0.5, -0.05), rng.uniform(1.0, 2.8), rng.uniform(-0.05, 0.1), rng.uniform(-0.2, 0.2)])
        for _ in range(9)
    ]

    def res_cfp_fs8(p):
        u = p[3] + p[4] * dth
        y, pen = riccati_cfp_flow(u, t_sub, p[1], p[2])
        fs = np.exp(-p[5] * t_sub)[:, None] * (p[6] + p[7] * dth)[None, :]
        return (((1.0 - (p[0] + y + fs) - Q_sub) / S_sub) + pen).ravel()

    c2, px = solve_multi(res_cfp_fs8, lb, ub, seeds)
    res_out["CFP_FS(8p)"] = fit_stats(c2, n_pts, 8, {"g0": round(float(px[0]), 3), "b0": round(float(px[1]), 4), "om": round(float(px[5]), 2)})

    # (e) DQCP_079_FS (stable 0-singlet CFT: Delta_phi >= 0.79 => g_star >= g_079, attractive ys < 0, omega >= 1, k=8)
    lb = np.array([g_079, -2.5, -0.60, -1.5, -2.5, 1.0, -0.5, -1.5])
    ub = np.array([0.88, -0.05, -0.001, 0.5, 2.5, 4.0, 0.5, 1.5])
    seeds = [np.array([g_079 + 0.01, -0.5, -0.08, -0.2, 0.0, 1.2, 0.05, 0.0])] + [
        np.array([rng.uniform(g_079, g_079 + 0.12), rng.uniform(-1.5, -0.08), rng.uniform(-0.25, -0.01), rng.uniform(-0.5, -0.02), rng.uniform(-0.3, 0.3), rng.uniform(1.0, 2.5), rng.uniform(-0.1, 0.2), rng.uniform(-0.3, 0.3)])
        for _ in range(9)
    ]

    def res_dqcp_fs(p):
        u = p[2] + p[3] * dth + p[4] * (dth ** 2)
        y, pen = riccati_linear_flow(u, t_sub, p[1], 0.0)
        fs = np.exp(-p[5] * t_sub)[:, None] * (p[6] + p[7] * dth)[None, :]
        return (((1.0 - (p[0] + y + fs) - Q_sub) / S_sub) + pen).ravel()

    c2, px = solve_multi(res_dqcp_fs, lb, ub, seeds)
    res_out["DQCP079_FS(8p)"] = fit_stats(c2, n_pts, 8, {"gs": round(float(px[0]), 3), "ys": round(float(px[1]), 2), "om": round(float(px[5]), 2)})

    return res_out


# ============================================================================
# 4. Global All-16-theta Smooth-UV RG ODE Fits (Chebyshev deg-4 Bare Map)
# ============================================================================
TH_NORM = 2.0 * (THETAS - THETAS[0]) / (THETAS[-1] - THETAS[0]) - 1.0
CHEB5 = np.polynomial.chebyshev.chebvander(TH_NORM, 4)  # (16, 5)


def rk4_flow(beta_fn, g_init, t_sub, n_steps=16):
    g = np.broadcast_to(g_init[None, :], (len(t_sub), len(g_init))).copy()
    dt = (t_sub / float(n_steps))[:, None]
    for _ in range(n_steps):
        k1 = beta_fn(g)
        k2 = beta_fn(np.clip(g + 0.5 * dt * k1, -0.3, 1.5))
        k3 = beta_fn(np.clip(g + 0.5 * dt * k2, -0.3, 1.5))
        k4 = beta_fn(np.clip(g + dt * k3, -0.3, 1.5))
        g = np.clip(g + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4), -0.3, 1.5)
    return g


def fit_global_smooth_ode(Q, S, gpair, n_min, rng):
    mask = NORBS >= n_min
    Q_sub, S_sub, t_sub = Q[mask, :], S[mask, :], T_ALL[mask]
    n_pts = Q_sub.size
    r0 = math.sin(gpair[1] * math.pi / 2) / math.sin(gpair[0] * math.pi / 2)
    g_mc = 1.0 - r0 ** (2 * DELTA_PHI_MC)
    g_079 = 1.0 - r0 ** (2 * 0.79)

    g193 = 1.0 - Q_sub[-1, :]
    alpha_init, _, _, _ = np.linalg.lstsq(CHEB5 / S_sub[-1, :, None], g193 / S_sub[-1, :], rcond=None)
    a_lb = alpha_init - np.array([0.15, 0.20, 0.15, 0.10, 0.10])
    a_ub = alpha_init + np.array([0.15, 0.20, 0.15, 0.10, 0.10])

    def run_opt(res_fn, lb, ub, seeds):
        best_c2, best_x = float("inf"), None
        for s in seeds:
            x0 = np.clip(s, lb + 1e-6, ub - 1e-6)
            sol = least_squares(res_fn, x0, bounds=(lb, ub), method="trf", ftol=1e-9, xtol=1e-9, gtol=1e-9, max_nfev=800)
            c2 = float(np.sum(sol.fun ** 2))
            if c2 < best_c2:
                best_c2, best_x = c2, sol.x
        return best_c2, best_x

    out = {}

    # 1) ODE_MC_noFS (k=7: b1, b2 + 5 alpha)
    lb = np.concatenate([[-8.0, -15.0], a_lb])
    ub = np.concatenate([[8.0, 15.0], a_ub])
    seeds = [np.concatenate([[0.0, 0.0], alpha_init])] + [
        np.concatenate([[rng.uniform(-2, 2), rng.uniform(-3, 3)], alpha_init + rng.normal(0, 0.015, 5)]) for _ in range(5)
    ]
    c2, _ = run_opt(
        lambda p: ((1.0 - rk4_flow(lambda g: g * (g - g_mc) * (YS_MC / g_mc + p[0] * (g - g_mc) + p[1] * (g - g_mc) ** 2), CHEB5 @ p[2:], t_sub) - Q_sub) / S_sub).ravel(),
        lb, ub, seeds,
    )
    out["ODE_MC_noFS(7p)"] = fit_stats(c2, n_pts, 7)

    # 2) ODE_CFP_noFS (k=8: g0, gi>=0.03, k0>=0.05 + 5 alpha)
    lb = np.concatenate([[0.10, 0.03, 0.05], a_lb])
    ub = np.concatenate([[0.85, 0.60, 25.0], a_ub])
    seeds = [np.concatenate([[g_mc + 0.05, 0.15, 1.2], alpha_init])] + [
        np.concatenate([[rng.uniform(0.25, 0.70), rng.uniform(0.05, 0.30), rng.uniform(0.3, 5.0)], alpha_init + rng.normal(0, 0.015, 5)]) for _ in range(5)
    ]
    c2, _ = run_opt(
        lambda p: ((1.0 - rk4_flow(lambda g: -p[2] * g * ((g - p[0]) ** 2 + p[1] ** 2), CHEB5 @ p[3:], t_sub) - Q_sub) / S_sub).ravel(),
        lb, ub, seeds,
    )
    out["ODE_CFP_noFS(8p)"] = fit_stats(c2, n_pts, 8)

    # 3) ODE_MC_FS (k=11: b1, b2, om>=1, c0, c1, c2 + 5 alpha)
    lb = np.concatenate([[-8.0, -15.0, 1.0, -0.4, -1.5, -2.0], a_lb])
    ub = np.concatenate([[8.0, 15.0, 4.0, 0.4, 1.5, 2.0], a_ub])
    seeds = [np.concatenate([[-0.5, 0.0, 1.8, 0.0, 0.05, 0.0], alpha_init])] + [
        np.concatenate([[rng.uniform(-3, 3), rng.uniform(-4, 4), rng.uniform(1.0, 2.8), rng.uniform(-0.05, 0.05), rng.uniform(-0.2, 0.2), rng.uniform(-0.2, 0.2)], alpha_init + rng.normal(0, 0.02, 5)])
        for _ in range(7)
    ]

    def res_ode_mc_fs(p):
        gk = CHEB5 @ p[6:]
        gt = rk4_flow(lambda g: g * (g - g_mc) * (YS_MC / g_mc + p[0] * (g - g_mc) + p[1] * (g - g_mc) ** 2), gk, t_sub)
        fs = np.exp(-p[2] * t_sub)[:, None] * (p[3] + p[4] * gk + p[5] * (gk ** 2))[None, :]
        return ((1.0 - (gt + fs) - Q_sub) / S_sub).ravel()

    c2, px = run_opt(res_ode_mc_fs, lb, ub, seeds)
    gk_fit = CHEB5 @ px[6:]
    out["ODE_MC_FS(11p)"] = fit_stats(c2, n_pts, 11, {"om": round(float(px[2]), 2), "n_abv": int(np.sum(gk_fit > g_mc))})

    # 4) ODE_CFP_FS (k=12: g0, gi>=0.03, k0>=0.05, om>=1, c0, c1, c2 + 5 alpha)
    lb = np.concatenate([[0.10, 0.03, 0.05, 1.0, -0.4, -1.5, -2.0], a_lb])
    ub = np.concatenate([[0.85, 0.60, 25.0, 4.0, 0.4, 1.5, 2.0], a_ub])
    seeds = [np.concatenate([[g_mc, 0.15, 1.2, 1.6, 0.0, 0.05, 0.0], alpha_init])] + [
        np.concatenate([[rng.uniform(0.22, 0.70), rng.uniform(0.04, 0.28), rng.uniform(0.2, 5.0), rng.uniform(1.0, 2.8), rng.uniform(-0.05, 0.05), rng.uniform(-0.2, 0.2), rng.uniform(-0.2, 0.2)], alpha_init + rng.normal(0, 0.02, 5)])
        for _ in range(7)
    ]

    def res_ode_cfp_fs(p):
        gk = CHEB5 @ p[7:]
        gt = rk4_flow(lambda g: -p[2] * g * ((g - p[0]) ** 2 + p[1] ** 2), gk, t_sub)
        fs = np.exp(-p[3] * t_sub)[:, None] * (p[4] + p[5] * gk + p[6] * (gk ** 2))[None, :]
        return ((1.0 - (gt + fs) - Q_sub) / S_sub).ravel()

    c2, px = run_opt(res_ode_cfp_fs, lb, ub, seeds)
    out["ODE_CFP_FS(12p)"] = fit_stats(c2, n_pts, 12, {"g0": round(float(px[0]), 3), "gi": round(float(px[1]), 3), "om": round(float(px[3]), 2)})

    return out


# ============================================================================
# 5. Debiased & Regularized Joint 4-Panel GLS Fit on Fig. S1 (Bug-Free has_fs)
# ============================================================================
def estimate_debiased_s1_corr(datasets):
    mask = NORBS >= 25
    t_sub = T_ALL[mask]
    t_n = 2.0 * (t_sub - t_sub.min()) / (t_sub.max() - t_sub.min()) - 1.0
    T_t = np.polynomial.chebyshev.chebvander(t_n, 2)  # (6, 3) on N>=25 only!
    T_th = np.polynomial.chebyshev.chebvander(TH_NORM, 5)  # (16, 6)
    B = np.einsum("ia,kb->ikab", T_t, T_th).reshape(96, 18)
    Z, rchi2 = [], {}
    for k in S1_KEYS:
        Q = datasets[k]["Q"][mask, :].ravel()
        S = datasets[k]["S"][mask, :].ravel()
        coef, _, _, _ = np.linalg.lstsq(B / S[:, None], Q / S, rcond=None)
        z = (Q - B @ coef) / S
        Z.append(z)
        rchi2[k] = round(float(np.sum(z ** 2)) / (96 - 18), 3)
    Z = np.array(Z)
    cov = (Z @ Z.T) / (96.0 - 18.0)
    d = np.sqrt(np.diag(cov))
    R_raw = cov / np.outer(d, d)
    np.fill_diagonal(R_raw, 1.0)
    R_reg = 0.95 * R_raw + 0.05 * np.eye(4)
    return R_raw, R_reg, rchi2


def fit_joint_s1_gls(datasets, R_reg, n_min, rng):
    mask = NORBS >= n_min
    Q4 = np.array([datasets[k]["Q"][mask, 7:16] for k in S1_KEYS])  # (4, M, 9)
    S4 = np.array([datasets[k]["S"][mask, 7:16] for k in S1_KEYS])
    t_sub = T_ALL[mask]
    dth = THETAS[7:16] - THETAS[15]
    _, M, K = Q4.shape
    n_pts = 4 * M * K

    L_R_inv = np.linalg.inv(np.linalg.cholesky(R_reg))
    Q_mk4 = np.transpose(Q4, (1, 2, 0))
    S_mk4 = np.transpose(S4, (1, 2, 0))
    L_inv4 = L_R_inv[None, None, :, :] / S_mk4[:, :, None, :]

    r0_4 = np.array([math.sin(datasets[k]["gpair"][1] * math.pi / 2) / math.sin(datasets[k]["gpair"][0] * math.pi / 2) for k in S1_KEYS])

    out = {}
    for mode in ("Joint_MC_noFS", "Joint_CFP_noFS", "Joint_MC_FS", "Joint_CFP_FS", "Joint_DQCP079_FS"):
        has_fs = mode.endswith("_FS")  # Strict suffix check — fixes `"fs" in "nofs"` bug!
        is_mc = "_MC_" in mode
        is_dqcp = "DQCP079" in mode

        def eval_vp(nl_p, full=False):
            if is_mc:
                u = nl_p[0] + nl_p[1] * dth + nl_p[2] * (dth ** 2)
                xi, pen = riccati_linear_flow(u, t_sub, YS_MC, nl_p[3])
                qs = r0_4 ** (2 * DELTA_PHI_MC)
                om = nl_p[4] if has_fs else None
            elif is_dqcp:
                u = nl_p[0] + nl_p[1] * dth + nl_p[2] * (dth ** 2)
                xi, pen = riccati_linear_flow(u, t_sub, nl_p[3], 0.0)
                qs = r0_4 ** (2 * 0.79)
                om = nl_p[4] if has_fs else None
            else:
                u = nl_p[0] + nl_p[1] * dth + nl_p[2] * (dth ** 2)
                xi, pen = riccati_cfp_flow(u, t_sub, 1.0, nl_p[3])
                qs = np.zeros(4)
                om = nl_p[4] if has_fs else None

            cols = []
            if is_mc or is_dqcp:
                y_adj = (Q_mk4 - qs[None, None, :]).copy()
                y_adj[:, :, 3] -= (-xi)
                for m in range(3):
                    c = np.zeros((M, K, 4))
                    c[:, :, m] = -xi
                    cols.append(c)
            else:
                y_adj = Q_mk4.copy()
                for m in range(4):
                    c = np.zeros((M, K, 4))
                    c[:, :, m] = 1.0
                    cols.append(c)
                for m in range(4):
                    c = np.zeros((M, K, 4))
                    c[:, :, m] = -xi
                    cols.append(c)

            xi2 = xi ** 2
            for m in range(4):
                c = np.zeros((M, K, 4))
                c[:, :, m] = xi2
                cols.append(c)

            if has_fs:
                ef = np.exp(-om * t_sub)[:, None]
                ef_th = ef * dth[None, :]
                for m in range(4):
                    c = np.zeros((M, K, 4))
                    c[:, :, m] = ef
                    cols.append(c)
                for m in range(4):
                    c = np.zeros((M, K, 4))
                    c[:, :, m] = ef_th
                    cols.append(c)

            A = np.stack(cols, axis=-1)
            Aw = np.einsum("mkij,mkjl->mkil", L_inv4, A).reshape(n_pts, len(cols))
            yw = np.einsum("mkij,mkj->mki", L_inv4, y_adj).reshape(n_pts)
            lp, _, _, _ = np.linalg.lstsq(Aw, yw, rcond=None)
            rw = yw - Aw @ lp
            pen_v = float(np.sum(pen ** 2))
            if pen_v > 0:
                rw = rw + math.sqrt(pen_v / n_pts)
            if full:
                pred = np.einsum("mkil,l->mki", A, lp)
                r_diag = float(np.sum(((y_adj - pred) / S_mk4) ** 2))
                return float(np.sum(rw ** 2)), r_diag, len(nl_p) + len(cols)
            return rw

        if is_mc:
            lb = [-0.45, -1.5, -2.5, -3.0] + ([1.0] if has_fs else [])
            ub = [0.35, 0.5, 2.5, 3.0] + ([4.0] if has_fs else [])
        elif is_dqcp:
            lb = [-0.60, -1.5, -2.5, -2.5] + ([1.0] if has_fs else [])
            ub = [-0.002, 0.5, 2.5, -0.05] + ([4.0] if has_fs else [])
        else:
            lb = [-2.5, -8.0, -8.0, 0.05] + ([1.0] if has_fs else [])
            ub = [2.5, 2.0, 8.0, 15.0] + ([4.0] if has_fs else [])
        lb, ub = np.array(lb, dtype=float), np.array(ub, dtype=float)

        best_c2, best_nl = float("inf"), None
        for _ in range(10):
            s = rng.uniform(lb * 0.35 + ub * 0.15, lb * 0.15 + ub * 0.55)
            sol = least_squares(eval_vp, np.clip(s, lb + 1e-5, ub - 1e-5), bounds=(lb, ub), method="trf", ftol=1e-9, xtol=1e-9, max_nfev=700)
            c2 = float(np.sum(sol.fun ** 2))
            if c2 < best_c2:
                best_c2, best_nl = c2, sol.x
        c2_gls, c2_diag, k_tot = eval_vp(best_nl, full=True)
        ex = {"rchi2_diag": round(c2_diag / (n_pts - k_tot), 3)}
        if has_fs:
            ex["om"] = round(float(best_nl[4]), 2)
        out[mode] = fit_stats(c2_gls, n_pts, k_tot, ex)
    return out


def main():
    rng = np.random.default_rng(20261220)
    datasets = load_all_data()

    # Check diff vs A3.txt if present
    a3_path = Path("A3.txt")
    if a3_path.exists():
        old_map = {"fig2_a": "fig2_a", "figs1_r0": "figs1_r0_1_1_2", "figs1_r1": "figs1_r1_1_7_12", "figs1_r2": "figs1_r2_7_8_1_2", "figs1_r3": "figs1_r3_7_8_3_8"}
        txt = a3_path.read_text(encoding="utf-8", errors="replace").splitlines()
        old_d, cur = {}, None
        for ln in txt:
            mh = re.match(r"^\[(\S+)\]", ln)
            if mh:
                cur = mh.group(1)
                old_d[cur] = {}
            mr = re.match(r"^\s*N=\s*(\d+):\s*(.+)$", ln)
            if mr and cur:
                old_d[cur][int(mr.group(1))] = [tuple(map(float, t.split("+-"))) for t in mr.group(2).split()]
        eb_fixes = []
        for k, ok in old_map.items():
            for idx, n in enumerate(NORBS.astype(int)):
                for j in range(16):
                    q_n, s_n = round(datasets[k]["Q"][idx, j], 5), round(datasets[k]["S"][idx, j], 5)
                    q_o, s_o = old_d[ok][n][j]
                    if abs(q_n - q_o) > 2e-5 or abs(s_n - s_o) > 2e-5:
                        eb_fixes.append(f"{k} N={n} k={j}: old={q_o:.5f}+-{s_o:.5f} -> new={q_n:.5f}+-{s_n:.5f}")
        print(f"=== 1. ERROR-BAR FIXES VS A3.txt (count={len(eb_fixes)}/640) ===")
        for item in eb_fixes:
            print(" ", item)

    print("\n=== 2. HASENBUSCH BETA_FIT WITH ODR(g_av) + BIRGE RESCALING ===")
    for _, key, label, gpair, _ in PANELS_SPEC:
        for nm in (25, 49):
            st = stage1_and_stage2_beta(datasets[key]["Q"], datasets[key]["S"], gpair, nm)
            print(f"{key:>8s} N>={nm}: {json.dumps(st)}")

    print("\n=== 3. SINGLE-PANEL LOCAL W8 (theta>=pi/4): NO-FS vs WITH-FS (omega>=1) ===")
    for _, key, _, gpair, _ in PANELS_SPEC:
        for nm in (25, 49):
            r_loc = fit_local_w8_models(datasets[key]["Q"], datasets[key]["S"], gpair, nm, rng)
            print(f"LOC_W8 {key:>8s} N>={nm}: {json.dumps(r_loc)}")

    print("\n=== 4. SINGLE-PANEL GLOBAL ALL-16-THETA SMOOTH-UV ODE ===")
    for _, key, _, gpair, _ in PANELS_SPEC:
        for nm in (25, 49):
            r_ode = fit_global_smooth_ode(datasets[key]["Q"], datasets[key]["S"], gpair, nm, rng)
            print(f"GLB_ODE {key:>8s} N>={nm}: {json.dumps(r_ode)}")

    print("\n=== 5. DEBIASED & REGULARIZED JOINT 4-PANEL GLS ON FIG. S1 (W8) ===")
    R_raw, R_reg, sm_rc2 = estimate_debiased_s1_corr(datasets)
    eigs_raw = [round(float(v), 4) for v in np.linalg.eigvalsh(R_raw)]
    eigs_reg = [round(float(v), 4) for v in np.linalg.eigvalsh(R_reg)]
    print(f"S1_N>=25_SMOOTH_RCHI2: {json.dumps(sm_rc2)} | eigs_raw={eigs_raw} -> eigs_reg={eigs_reg}")
    for nm in (25, 49):
        jr = fit_joint_s1_gls(datasets, R_reg, nm, rng)
        print(f"JOINT_S1_W8 N>={nm}: {json.dumps(jr)}")


if __name__ == "__main__":
    main()
