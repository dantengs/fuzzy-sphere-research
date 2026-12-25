import json
import math
from collections import defaultdict
from pathlib import Path

import fitz
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2_dist

PANELS_SPEC = [
    ("fig2.pdf", "fig2_a", (7 / 8, 3 / 8), [0.5, 0.9]),
    ("figs1.pdf", "figs1_r0", (1.0, 1 / 2), [0.5, 0.9]),
    ("figs1.pdf", "figs1_r1", (1.0, 7 / 12), [0.6, 0.9]),
    ("figs1.pdf", "figs1_r2", (7 / 8, 1 / 2), [0.5, 0.9]),
    ("figs1.pdf", "figs1_r3", (7 / 8, 3 / 8), [0.4, 0.9]),
]
S1_KEYS = ["figs1_r0", "figs1_r1", "figs1_r2", "figs1_r3"]
NORBS = np.array([7, 13, 25, 49, 69, 97, 137, 193], dtype=float)
ELLS = np.sqrt(NORBS)
T_ALL = np.log(ELLS / math.sqrt(193.0))
THETAS = np.array([k * math.pi / 32.0 for k in range(1, 16)] + [255.0 * math.pi / 512.0])
TH_NORM = 2.0 * (THETAS - THETAS[0]) / (THETAS[-1] - THETAS[0]) - 1.0
CHEB5 = np.polynomial.chebyshev.chebvander(TH_NORM, 4)
DELTA_PHI_MC = 0.613735


def resolve_pdf(fname: str) -> Path:
    p = Path(fname)
    if p.exists():
        return p
    return Path(__file__).resolve().parent.parent / fname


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
                cand.append((x0, y0, x1, y1, 2 if (pr["stroke"] and max(pr["stroke"]) < 0.15) else 1))
        if len(pts) == 2 and not pr["curved"] and pr["stroke"] and max(pr["stroke"]) < 0.15 and not pr["dashed"]:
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
                if not pr["dashed"] and pr["stroke"] and max(pr["stroke"]) < 0.15 and 0.4 <= seg_len <= 10.0 and px0 <= X0 + 0.4 and px1 >= X0 - 0.4 and Y0 - 0.4 <= yv <= Y1 + 0.4:
                    y_tick_cands.append(yv)
            elif abs(pts[0][0] - pts[1][0]) < 0.04:
                xv = 0.5 * (pts[0][0] + pts[1][0])
                vlen = py1 - py0
                if X0 - 0.5 <= xv <= X1 + 0.5 and 0.0 < vlen < 0.92 * H and pr["stroke"]:
                    is_xtick = max(pr["stroke"]) < 0.15 and (abs(py0 - Y0) < 0.25 or abs(py1 - Y1) < 0.25) and vlen <= 9.0
                    if not is_xtick:
                        v_segs.append((xv, py0, py1, pr["stroke"]))
        if not pr["closed"] and not pr["curved"] and len(pts) == 16 and (px1 - px0) > 0.65 * W and all(pts[i + 1][0] > pts[i][0] + 0.1 for i in range(15)):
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

    by_col = defaultdict(list)
    for xv, ylo, yhi, col in v_segs:
        by_col[tuple(round(c, 4) for c in col)].append((xv, ylo, yhi, col))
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
                cd = max(abs(a - b) for a, b in zip(col_e, col))
                if abs(xs_e - xv) < 0.20 and cd < 0.03 and (ylo - 0.15 <= yv <= yhi + 0.15):
                    asym = abs(0.5 * (ylo + yhi) - yv)
                    cands.append((round(cd, 4), asym, ylo, yhi))
            cands.sort(key=lambda t: (t[0], t[1]))
            _, asym, ylo, yhi = cands[0]
            S_mat[idx, k] = abs(ay) * (0.5 * (yhi - ylo) if asym < 0.2 else max(yhi - yv, yv - ylo))
    return Q_mat, S_mat


def load_all_data():
    cache = {}
    for fname in ("fig2.pdf", "figs1.pdf"):
        pw, ph, prims = extract_pdf_prims(resolve_pdf(fname))
        cache[fname] = (prims, find_axes_boxes(pw, ph, prims))
    row_idx_map = {"fig2_a": 0, "figs1_r0": 0, "figs1_r1": 1, "figs1_r2": 2, "figs1_r3": 3}
    datasets = {}
    for fname, key, gpair, yta in PANELS_SPEC:
        prims, rows = cache[fname]
        Q, S = extract_panel_a(rows[row_idx_map[key]][0], prims, gpair, yta)
        datasets[key] = {"gpair": gpair, "Q": Q, "S": S}
    return datasets


def estimate_debiased_s1_corr(datasets):
    mask = NORBS >= 25
    t_sub = T_ALL[mask]
    t_n = 2.0 * (t_sub - t_sub.min()) / (t_sub.max() - t_sub.min()) - 1.0
    B = np.kron(np.polynomial.chebyshev.chebvander(t_n, 2), np.polynomial.chebyshev.chebvander(TH_NORM, 5))
    Z = []
    for k in S1_KEYS:
        Q = datasets[k]["Q"][mask, :].ravel()
        S = datasets[k]["S"][mask, :].ravel()
        coef, _, _, _ = np.linalg.lstsq(B / S[:, None], Q / S, rcond=None)
        Z.append((Q - B @ coef) / S)
    Z = np.array(Z)
    cov = Z @ Z.T
    d = np.sqrt(np.diag(cov))
    return 0.95 * (cov / np.outer(d, d)) + 0.05 * np.eye(4)


# ============================================================================
# Fixed Pole-Free Riccati CFP Flow + Exact Golub-Pereyra Analytical Jacobian
# ============================================================================
def cfp_flow_and_derivs(nl_p, tx, x, has_fs: bool):
    # nl_p = [p0, p1, p2, kappa] or [p0, p1, p2, kappa, omega], with beta0 = 1.0
    k_nl = len(nl_p)
    der = np.eye(k_nl)
    p0, p1, p2, kap = nl_p[0], nl_p[1], nl_p[2], nl_p[3]
    P = p0 + p1 * x + p2 * (x * x)
    dP = der[0][None, :] + x[:, None] * der[1][None, :] + (x * x)[:, None] * der[2][None, :]

    A = 1.0 / math.sqrt(kap)
    H = math.sqrt(kap)
    dA = (-0.5 * A / kap) * der[3]
    dH = (0.5 * H / kap) * der[3]

    theta0 = np.arctan(P / A)
    phi = theta0 - H * tx
    margin = (0.5 * math.pi) - phi
    dmargin = tx[:, None] * dH[None, :] - (A * dP - P[:, None] * dA[None, :]) / ((A * A + P * P)[:, None])

    safe_mask = margin > 1e-5
    tan_v = np.tan(0.5 * math.pi - np.maximum(margin, 1e-5))
    z = A * tan_v
    dz = tan_v[:, None] * dA[None, :] - (A * (1.0 + tan_v * tan_v) * safe_mask)[:, None] * dmargin

    pen = 1e6 * np.minimum(margin - 1e-5, 0.0)
    Jpen = 1e6 * (margin < 1e-5)[:, None] * dmargin
    return z, dz, margin, pen, Jpen


def refit_joint_cfp(datasets, R_reg, n_min: int, has_fs: bool, seed_id: int):
    mask = NORBS >= n_min
    t_sub = T_ALL[mask]
    dth = THETAS[7:16] - THETAS[15]
    tx, x = map(np.ravel, np.meshgrid(t_sub, dth, indexing="ij"))
    n_cells = len(tx)

    Q_cm = np.array([datasets[k]["Q"][mask, 7:16].ravel() for k in S1_KEYS]).T  # (n_cells, 4)
    S_cm = np.array([datasets[k]["S"][mask, 7:16].ravel() for k in S1_KEYS]).T
    L_R_inv = np.linalg.inv(np.linalg.cholesky(R_reg))
    W = L_R_inv[None, :, :] / S_cm[:, None, :]  # (n_cells, 4, 4)
    yw = (W @ Q_cm[:, :, None]).ravel()

    base = [("q", i) for i in range(4)] + [("a", i) for i in range(4)] + [("d", i) for i in range(4)]
    if has_fs:
        base += [("C", i) for i in range(4)] + [("D", i) for i in range(4)]
    col_panels = [p for _, p in base]
    n_lin = len(base)
    colors = W[:, :, col_panels]  # (n_cells, 4, n_lin)

    k_nl = 5 if has_fs else 4
    der = np.eye(k_nl)

    def eval_fun(nl_p):
        z, dz, margin, pen, Jpen = cfp_flow_and_derivs(nl_p, tx, x, has_fs)
        terms = {"q": np.ones_like(z), "a": -z, "d": z * z}
        dterms = {"q": np.zeros_like(dz), "a": -dz, "d": (2.0 * z)[:, None] * dz}
        if has_fs:
            F = np.exp(-tx * nl_p[4])
            terms["C"] = F
            terms["D"] = F * x
            dterms["C"] = (-tx * F)[:, None] * der[4][None, :]
            dterms["D"] = (-tx * F * x)[:, None] * der[4][None, :]

        T = np.stack([terms[s] for s, _ in base], axis=1)
        dT = np.stack([dterms[s] for s, _ in base], axis=1)
        A = (colors * T[:, None, :]).reshape(-1, n_lin)
        dA = (colors[:, :, :, None] * dT[:, None, :, :]).reshape(-1, n_lin, k_nl)

        U, s, Vt = np.linalg.svd(A, full_matrices=False)
        keep = s > np.finfo(float).eps * max(A.shape) * s[0]
        pinv = (Vt[keep].T / s[keep]) @ U[:, keep].T
        co = pinv @ yw
        res = A @ co - yw
        h = np.einsum("nlk,l->nk", dA, co)
        J = h - A @ (pinv @ h) - pinv.T @ np.einsum("nlk,n->lk", dA, res)
        return res, J, pen, Jpen, co, float(np.min(margin)), int(np.sum(keep)) == n_lin

    lb = np.array([-2.5, -8.0, -8.0, 0.05] + ([1.0] if has_fs else []), dtype=float)
    ub = np.array([2.5, 2.0, 8.0, 15.0] + ([4.0] if has_fs else []), dtype=float)

    # Fit quadratic baseline to r3 N=193 to anchor multi-start seeds + pole-safe backoff
    poly_v = np.vander(dth, 3, increasing=True)
    w193 = datasets["figs1_r3"]["S"][-1, 7:16]
    g193 = 1.0 - datasets["figs1_r3"]["Q"][-1, 7:16]
    r_r3 = math.sin(3 * math.pi / 16) / math.sin(7 * math.pi / 16)
    g_mc_r3 = 1.0 - r_r3 ** (2 * DELTA_PHI_MC)
    c_base, _, _, _ = np.linalg.lstsq(poly_v / w193[:, None], g193 / w193, rcond=None)
    c_base[0] -= g_mc_r3

    rng = np.random.default_rng(seed_id)
    starts = []
    for j in range(32):
        c = c_base * (6.0 if j == 0 else rng.uniform(2.0, 18.0))
        if j > 0:
            c += rng.uniform(-1.0, 1.0, 3) * np.array([0.28, 0.95, 1.05])
        kap = 0.3 if j == 0 else math.exp(rng.uniform(-2.95, 2.3))
        vec = [c[0], c[1], c[2], kap] + ([2.0 if j == 0 else rng.uniform(1.05, 3.95)] if has_fs else [])
        par = np.clip(vec, lb + 1e-7, ub - 1e-7)
        for _ in range(40):
            P_init = poly_v @ par[:3]
            ang = np.arctan(P_init * math.sqrt(par[3])) - math.sqrt(par[3]) * t_sub[0]
            if float(np.max(ang)) < 0.5 * math.pi - 0.08:
                break
            if par[3] > 0.0505:
                par[3] = max(0.05001, par[3] * 0.6)
            else:
                par[:3] *= 0.75
        starts.append(par)

    # Finite-difference Jacobian verification on first pole-free start
    r0_fd, J0_an, p0_fd, _, _, _, _ = eval_fun(starts[0])
    assert np.max(np.abs(p0_fd)) == 0.0
    eps_fd = 1e-6
    J0_num = np.column_stack([
        (eval_fun(starts[0] + eps_fd * der[col])[0] - eval_fun(starts[0] - eps_fd * der[col])[0]) / (2 * eps_fd)
        for col in range(k_nl)
    ])
    jac_rel_err = float(np.max(np.linalg.norm(J0_num - J0_an, axis=0) / np.maximum(np.linalg.norm(J0_an, axis=0), 1.0)))
    assert jac_rel_err < 1e-4, f"Jacobian mismatch: {jac_rel_err}"

    valid_sols = []
    for s0 in starts:
        cache = {}

        def f_both(x):
            key_x = x.tobytes()
            if key_x not in cache:
                res, J, pen, Jpen, _, _, _ = eval_fun(x)
                cache[key_x] = (np.concatenate([res, pen]), np.vstack([J, Jpen]))
            return cache[key_x]

        sol = least_squares(
            lambda x: f_both(x)[0], s0, jac=lambda x: f_both(x)[1],
            bounds=(lb, ub), method="trf", x_scale="jac",
            ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=2200,
        )
        res, _, pen, _, co, p_margin, full_rk = eval_fun(sol.x)
        if sol.success and float(np.max(np.abs(pen))) == 0.0 and full_rk:
            valid_sols.append((float(res @ res), sol.x, co, p_margin))

    valid_sols.sort(key=lambda t: t[0])
    best_chi2, best_x, best_co, best_margin = valid_sols[0]
    n_rep = sum(1 for c2, _, _, _ in valid_sols if abs(c2 - best_chi2) < 1e-3)

    # Independent DOP853 + direct R_reg linear solve verification
    P_opt = best_x[0] + best_x[1] * dth + best_x[2] * (dth ** 2)
    ivp = solve_ivp(
        lambda _, v: -1.0 - best_x[3] * v * v,
        (0.0, float(t_sub[0])), P_opt, t_eval=t_sub[::-1],
        method="DOP853", rtol=1e-12, atol=1e-14,
    )
    Z_ivp = ivp.y.T[::-1]  # (M, 9)
    fac = np.exp(-t_sub[:, None] * (best_x[4] if has_fs else 0.0))
    est4 = []
    for m_idx in range(4):
        qm = best_co[m_idx] - best_co[4 + m_idx] * Z_ivp + best_co[8 + m_idx] * (Z_ivp ** 2)
        if has_fs:
            qm = qm + fac * (best_co[12 + m_idx] + best_co[16 + m_idx] * dth[None, :])
        est4.append(qm)
    e_std = ((np.array(est4) - np.array([datasets[k]["Q"][mask, 7:16] for k in S1_KEYS]))
             / np.array([datasets[k]["S"][mask, 7:16] for k in S1_KEYS])).reshape(4, -1)
    chi2_dop853 = float(np.sum(e_std * np.linalg.solve(R_reg, e_std)))

    k_tot = k_nl + n_lin
    dof = 4 * n_cells - k_tot
    names_nl = ["p0", "p1", "p2", "kappa"] + (["omega"] if has_fs else [])
    bnds = [
        nm + sg for nm, frac in zip(names_nl, (best_x - lb) / (ub - lb))
        for sg, hit in (("-", frac <= 1e-5), ("+", frac >= 1.0 - 1e-5)) if hit
    ]
    return {
        "n": 4 * n_cells, "k": k_tot, "dof": dof,
        "chi2": round(best_chi2, 6), "chi2_DOP853": round(chi2_dop853, 6),
        "rchi2": round(best_chi2 / dof, 4),
        "p": round(float(chi2_dist.sf(best_chi2, dof)), 6),
        "aic": round(best_chi2 + 2 * k_tot, 4),
        "nl_params": {nm: round(float(val), 6) for nm, val in zip(names_nl, best_x)},
        "boundary": bnds, "pole_margin": round(best_margin, 4),
        "jac_fd_rel_err": float(f"{jac_rel_err:.2e}"),
        "repeats": f"{n_rep}/{len(valid_sols)}/{len(starts)}",
    }


# ============================================================================
# Fixed Global ODE_CFP_FS(12p) with Exact RK4 Tangent Sensitivity Jacobian
# ============================================================================
def rk4_cfp_with_sens(U, t_sub, g0, gi, k0, n_steps=16):
    M, K = len(t_sub), len(U)
    # State components per (i, j): [G, dG/dU, dG/dg0, dG/dgi, dG/dk0]
    G = np.broadcast_to(U[None, :], (M, K)).copy()
    S_u = np.ones((M, K), dtype=float)
    S_g0 = np.zeros((M, K), dtype=float)
    S_gi = np.zeros((M, K), dtype=float)
    S_k0 = np.zeros((M, K), dtype=float)
    guard = np.zeros((M, K), dtype=float)
    dt = (t_sub / float(n_steps))[:, None]
    g_min, g_max = float(np.min(G)), float(np.max(G))

    def rhs(u, su, sg0, sgi, sk0):
        v = u - g0
        f = v * v + gi * gi
        b = -k0 * u * f
        J = -k0 * (f + 2.0 * u * v)
        return b, J * su, J * sg0 + 2.0 * k0 * u * v, J * sgi - 2.0 * k0 * u * gi, J * sk0 - u * f

    def clamp_state(u, su, sg0, sgi, sk0):
        nonlocal g_min, g_max
        g_min = min(g_min, float(np.min(u)))
        g_max = max(g_max, float(np.max(u)))
        uc = np.clip(u, -0.3, 1.5)
        viol = u - uc
        mask = np.abs(viol) > np.abs(guard)
        guard[mask] = viol[mask]
        in_b = (u >= -0.3) & (u <= 1.5)
        return uc, su * in_b, sg0 * in_b, sgi * in_b, sk0 * in_b

    for _ in range(n_steps):
        k1 = rhs(G, S_u, S_g0, S_gi, S_k0)
        s2 = clamp_state(G + 0.5 * dt * k1[0], S_u + 0.5 * dt * k1[1], S_g0 + 0.5 * dt * k1[2], S_gi + 0.5 * dt * k1[3], S_k0 + 0.5 * dt * k1[4])
        k2 = rhs(*s2)
        s3 = clamp_state(G + 0.5 * dt * k2[0], S_u + 0.5 * dt * k2[1], S_g0 + 0.5 * dt * k2[2], S_gi + 0.5 * dt * k2[3], S_k0 + 0.5 * dt * k2[4])
        k3 = rhs(*s3)
        s4 = clamp_state(G + dt * k3[0], S_u + dt * k3[1], S_g0 + dt * k3[2], S_gi + dt * k3[3], S_k0 + dt * k3[4])
        k4 = rhs(*s4)
        G, S_u, S_g0, S_gi, S_k0 = clamp_state(
            G + (dt / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]),
            S_u + (dt / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]),
            S_g0 + (dt / 6.0) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]),
            S_gi + (dt / 6.0) * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3]),
            S_k0 + (dt / 6.0) * (k1[4] + 2 * k2[4] + 2 * k3[4] + k4[4]),
        )
    return G, S_u, S_g0, S_gi, S_k0, guard, g_min, g_max


def refit_ode_cfp_fs(dataset, n_min: int, seed_id: int):
    mask = NORBS >= n_min
    Q_sub, S_sub, t_sub = dataset["Q"][mask, :], dataset["S"][mask, :], T_ALL[mask]
    G_obs, E_obs = (1.0 - Q_sub).ravel(), S_sub.ravel()
    M = len(t_sub)
    B_tile = np.tile(CHEB5, (M, 1))
    tx = np.repeat(t_sub, 16)

    r0 = math.sin(dataset["gpair"][1] * math.pi / 2) / math.sin(dataset["gpair"][0] * math.pi / 2)
    g_mc = 1.0 - r0 ** (2 * DELTA_PHI_MC)
    g193 = 1.0 - Q_sub[-1, :]
    alpha_c, _, _, _ = np.linalg.lstsq(CHEB5 / S_sub[-1, :, None], g193 / S_sub[-1, :], rcond=None)
    span = np.array([0.15, 0.20, 0.15, 0.10, 0.10])

    # Parameter order: [u0..u4, g0, gi, k0, c0, c1, c2, omega]
    names = ["u0", "u1", "u2", "u3", "u4", "g0", "gi", "k0", "c0", "c1", "c2", "omega"]
    lb = np.concatenate([alpha_c - span, [0.10, 0.03, 0.05, -0.4, -1.5, -2.0, 1.0]])
    ub = np.concatenate([alpha_c + span, [0.85, 0.60, 25.0, 0.4, 1.5, 2.0, 4.0]])

    def eval_ode(a):
        U = CHEB5 @ a[:5]
        G, Su, Sg0, Sgi, Sk0, guard, gmin, gmax = rk4_cfp_with_sens(U, t_sub, a[5], a[6], a[7], 16)
        w = B_tile @ a[:5]
        c0, c1, c2, om = a[8], a[9], a[10], a[11]
        F = np.exp(-tx * om)
        f_fs = F * (c0 + c1 * w + c2 * w * w)
        pred = G.ravel() + f_fs

        J = np.zeros((len(G_obs), 12), dtype=float)
        J[:, :5] = (Su.ravel() + F * (c1 + 2.0 * c2 * w))[:, None] * B_tile
        J[:, 5] = Sg0.ravel()
        J[:, 6] = Sgi.ravel()
        J[:, 7] = Sk0.ravel()
        J[:, 8:] = np.column_stack([F, F * w, F * w * w, -tx * f_fs])

        res = (pred - G_obs) / E_obs
        J /= E_obs[:, None]
        pen = 1e5 * guard.ravel()
        return res, J, pen, gmin, gmax

    rng = np.random.default_rng(seed_id)
    starts = []
    for j in range(24):
        u_s = alpha_c if j == 0 else alpha_c + rng.uniform(-0.25, 0.25, 5) * span
        g0_s = g_mc if j == 0 else rng.uniform(0.12, 0.80)
        gi_s = 0.15 if j == 0 else rng.uniform(0.04, 0.42)
        k0_s = 2.0 if j == 0 else math.exp(rng.uniform(-1.5, 2.7))  # up to ~14.9, covering k0~9.84
        cs = np.zeros(3) if j == 0 else rng.uniform(-0.005, 0.005, 3)
        om_s = 2.0 if j == 0 else rng.uniform(1.05, 3.95)
        starts.append(np.clip(np.concatenate([u_s, [g0_s, gi_s, k0_s], cs, [om_s]]), lb + 1e-7, ub - 1e-7))

    r0_fd, J0_an, p0_fd, _, _ = eval_ode(starts[0])
    assert np.max(np.abs(p0_fd)) == 0.0
    eps_fd = 1e-6
    eye12 = np.eye(12)
    J0_num = np.column_stack([
        (eval_ode(starts[0] + eps_fd * eye12[c])[0] - eval_ode(starts[0] - eps_fd * eye12[c])[0]) / (2 * eps_fd)
        for c in range(12)
    ])
    jac_rel_err = float(np.max(np.linalg.norm(J0_num - J0_an, axis=0) / np.maximum(np.linalg.norm(J0_an, axis=0), 1.0)))
    assert jac_rel_err < 1e-4, f"ODE Jacobian mismatch: {jac_rel_err}"

    valid_sols = []
    for s0 in starts:
        def f_res(x):
            res, _, pen, _, _ = eval_ode(x)
            return res if float(np.max(np.abs(pen))) == 0.0 else res + pen

        sol = least_squares(
            f_res, s0, jac=lambda x: eval_ode(x)[1],
            bounds=(lb, ub), method="trf", x_scale="jac",
            ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=2000,
        )
        res, _, pen, gmin, gmax = eval_ode(sol.x)
        if sol.success and float(np.max(np.abs(pen))) == 0.0:
            valid_sols.append((float(res @ res), sol.x, gmin, gmax))

    valid_sols.sort(key=lambda t: t[0])
    best_chi2, best_x, gmin, gmax = valid_sols[0]
    n_rep = sum(1 for c2, _, _, _ in valid_sols if abs(c2 - best_chi2) < 1e-3)

    # Independent DOP853 verification
    U_opt = CHEB5 @ best_x[:5]
    ivp = solve_ivp(
        lambda _, G: -best_x[7] * G * ((G - best_x[5]) ** 2 + best_x[6] ** 2),
        (0.0, float(t_sub[0])), U_opt, t_eval=t_sub[::-1],
        method="DOP853", rtol=1e-12, atol=1e-14,
    )
    G_ivp = ivp.y.T[::-1]
    fs_ivp = np.exp(-t_sub[:, None] * best_x[11]) * (best_x[8] + best_x[9] * U_opt + best_x[10] * (U_opt ** 2))[None, :]
    chi2_dop853 = float(np.sum(((1.0 - (G_ivp + fs_ivp) - Q_sub) / S_sub) ** 2))

    dof = len(G_obs) - 12
    bnds = [
        nm + sg for nm, frac in zip(names, (best_x - lb) / (ub - lb))
        for sg, hit in (("-", frac <= 1e-5), ("+", frac >= 1.0 - 1e-5)) if hit
    ]
    return {
        "n": len(G_obs), "k": 12, "dof": dof,
        "chi2": round(best_chi2, 6), "chi2_DOP853": round(chi2_dop853, 6),
        "rchi2": round(best_chi2 / dof, 4),
        "p": float(f"{chi2_dist.sf(best_chi2, dof):.3e}"),
        "aic": round(best_chi2 + 24.0, 4),
        "key_params": {k: round(float(best_x[names.index(k)]), 6) for k in ("g0", "gi", "k0", "c0", "c1", "c2", "omega")},
        "boundary": bnds, "RK4_G_range": [round(gmin, 4), round(gmax, 4)],
        "jac_fd_rel_err": float(f"{jac_rel_err:.2e}"),
        "repeats": f"{n_rep}/{len(valid_sols)}/{len(starts)}",
    }


def main():
    datasets = load_all_data()
    R_reg = estimate_debiased_s1_corr(datasets)

    items = [
        ("Joint_CFP_FS   | all_S1   | Nmin=25 (old fit_v2=419.49)", refit_joint_cfp(datasets, R_reg, 25, True, 20261221)),
        ("Joint_CFP_noFS | all_S1   | Nmin=25 (old fit_v2=3864.34)", refit_joint_cfp(datasets, R_reg, 25, False, 20261222)),
        ("Joint_CFP_noFS | all_S1   | Nmin=49 (old fit_v2=1814.24)", refit_joint_cfp(datasets, R_reg, 49, False, 20261223)),
        ("ODE_CFP_FS(12p)| figs1_r0 | Nmin=25 (old fit_v2=259.75)", refit_ode_cfp_fs(datasets["figs1_r0"], 25, 20261224)),
    ]
    for title, res in items:
        print(f"=== {title} ===")
        print(" ", json.dumps(res))


if __name__ == "__main__":
    main()

