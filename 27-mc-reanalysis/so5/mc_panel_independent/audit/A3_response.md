1. **概要**：fig2.pdf（原路径 `fig2.pdf`） 子图高度约占页高 $87\%$，触发了 `h < 0.85 * ph` 上限过滤导致 `panel_grid=[]`。
2. **最关键的细节**：
   - 将 `find_axes_boxes` 高度上限放宽至 `0.98 * ph`（仅排除宽高同时 $>0.92$ 的整页背景框）。
   - 允许贴底边/顶边刻度（`Y0 - 0.4 <= yv <= Y1 + 0.4`）并以幺正界基准线 `q_unit` 自动校验最优主刻度对。
   - 将 `dedup_pts` 容差降至 `1e-7` 以保留极小统计误差棒，去掉图 (b) 拟合黑线的线宽硬阈值 `1.1`。
3. **可能会出问题的细节**：无已知风险，直接替换 `extract.py` 中以下 3 个函数后重跑即可。

请用以下代码替换 `extract.py` 中的 `dedup_pts`、`find_axes_boxes` 与 `analyze_panel_pair` 三个函数（其余代码保持不变）：

```python
def dedup_pts(pts, tol=1e-7):
    out = [pts[0]]
    for p in pts[1:]:
        if math.hypot(p[0] - out[-1][0], p[1] - out[-1][1]) > tol:
            out.append(p)
    return out


def find_axes_boxes(pw, ph, prims):
    cand = []
    h_segs, v_segs = [], []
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
                is_black_stroke = pr["stroke"] is not None and max(pr["stroke"]) < 0.15
                cand.append((x0, y0, x1, y1, 2 if is_black_stroke else 1))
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


def analyze_panel_pair(box_a, box_b, prims, gamma_pair, yticks_a, yticks_b):
    X0, Y0, X1, Y1 = box_a
    W, H = X1 - X0, Y1 - Y0
    g1, g2 = gamma_pair
    r_ratio = math.sin(g2 * math.pi / 2.0) / math.sin(g1 * math.pi / 2.0)
    q_unit = r_ratio
    q_mc = r_ratio ** (2 * 0.614)
    q_dqcp = r_ratio ** (2 * 0.79)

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
                if Y0 + 0.4 < yv < Y1 - 0.4:
                    cx0, cx1 = max(X0, px0), min(X1, px1)
                    if cx1 > cx0:
                        h_raw.append((yv, cx0, cx1, pr["stroke"]))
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
                if X0 - 0.5 <= xv <= X1 + 0.5 and 0.0 < vlen < 0.92 * H:
                    v_segs.append((xv, py0, py1, pr["stroke"]))

        if (
            not pr["closed"]
            and not pr["curved"]
            and 12 <= len(pts) <= 20
            and (px1 - px0) > 0.65 * W
            and all(pts[i + 1][0] > pts[i][0] + 0.1 for i in range(len(pts) - 1))
        ):
            curves.append((pts, pr["stroke"], pr["width"]))

    h_clusters = []
    for item in sorted(h_raw, key=lambda t: t[0]):
        if not h_clusters or abs(item[0] - h_clusters[-1][0][0]) > 0.2:
            h_clusters.append([item])
        else:
            h_clusters[-1].append(item)

    ref_lines = []
    for segs in h_clusters:
        ivs = sorted((a, b) for _, a, b, _ in segs)
        merged = [list(ivs[0])]
        for a, b in ivs[1:]:
            if a <= merged[-1][1] + 8.0:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        if sum(b - a for a, b in merged) > 0.55 * W:
            y_mean = sum(s[0] for s in segs) / len(segs)
            ref_lines.append((y_mean, segs[0][3]))
    ref_lines.sort(key=lambda t: -t[0])

    yt_dedup = []
    for yv in sorted(y_tick_cands):
        if not yt_dedup or abs(yv - yt_dedup[-1]) > 0.3:
            yt_dedup.append(yv)

    y_unit_pt = ref_lines[0][0] if ref_lines else None
    best_cal = None
    if len(yt_dedup) >= 2:
        for i in range(len(yt_dedup)):
            for j in range(i + 1, len(yt_dedup)):
                ay_t = (yticks_a[1] - yticks_a[0]) / (yt_dedup[j] - yt_dedup[i])
                by_t = yticks_a[0] - ay_t * yt_dedup[i]
                err = abs((ay_t * y_unit_pt + by_t) - q_unit) if y_unit_pt is not None else 0.0
                if best_cal is None or err < best_cal[0]:
                    best_cal = (err, ay_t, by_t, f"yticks(unit_err={err:.2e})")

    if best_cal is not None and best_cal[0] < 2e-3:
        _, ay, by, cal_mode = best_cal
    elif len(yt_dedup) >= 1 and y_unit_pt is not None and abs(yt_dedup[-1] - y_unit_pt) > 3.0:
        ay = (yticks_a[-1] - q_unit) / (yt_dedup[-1] - y_unit_pt)
        by = q_unit - ay * y_unit_pt
        cal_mode = "ytick_high+q_unit"
    else:
        ys_r = [rl[0] for rl in ref_lines[:3]]
        qs_r = [q_unit, q_mc, q_dqcp][: len(ys_r)]
        ym, qm = sum(ys_r) / len(ys_r), sum(qs_r) / len(qs_r)
        ay = sum((y - ym) * (q - qm) for y, q in zip(ys_r, qs_r)) / sum((y - ym) ** 2 for y in ys_r)
        by = qm - ay * ym
        cal_mode = "ref_lines_fallback"

    ref_check = []
    for y_rl, _ in ref_lines:
        q_meas = ay * y_rl + by
        da_meas = 0.5 * math.log(q_meas) / math.log(r_ratio) if q_meas > 0 else None
        ref_check.append((round(q_meas, 6), round(da_meas, 5) if da_meas else None))

    curves.sort(key=lambda c: c[0][3][1])
    q_data, dq_data = {}, {}
    eb_matched = 0
    spacing_ratio = None
    if curves and len(curves[0][0]) == 16:
        p0 = curves[0][0]
        spacing_ratio = round((p0[15][0] - p0[14][0]) / (p0[1][0] - p0[0][0]), 6)

    for idx, (pts, col, _) in enumerate(curves):
        norb = NORBS[idx] if idx < len(NORBS) else f"curve_{idx}"
        qs, dqs = [], []
        for xv, yv in pts:
            qs.append(round(ay * yv + by, 6))
            best = None
            for xs_e, ylo, yhi, col_e in v_segs:
                if abs(xs_e - xv) < 0.15 and color_dist(col_e, col) < 0.08:
                    if abs(0.5 * (ylo + yhi) - yv) < 0.15:
                        dy = 0.5 * (yhi - ylo)
                        best = dy if best is None else max(best, dy)
                    elif abs(ylo - yv) < 0.12 or abs(yhi - yv) < 0.12:
                        dy = yhi - ylo
                        best = dy if best is None else max(best, dy)
            if best is not None:
                eb_matched += 1
                dqs.append(round(abs(ay) * best, 6))
            else:
                dqs.append(None)
        q_data[norb] = qs
        dq_data[norb] = dqs

    Xb0, Yb0, Xb1, Yb1 = box_b
    Wb, Hb = Xb1 - Xb0, Yb1 - Yb0
    y_zero_b, x_unit_b = None, None
    yt_b_cands, xt_b_cands = [], []
    fit_curve_b = None
    for pr in prims:
        pts = dedup_pts(pr["pts"])
        if len(pts) < 2:
            continue
        xs, ys = [p[0] for p in pts], [p[1] for p in pts]
        px0, px1, py0, py1 = min(xs), max(xs), min(ys), max(ys)
        if px1 < Xb0 - 3 or px0 > Xb1 + 3 or py1 < Yb0 - 3 or py0 > Yb1 + 3:
            continue
        if len(pts) == 2 and not pr["curved"]:
            if abs(pts[0][1] - pts[1][1]) < 0.04:
                yv = 0.5 * (pts[0][1] + pts[1][1])
                if Yb0 + 0.4 < yv < Yb1 - 0.4 and (min(Xb1, px1) - max(Xb0, px0)) > 0.7 * Wb and not pr["dashed"]:
                    y_zero_b = yv
                elif (
                    not pr["dashed"]
                    and pr["stroke"] is not None
                    and max(pr["stroke"]) < 0.15
                    and 0.4 <= (px1 - px0) <= 10.0
                    and px0 <= Xb0 + 0.4
                    and px1 >= Xb0 - 0.4
                    and Yb0 - 0.4 <= yv <= Yb1 + 0.4
                ):
                    yt_b_cands.append(yv)
            elif abs(pts[0][0] - pts[1][0]) < 0.04:
                xv = 0.5 * (pts[0][0] + pts[1][0])
                if Xb0 + 0.4 < xv < Xb1 - 0.4 and (min(Yb1, py1) - max(Yb0, py0)) > 0.7 * Hb and pr["dashed"]:
                    x_unit_b = xv
                elif (
                    not pr["dashed"]
                    and pr["stroke"] is not None
                    and max(pr["stroke"]) < 0.15
                    and 0.4 <= (py1 - py0) <= 10.0
                    and py0 <= Yb0 + 0.4
                    and py1 >= Yb0 - 0.4
                    and Xb0 - 0.4 <= xv <= Xb1 + 0.4
                ):
                    xt_b_cands.append(xv)
        if (
            not pr["closed"]
            and not pr["curved"]
            and 12 <= len(pts) <= 18
            and pr["stroke"] is not None
            and max(pr["stroke"]) < 0.15
        ):
            if fit_curve_b is None or pr["width"] > fit_curve_b[1]:
                fit_curve_b = (pts, pr["width"])

    beta_b_compare = []
    if y_zero_b is not None and x_unit_b is not None and fit_curve_b is not None:
        yt_b = []
        for yv in sorted(yt_b_cands):
            if not yt_b or abs(yv - yt_b[-1]) > 0.3:
                yt_b.append(yv)
        ay_b = None
        if max(yticks_b) > 0:
            pos_ticks = [yv for yv in yt_b if yv > y_zero_b + 2.0]
            if pos_ticks:
                ay_b = max(yticks_b) / (pos_ticks[-1] - y_zero_b)
        if ay_b is None:
            neg_ticks = [yv for yv in yt_b if yv < y_zero_b - 2.0]
            if neg_ticks:
                ay_b = min(yticks_b) / (neg_ticks[0] - y_zero_b)
        x_zero_b = min(xt_b_cands) if (xt_b_cands and min(xt_b_cands) - Xb0 < 0.15 * Wb) else Xb0
        ax_b = (1.0 - q_unit) / (x_unit_b - x_zero_b)
        b_pts = list(fit_curve_b[0])
        if b_pts[0][0] > b_pts[-1][0]:
            b_pts.reverse()
        if ay_b is not None and len(b_pts) == 16 and len(curves) == 8:
            for k in range(16):
                g_plotted = round(ax_b * (b_pts[k][0] - x_zero_b), 5)
                beta_plotted = round(ay_b * (b_pts[k][1] - y_zero_b), 5)
                recomp = wls_beta_fit(q_data, dq_data, k, min_norb=25)
                beta_b_compare.append({"k": k, "plotted": [g_plotted, beta_plotted], "recomp": recomp})

    return {
        "cal_mode": cal_mode,
        "q_unit_exact": round(q_unit, 6),
        "ref_lines_Q_and_DeltaA": ref_check,
        "x_last_step_ratio_expect_0.9375": spacing_ratio,
        "n_curves": len(curves),
        "curve_lens": [len(c[0]) for c in curves],
        "errorbars_matched_of_128": eb_matched,
        "Q": q_data,
        "dQ": dq_data,
        "panel_b_fit25_check_sample": beta_b_compare[::3] + (beta_b_compare[-1:] if beta_b_compare else []),
    }
```

