1. **概要**：A3.txt（原路径 `A3.txt`） 标定误差 $\le 6.5\times 10^{-8}$ 且 640 组误差棒全匹配，现给第 2 步独立拟合代码，待返回结果后下结论。
2. **最关键的细节**：
   - 交叉校验发现 fig2.pdf（原路径 `fig2.pdf`） 与 figs1.pdf（原路径 `figs1.pdf`） 第 4 行的 $Q_{7/8,3/8}$ 前 15 个 $\theta$ 点完全一致，仅第 16 点（$\theta=255\pi/512$）在 $N_{\mathrm{orb}}=25,49$ 处存在微小统计更新差异。
   - 第 2 步代码对 5 个子图独立运行三套定量判据：① 多红外窗口（$N_{\min}\in\{13,25,49,69,97\}$）加权 $\beta_{\bar g}^{\mathrm{fit}}$ 与成对差分 $\beta_{\bar g}^{\mathrm{fd}}$ 零点显著性及跨尺寸持续性；② $\beta_{\bar g}(\bar g)$ 三次正规形（判别式 $\Delta=c_2^2-4c_1c_3$ 复/实根显著性）、慢流区二次峰值 $\beta_{\max}$ 与幺正区线性外推；③ 固定 $\theta$ 下自发破缺幂律流 $\bar g(\ell)=A\ell^u$ 与共形不动点外推 $Q(\ell)=Q_\infty-C\ell^{-\omega}$ 的 $\Delta\chi^2=\Delta\mathrm{AIC}$ 及有效标度维数 $\Delta_A^{\mathrm{eff}}$ 一致性对比。
3. **可能会出问题的细节**：
   - 小尺寸（$N_{\mathrm{orb}}=25,49$）误差极小、在加权拟合中权重占比逾 $85\%$，代码已同步输出移动 $N_{\min}$ 窗口及 Birge 误差重标定结果以防权重偏置。

请在当前目录只读运行以下 **第 2 步（独立重整化群与有限尺寸标度拟合）** Python 脚本（仅依赖标准库，直接读取 A3.txt（原路径 `A3.txt`）），并将输出返回：

```python
import math
import re
from pathlib import Path

PANEL_META = {
    "fig2_a": ("Fig2(a) Q_{7/8,3/8}", 7 / 8, 3 / 8),
    "figs1_r0_1_1_2": ("FigS1(r0) Q_{1,1/2}", 1.0, 1 / 2),
    "figs1_r1_1_7_12": ("FigS1(r1) Q_{1,7/12}", 1.0, 7 / 12),
    "figs1_r2_7_8_1_2": ("FigS1(r2) Q_{7/8,1/2}", 7 / 8, 1 / 2),
    "figs1_r3_7_8_3_8": ("FigS1(r3) Q_{7/8,3/8}", 7 / 8, 3 / 8),
}
NORBS = [7, 13, 25, 49, 69, 97, 137, 193]
PAIRS = [(7, 13), (13, 25), (25, 49), (49, 97), (69, 137), (97, 193)]
THETAS = [k * math.pi / 32.0 for k in range(1, 16)] + [255.0 * math.pi / 512.0]
THETA_LABELS = [f"{k}pi/32" for k in range(1, 16)] + ["255pi/512"]


def parse_a3(path: Path):
    data = {}
    cur = None
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        mh = re.match(r"^\[(\S+)\]", line)
        if mh:
            cur = mh.group(1)
            data[cur] = {"Q": {}, "dQ": {}}
            continue
        mr = re.match(r"^\s*N=\s*(\d+):\s*(.+)$", line)
        if mr and cur:
            n = int(mr.group(1))
            qs, dqs = [], []
            for tok in mr.group(2).split():
                q_s, dq_s = tok.split("+-")
                qs.append(float(q_s))
                dqs.append(float(dq_s))
            data[cur]["Q"][n] = qs
            data[cur]["dQ"][n] = dqs
    return data


def invert_mat(mat):
    p = len(mat)
    aug = [list(map(float, mat[i])) + [1.0 if i == j else 0.0 for j in range(p)] for i in range(p)]
    for col in range(p):
        piv = max(range(col, p), key=lambda r: abs(aug[r][col]))
        if abs(aug[piv][col]) < 1e-18:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        div = aug[col][col]
        for j in range(2 * p):
            aug[col][j] /= div
        for r in range(p):
            if r != col:
                fac = aug[r][col]
                for j in range(2 * p):
                    aug[r][j] -= fac * aug[col][j]
    return [row[p:] for row in aug]


def wls_solve(X, y, sigma):
    m, p = len(y), len(X[0])
    w = [1.0 / (s * s) for s in sigma]
    M = [[sum(w[i] * X[i][a] * X[i][b] for i in range(m)) for b in range(p)] for a in range(p)]
    rhs = [sum(w[i] * X[i][a] * y[i] for i in range(m)) for a in range(p)]
    cov = invert_mat(M)
    if cov is None:
        return None
    beta = [sum(cov[a][b] * rhs[b] for b in range(p)) for a in range(p)]
    chi2 = sum(w[i] * (y[i] - sum(X[i][a] * beta[a] for a in range(p))) ** 2 for i in range(m))
    dof = max(1, m - p)
    se = [math.sqrt(max(0.0, cov[a][a])) for a in range(p)]
    birge = math.sqrt(max(1.0, chi2 / dof))
    se_birge = [s * birge for s in se]
    return {"beta": beta, "se": se, "se_birge": se_birge, "cov": cov, "chi2": chi2, "dof": dof}


def compute_window_betas(Q, dQ, n_min):
    ns = [n for n in NORBS if n >= n_min]
    xs = [[1.0, 0.5 * math.log(n)] for n in ns]
    out = []
    for k in range(16):
        gs = [1.0 - Q[n][k] for n in ns]
        ys = [math.log(g) for g in gs]
        sigs = [dQ[n][k] / g for n, g in zip(ns, gs)]
        fit = wls_solve(xs, ys, sigs)
        g_av = 0.5 * (gs[0] + gs[-1])
        u, se_u, se_ub = fit["beta"][1], fit["se"][1], fit["se_birge"][1]
        b_val = u * g_av
        b_se = se_u * g_av
        b_seb = se_ub * g_av
        out.append({
            "k": k, "g_av": g_av, "u": u, "beta": b_val,
            "se": b_se, "se_birge": b_seb,
            "z": b_val / b_se, "z_birge": b_val / b_seb,
            "chi2_dof": fit["chi2"] / fit["dof"],
        })
    return out


def compute_pairwise_fd(Q, dQ, n1, n2):
    dlnl = 0.5 * math.log(n2 / n1)
    out = []
    for k in range(16):
        g1, g2 = 1.0 - Q[n1][k], 1.0 - Q[n2][k]
        gav = 0.5 * (g1 + g2)
        bfd = (g2 - g1) / dlnl
        se = math.hypot(dQ[n1][k], dQ[n2][k]) / dlnl
        out.append({"k": k, "g_av": gav, "beta": bfd, "se": se, "z": bfd / se})
    return out


def fit_ssb_powerlaw_qspace(Q, dQ, k, n_min=25):
    ns = [n for n in NORBS if n >= n_min]
    ls = [math.sqrt(n) for n in ns]
    gs = [1.0 - Q[n][k] for n in ns]
    ws = [1.0 / (dQ[n][k] ** 2) for n in ns]

    def eval_u(u):
        lu = [l ** u for l in ls]
        num = sum(w * g * f for w, g, f in zip(ws, gs, lu))
        den = sum(w * f * f for w, f in zip(ws, lu))
        A = num / den
        chi2 = sum(w * (g - A * f) ** 2 for w, g, f in zip(ws, gs, lu))
        return chi2, A

    best_u = min((-1.2 + 0.0005 * i for i in range(3401)), key=lambda u: eval_u(u)[0])
    lo, hi = best_u - 0.001, best_u + 0.001
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(30):
        m1, m2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
        if eval_u(m1)[0] < eval_u(m2)[0]:
            hi = m2
        else:
            lo = m1
    u_opt = 0.5 * (lo + hi)
    chi2_opt, A_opt = eval_u(u_opt)
    h = 1e-4
    d2 = (eval_u(u_opt + h)[0] - 2.0 * chi2_opt + eval_u(u_opt - h)[0]) / (h * h)
    se_u = math.sqrt(2.0 / d2) if d2 > 1e-12 else float("nan")
    return {"u": u_opt, "se_u": se_u, "A": A_opt, "chi2": chi2_opt, "dof": len(ns) - 2}


def fit_cft_qspace(Q, dQ, k, omega, n_min=25):
    ns = [n for n in NORBS if n >= n_min]
    X = [[1.0, -(n ** (-0.5 * omega))] for n in ns]
    y = [Q[n][k] for n in ns]
    sig = [dQ[n][k] for n in ns]
    res = wls_solve(X, y, sig)
    return {
        "omega": omega, "Q_inf": res["beta"][0], "se_Q_inf": res["se"][0],
        "C": res["beta"][1], "se_C": res["se"][1],
        "chi2": res["chi2"], "dof": res["dof"],
    }


def fit_beta_curve_models(bpts, g_unit):
    # 1) Cubic anchored at beta(0) = 0: beta(g) = c1*g + c2*g^2 + c3*g^3 over k=0..15
    Xc = [[p["g_av"], p["g_av"] ** 2, p["g_av"] ** 3] for p in bpts]
    yc = [p["beta"] for p in bpts]
    sc = [p["se"] for p in bpts]
    cub = wls_solve(Xc, yc, sc)
    c1, c2, c3 = cub["beta"]
    disc = c2 * c2 - 4.0 * c1 * c3
    grad_d = [-4.0 * c3, 2.0 * c2, -4.0 * c1]
    var_d = sum(grad_d[a] * cub["cov"][a][b] * grad_d[b] for a in range(3) for b in range(3))
    se_disc = math.sqrt(max(0.0, var_d))
    if disc < 0 and abs(c3) > 1e-12:
        roots_info = f"COMPLEX g*={-c2/(2*c3):.4f} +- {math.sqrt(-disc)/(2*abs(c3)):.4f}i"
    elif disc >= 0 and abs(c3) > 1e-12:
        r1 = (-c2 - math.sqrt(disc)) / (2 * c3)
        r2 = (-c2 + math.sqrt(disc)) / (2 * c3)
        roots_info = f"REAL g*=({min(r1,r2):.4f}, {max(r1,r2):.4f})"
    else:
        roots_info = "DEGENERATE"

    # 2) Post-trough quadratic (k >= 3): beta(g) = b0 + b1*g + b2*g^2
    sub = bpts[3:]
    Xq = [[1.0, p["g_av"], p["g_av"] ** 2] for p in sub]
    yq = [p["beta"] for p in sub]
    sq = [p["se"] for p in sub]
    quad = wls_solve(Xq, yq, sq)
    b0, b1, b2 = quad["beta"]
    g_pk = -b1 / (2.0 * b2) if abs(b2) > 1e-12 else float("nan")
    b_pk = b0 - b1 * b1 / (4.0 * b2) if abs(b2) > 1e-12 else float("nan")
    grad_pk = [1.0, -b1 / (2.0 * b2), (b1 * b1) / (4.0 * b2 * b2)]
    var_pk = sum(grad_pk[a] * quad["cov"][a][b] * grad_pk[b] for a in range(3) for b in range(3))
    se_b_pk = math.sqrt(max(0.0, var_pk))

    # 3) Unitarity-allowed tail (g_av >= g_unit - 0.02): constant vs linear drift
    tail = [p for p in bpts if p["g_av"] >= g_unit - 0.02]
    if len(tail) < 3:
        tail = bpts[-6:]
    Xc0 = [[1.0] for _ in tail]
    Xl1 = [[1.0, p["g_av"] - g_unit] for p in tail]
    yt = [p["beta"] for p in tail]
    st = [p["se"] for p in tail]
    c_fit = wls_solve(Xc0, yt, st)
    l_fit = wls_solve(Xl1, yt, st)
    a0, slp = l_fit["beta"]
    g_zero_lin = (g_unit - a0 / slp) if abs(slp) > 1e-12 else float("inf")

    return {
        "cubic": (c1, c2, c3, disc, se_disc, cub["chi2"] / cub["dof"], roots_info),
        "quad_k3": (b2, g_pk, b_pk, se_b_pk, quad["chi2"] / quad["dof"]),
        "tail_const": (c_fit["beta"][0], c_fit["se"][0], c_fit["chi2"] / c_fit["dof"], len(tail)),
        "tail_lin": (a0, slp, l_fit["se"][1], g_zero_lin, l_fit["chi2"] / l_fit["dof"]),
    }


def main():
    data = parse_a3(Path("A3.txt"))

    print("=== 0. DIRECT DATA DIFF: fig2_a vs figs1_r3_7_8_3_8 ===")
    diffs = []
    for n in NORBS:
        for k in range(16):
            dq_val = abs(data["fig2_a"]["Q"][n][k] - data["figs1_r3_7_8_3_8"]["Q"][n][k])
            de_val = abs(data["fig2_a"]["dQ"][n][k] - data["figs1_r3_7_8_3_8"]["dQ"][n][k])
            if dq_val > 2e-5 or de_val > 2e-5:
                diffs.append((n, k, THETA_LABELS[k], data["fig2_a"]["Q"][n][k], data["fig2_a"]["dQ"][n][k],
                              data["figs1_r3_7_8_3_8"]["Q"][n][k], data["figs1_r3_7_8_3_8"]["dQ"][n][k]))
    print(f"Points differing by >2e-5 out of 128: {len(diffs)}")
    for d in diffs:
        print(f"  N={d[0]}, k={d[1]} ({d[2]}): fig2={d[3]:.5f}+-{d[4]:.5f} vs figs1_r3={d[5]:.5f}+-{d[6]:.5f}")

    print("\n=== 1. MULTI-WINDOW WLS BETA_FIT ZERO-CROSSING TEST ===")
    for pkey, (label, g1, g2) in PANEL_META.items():
        r = math.sin(g2 * math.pi / 2.0) / math.sin(g1 * math.pi / 2.0)
        g_unit = 1.0 - r
        g_mc = 1.0 - r ** (2 * 0.614)
        g_dqcp = 1.0 - r ** (2 * 0.79)
        print(f"\n--- {label} | g_unit={g_unit:.4f}, g_MC(0.614)={g_mc:.4f}, g_DQCP(0.79)={g_dqcp:.4f} ---")
        for n_min in (13, 25, 49, 69, 97):
            wb = compute_window_betas(data[pkey]["Q"], data[pkey]["dQ"], n_min)
            u_reg = [p for p in wb if p["g_av"] >= g_unit - 0.02] or wb[-5:]
            n_pos_all = sum(1 for p in wb if p["beta"] >= 0)
            n_pos_unit = sum(1 for p in u_reg if p["beta"] >= 0)
            best = max(u_reg, key=lambda p: p["z"])
            max_b = max(u_reg, key=lambda p: p["beta"])
            mean_c2 = sum(p["chi2_dof"] for p in wb) / len(wb)
            print(
                f"  N>={n_min:>2d}: pos(all/unit)={n_pos_all}/{n_pos_unit} | "
                f"max_beta={max_b['beta']:+.5f}+-{max_b['se']:.5f} (z={max_b['z']:+.2f}, z_B={max_b['z_birge']:+.2f}) "
                f"@k={max_b['k']}({THETA_LABELS[max_b['k']]}, g={max_b['g_av']:.4f}) | "
                f"least_neg_z={best['z']:+.2f} @k={best['k']} | <chi2/dof>={mean_c2:.2f}"
            )

    print("\n=== 2. LARGE-SIZE PAIRWISE BETA_FD & PERSISTENT CROSSING TEST ===")
    for pkey, (label, g1, g2) in PANEL_META.items():
        r = math.sin(g2 * math.pi / 2.0) / math.sin(g1 * math.pi / 2.0)
        g_unit = 1.0 - r
        fd49 = compute_pairwise_fd(data[pkey]["Q"], data[pkey]["dQ"], 49, 97)
        fd69 = compute_pairwise_fd(data[pkey]["Q"], data[pkey]["dQ"], 69, 137)
        fd97 = compute_pairwise_fd(data[pkey]["Q"], data[pkey]["dQ"], 97, 193)
        print(f"\n--- {label} ---")
        for pname, arr in [("(49,97)", fd49), ("(69,137)", fd69), ("(97,193)", fd97)]:
            pos_pts = [(p["k"], round(p["g_av"], 4), round(p["beta"], 4), round(p["z"], 2)) for p in arr if p["beta"] > 0]
            mx = max(arr, key=lambda p: p["z"])
            print(f"  {pname:>8s}: n_pos={len(pos_pts):>2d}/16 max_z={mx['z']:+.2f} (@k={mx['k']}, g={mx['g_av']:.4f}, beta={mx['beta']:+.4f}+-{mx['se']:.4f}) pos_list={pos_pts}")
        persist_49_97 = [k for k in range(16) if fd49[k]["beta"] > 0 and fd97[k]["beta"] > 0]
        persist_69_97 = [k for k in range(16) if fd69[k]["beta"] > 0 and fd97[k]["beta"] > 0]
        print(f"  Persistent beta_fd > 0 across (49,97)&(97,193): k={persist_49_97} | across (69,137)&(97,193): k={persist_69_97}")

    print("\n=== 3. FUNCTIONAL FITS TO BETA(g_bar) CURVE (N>=25 and N>=49) ===")
    for pkey, (label, g1, g2) in PANEL_META.items():
        r = math.sin(g2 * math.pi / 2.0) / math.sin(g1 * math.pi / 2.0)
        g_unit = 1.0 - r
        print(f"\n--- {label} (g_unit={g_unit:.4f}) ---")
        for n_min in (25, 49):
            wb = compute_window_betas(data[pkey]["Q"], data[pkey]["dQ"], n_min)
            g_max_obs = max(p["g_av"] for p in wb)
            mres = fit_beta_curve_models(wb, g_unit)
            c1, c2, c3, disc, se_disc, c2_cub, rinfo = mres["cubic"]
            b2, g_pk, b_pk, se_b_pk, c2_quad = mres["quad_k3"]
            b_plat, se_plat, c2_plat, n_tail = mres["tail_const"]
            a0, slp, se_slp, g_z, c2_lin = mres["tail_lin"]
            print(f"  [N>={n_min} | g_max={g_max_obs:.4f}]")
            print(f"    Cubic beta(0)=0: disc={disc:+.5f}+-{se_disc:.5f} (z_disc={disc/se_disc:+.2f}), chi2/dof={c2_cub:.2f} -> {rinfo}")
            print(f"    Quad (k>=3): b2={b2:+.4f}, g_peak={g_pk:.4f}, beta_peak={b_pk:+.5f}+-{se_b_pk:.5f} (z0={b_pk/se_b_pk:+.2f}), chi2/dof={c2_quad:.2f}")
            print(f"    Tail(n={n_tail}) Const: beta={b_plat:+.5f}+-{se_plat:.5f} (z0={b_plat/se_plat:+.2f}), chi2/dof={c2_plat:.2f}")
            print(f"    Tail(n={n_tail}) Linear: slope={slp:+.4f}+-{se_slp:.4f} (z_slp={slp/se_slp:+.2f}), g_zero_extrap={g_z:.4f}, chi2/dof={c2_lin:.2f}")

    print("\n=== 4. DIRECT PANEL-(a) FSS EXTRAPOLATION (N>=25): SSB POWER-LAW vs CFT SATURATION ===")
    key_ks = [7, 9, 11, 13, 14, 15]
    for pkey, (label, g1, g2) in PANEL_META.items():
        r = math.sin(g2 * math.pi / 2.0) / math.sin(g1 * math.pi / 2.0)
        q_unit = r
        print(f"\n--- {label} (Q_unit={q_unit:.5f}) ---")
        for k in key_ks:
            ssb = fit_ssb_powerlaw_qspace(data[pkey]["Q"], data[pkey]["dQ"], k, n_min=25)
            cft1 = fit_cft_qspace(data[pkey]["Q"], data[pkey]["dQ"], k, omega=1.0, n_min=25)
            best_cft = min((fit_cft_qspace(data[pkey]["Q"], data[pkey]["dQ"], k, 0.25 + 0.05 * j, n_min=25) for j in range(56)), key=lambda d: d["chi2"])
            qi, seqi = cft1["Q_inf"], cft1["se_Q_inf"]
            da_inf = (0.5 * math.log(qi) / math.log(r)) if 0 < qi < 1 else float("nan")
            da_193 = 0.5 * math.log(data[pkey]["Q"][193][k]) / math.log(r)
            d_aic_w1 = cft1["chi2"] - ssb["chi2"]  # both have p=2 parameters
            unit_ok = "UNITARY_OK" if qi <= q_unit else f"VIOLATES_UNIT(+{(qi-q_unit)/seqi:.1f}sig)"
            print(
                f"  k={k:>2d}({THETA_LABELS[k]:>8s}): SSB(u={ssb['u']:+.4f}+-{ssb['se_u']:.4f}, chi2={ssb['chi2']:.2f}) | "
                f"CFT_w1(Qinf={qi:.5f}+-{seqi:.5f}, dA_inf={da_inf:.4f}, {unit_ok}, chi2={cft1['chi2']:.2f}, dAIC_cft-ssb={d_aic_w1:+.2f}) | "
                f"CFT_opt(w={best_cft['omega']:.2f}, Qinf={best_cft['Q_inf']:.5f}, chi2={best_cft['chi2']:.2f}) | dA(N=193)={da_193:.4f}"
            )


if __name__ == "__main__":
    main()
```

