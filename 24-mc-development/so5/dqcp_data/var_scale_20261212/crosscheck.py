"""Independent native-sampler comparison. Run python -B crosscheck.py 8 [12].

No solver or fitting modules imported. All chain rows are sums of weighted
numerators with M and four origins already averaged. Re-sum each deletion
and fit an intercept and slope by least squares. No ED value enters a fit.
"""
import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.stats import chi2, norm

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
AUDIT = ROOT / "results/so5_ed_audit_20261212"
FOUR = ("phi_perp", "dJ", "tensor_T", "dT")
NINE = ("energy", "m2", "phi_perp", "dphi", "ddphi", "current_J", "dJ", "tensor_T", "dT")
LABELS = ("original", "delayed")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def jackknife(values):
    """Rows are full, then one row per deleted chain. Columns are observables."""
    reps = values[1:]
    centered = reps - reps.mean(axis=0)
    return values[0], (len(reps)-1)/len(reps) * (centered.T @ centered)


def samples(weight, numerators, times, windows):
    """Return observables as vectors of all resamples, with identical row order."""
    n = len(weight)
    require(weight.shape == (n,) and np.isfinite(weight).all() and (weight > 0).all(),
            "invalid chain weights")
    include = np.vstack((np.ones(n), 1 - np.eye(n)))
    denom = include @ weight
    result = {}
    for name, x in numerators.items():
        scalar = name in ("energy", "m2")
        require(x.shape == ((n,) if scalar else (n, len(times))) and np.isfinite(x).all(),
                f"invalid numerator {name}")
        if scalar:
            result[name] = (include @ x) / denom
            continue
        curve = (include @ x) / denom[:, None]
        for label, (lo, hi) in windows.items():
            if label == "delayed" and name not in FOUR:
                continue
            use = (times >= lo-1e-12) & (times <= hi+1e-12)
            t = times[use]
            np.testing.assert_allclose(t[[0, -1]], (lo, hi), rtol=0, atol=1e-12)
            require(len(t) >= 3 and (curve[:, use] > 0).all(), f"invalid signal {name} {label}")
            design = np.column_stack((np.ones_like(t), t))
            gaps = -np.linalg.lstsq(design, np.log(curve[:, use]).T, rcond=None)[0][1]
            require((gaps > 0).all() and np.isfinite(gaps).all(), f"nondecay {name} {label}")
            result[f"{name}.{label}"] = gaps
    return result


def holm(rows, test):
    """Step-down adjusted p values for one family, valid under dependence."""
    ordered = sorted((row[test] for row in rows), key=lambda x: x["p"])
    adjusted = 0.
    for i, item in enumerate(ordered):
        adjusted = max(adjusted, min(1., (len(ordered)-i) * item["p"]))
        item["p_holm"] = adjusted


def contrast(delta, se):
    z = delta / se
    return dict(delta=delta, se=se, z=z, p=2*norm.sf(abs(z)))


def joint(order, old, new):
    a, ca = jackknife(old)
    b, cb = jackknife(new)
    delta, cov = b-a, ca+cb
    sd = np.sqrt(cov.diagonal())
    corr = cov / np.outer(sd, sd)
    eig = np.linalg.eigvalsh(corr)
    require(eig.min() > len(sd)*np.finfo(float).eps*eig.max(), "singular correlation")
    whitened = np.linalg.solve(np.linalg.cholesky(cov), delta)
    statistic = whitened @ whitened
    return dict(order=order, old=a, new=b, delta=delta, se=sd, z=delta/sd,
                old_cov=ca, new_cov=cb, delta_cov=cov, delta_corr=corr,
                corr_condition=eig.max()/eig.min(),
                wald=dict(statistic=statistic, df=len(sd), p=chi2.sf(statistic, len(sd))))


def audit(n):
    key = str(n)
    base, cfg = HERE/f"base{n}.npz", HERE/f"n{n}.json"
    meta = base.with_suffix(".json")
    history = HERE/"historical/historical.json"
    sums = HERE/"historical/chain_sums.json"
    table, exact = AUDIT/"stage1_vs_ed.csv", AUDIT/"ed.json"
    inputs = [Path(__file__).resolve(), base, cfg, meta, history, sums, table, exact]
    hashes = {p.relative_to(ROOT).as_posix(): digest(p) for p in inputs}
    info, plan, hist, raw = (json.loads(p.read_bytes()) for p in (meta, cfg, history, sums))
    old, raw = hist[key], raw[key]
    c, h = plan["config"], old["config"]
    count = plan["train"] + plan["test"]
    require(info["n"] == c["n"] == h["N"] == n and info["study"] == plan
            and info["version"] == "c6777ab" and info["count"] == count
            and info["sha256"] == digest(base), "base manifest")
    require(hist["source_sha256"][sums.relative_to(ROOT).as_posix()] == digest(sums)
            and raw["chain_ids"] == list(range(h["n_chains"]))
            and raw["sha256"] == old["checkpoint_sha256"], "historical manifest")
    require(c["g"] == h["g"] == 1 and c["dt"] == h["dt"] == .04
            and (c["root_seed"], c["task_id"]) != (h["seed"], h["task_id"])
            and plan["shift"] == .20 and h["blocks"] == 3 and h["n_anchors"] == 4,
            "incompatible data sets")
    t = np.array(h["taus"])
    pairs = np.array(c["pairs"]).reshape(len(t), 4, 2)
    np.testing.assert_array_equal(pairs, h["pairs_by_tau"])
    np.testing.assert_allclose((pairs[:, :, 1]-pairs[:, :, 0])*c["dt"],
                               np.repeat(t[:, None], 4, axis=1), atol=1e-12, rtol=0)
    windows = dict(original=plan["window"], delayed=[round(x+.20, 2) for x in plan["window"]])
    with np.load(base, allow_pickle=False) as z:
        np.testing.assert_array_equal(z["id"], np.arange(count))
        for name in ("streams", "trajectory", "run", "checkpoint"):
            require(len(set(z[name])) == count, f"duplicate {name}")
        w = z["weight"]
        require(w.shape == (count, 3) and ((w > 0) & (w <= c["block_length"])).all(), "blocks")
        x = {name: z[name if name in ("energy", "m2") else "native_"+name].real.sum(axis=1)
             for name in NINE}
    new = samples(w.sum(axis=1), x, t, windows)
    previous = samples(np.array(raw["weight"]), {k: np.array(raw[k]) for k in FOUR}, t, windows)
    with table.open(encoding="utf-8-sig", newline="") as f:
        rows = [r for r in csv.DictReader(f) if int(r["N"]) == n and float(r["g"]) == 1
                and r["arm"] == "main" and r["quantity"] in NINE]
    ref = {r["quantity"]: r for r in rows}
    require(len(rows) == len(ref) == len(NINE), "missing or duplicate historical reference")
    ed = json.loads(exact.read_bytes())["values"][key]
    nine = {}
    for name in NINE:
        row = ref[name]
        require(int(row["complete_chains"]) == h["n_chains"] and float(row["ED"]) == ed[name],
                f"reference mismatch {name}")
        scalar = name in ("energy", "m2")
        if not scalar:
            require(json.loads(row["window"]) == windows["original"], f"window mismatch {name}")
        value, variance = jackknife(new[name if scalar else name+".original"])
        se = np.sqrt(variance)
        a, s = float(row["PQMC"]), float(row["chain_SE"])
        nine[name] = dict(ed=ed[name], old=a, old_se=s, new=value, new_se=se,
                          new_old=contrast(value-a, np.hypot(se, s)),
                          new_ed=contrast(value-ed[name], se), old_ed=contrast(a-ed[name], s))
    for test in ("new_old", "new_ed", "old_ed"):
        holm(nine.values(), test)

    order = [f"{k}.{label}" for label in LABELS for k in FOUR]
    a, b = [np.column_stack([d[k] for k in order]) for d in (previous, new)]
    checks = {label: joint(order[i:i+4], a[:, i:i+4], b[:, i:i+4])
              for label, i in zip(LABELS, (0, 4))}
    checks["both"] = joint(order, a, b)
    checks["drift"] = joint(list(FOUR), a[:, 4:]-a[:, :4], b[:, 4:]-b[:, :4])
    holm(checks.values(), "wald")
    index = [old["covariance_order"].index(k+".ols") for k in order]
    np.testing.assert_allclose(checks["both"]["old_cov"], np.array(old["covariance"])[np.ix_(index, index)],
                               rtol=1e-9, atol=1e-12)
    for label in LABELS:
        for i, k in enumerate(FOUR):
            refit = old["channels"][k][label]
            require(refit["window"] == windows[label], "historical fit window")
            match = [checks[label]["old"][i], np.sqrt(checks[label]["old_cov"][i, i])]
            np.testing.assert_allclose(match, [refit["ols"]["value"], refit["ols"]["se"]], atol=2e-11, rtol=0)
            if label == "original":
                np.testing.assert_allclose(match, [nine[k]["old"], nine[k]["old_se"]], atol=2e-11, rtol=0)
    require(all(digest(ROOT/p) == sha for p, sha in hashes.items()), "changed during analysis")
    return dict(n=n, old_count=h["n_chains"], old_planned=h["n_planned"], new_count=count,
                windows=windows, nine=nine, joint=checks, sha256=hashes,
                versions=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                method="Native full-sample estimates. Delete whole chains. Old and new are independent. "
                       "Drift is delayed minus original. Wald uses the sum of jackknife covariances. "
                       "Holm adjustment per size and per family of nine z scores or four Wald tests.")


def render(d):
    n, nine, tests = d["n"], d["nine"], d["joint"]
    def window(label):
        lo, hi = d["windows"][label]
        return f"[{lo:.2f}, {hi:.2f}]"

    def pair(v, s):
        return f"{v:.6f} ± {s:.6f}"

    lines = [f"# N={n} 原基交叉核验", "",
             f"g=1，Δτ=0.04。新独立版 c6777ab 使用全部 {d['new_count']} 链，"
             f"旧 V2 主组使用已存的 {d['old_count']}/{d['old_planned']} 链。"
             "下表使用原始算符，含训练与验证两组的链，未进行 GEVP 投影。", "",
             "## 原窗九项对照", "",
             f"energy 为总能量，m2 为单分量 m²。其余七项为原窗 {window('original')} 内的绝对能隙估计，"
             "保留哈密顿量的能量单位。ED 列采用原始参考表的总能量、m² 或激发能减基态能。", "",
             "|量|旧 V2 ± SE|新原基 ± SE|ED|新−旧 z|旧−ED z|新−ED z|",
             "|---|---:|---:|---:|---:|---:|---:|"]
    for name, r in nine.items():
        lines.append(f"|{name}|{pair(r['old'], r['old_se'])}|{pair(r['new'], r['new_se'])}|"
                     f"{r['ed']:.6f}|{r['new_old']['z']:+.2f}|{r['old_ed']['z']:+.2f}|{r['new_ed']['z']:+.2f}|")
    lines.extend(["", "两组的随机流独立，新旧差的分母为两组整链 jackknife 标准误的平方和开根号。"
                  "与 ED 比较只用对应 PQMC 标准误。按尺寸分别对上述三列各自的九个双侧检验做 Holm 校正。"
                  "以下列出每列最大绝对 z 及校正后 p < 0.05 的全部项目。", ""])
    for field, title in (("new_old", "新−旧"), ("old_ed", "旧−ED"), ("new_ed", "新−ED")):
        ranked = sorted(nine, key=lambda k: -abs(nine[k][field]["z"]))
        flagged = [k for k in ranked if nine[k][field]["p_holm"] < .05]
        lead = ranked[0]
        test = nine[lead][field]
        summary = ("、".join(flagged) + " 达到校正阈值。" if flagged else "九项均未达到校正阈值。")
        lines.append(f"- {title} 的绝对偏差以 {lead} 的标准误倍数最大，"
                     f"z={test['z']:+.2f}，校正后 p={test['p_holm']:.4g}。{summary}")
    lines.extend(["", "## 四通道后移与联合检验", "",
                  f"后移窗为 {window('delayed')}，两端各平移 0.20。旧组直接由链汇总重算。"
                  f"原 CSV 的 late_diagnostic 另用 {('[0.48, 0.80]' if n == 8 else '[0.60, 1.00]')}。"
                  "漂移为后移减原窗，逐次删除同一条链后取差。", "",
                  "|通道|旧后移 ± SE|新后移 ± SE|后移新−旧 z|旧漂移 ± SE|新漂移 ± SE|漂移新−旧 z|",
                  "|---|---:|---:|---:|---:|---:|---:|"])
    for i, name in enumerate(FOUR):
        fields = [name]
        for label in ("delayed", "drift"):
            obj = tests[label]
            fields.extend(pair(obj[k][i], np.sqrt(obj[k+"_cov"][i, i])) for k in ("old", "new"))
            fields.append(f"{obj['z'][i]:+.2f}")
        lines.append("|" + "|".join(fields) + "|")
    lines.extend(["", "|新旧比较|Wald 统计量|自由度|近似 p|Holm 校正 p|",
                  "|---|---:|---:|---:|---:|"])
    for label, title in (("original", "原窗"), ("delayed", "后移窗"), ("both", "两窗联合"), ("drift", "漂移")):
        w = tests[label]["wald"]
        lines.append(f"|{title}|{w['statistic']:.4f}|{w['df']}|{w['p']:.4g}|{w['p_holm']:.4g}|")
    obj = tests["both"]
    i, j = np.unravel_index(abs(np.triu(obj["delta_corr"], 1)).argmax(), (8, 8))
    lines.extend(["", f"两窗八项新旧差中，{obj['order'][i]} 与 {obj['order'][j]} 的相关性最强"
                  f"（ρ={obj['delta_corr'][i, j]:+.3f}）。"
                  "联合统计量为 Δᵀ(Σ新+Σ旧)⁻¹Δ。Σ 保留同组内通道和时间窗的相关性。"
                  "四项 Wald 检验采用渐近 χ² 近似并单独做 Holm 校正。"
                  "校正仅覆盖单个尺寸内指定的每组检验。", "",
                  "每次整链删样都重算三块加权分子之和与总权重之比，四个锚点及 M 分量已等权平均。"
                  "在含端点的窗口内等权拟合 log C 的负斜率。有限时间窗可混入高能态，"
                  "这里只量化统计误差，未外推投影长度和时间步长。与 ED 的差异不能单独归因于实现，"
                  "新旧相容也不能确认谱已收敛。", "",
                  f"[完整协方差、检验和输入哈希](crosscheck{n}.json) · "
                  f"[历史对照表](../../results/so5_ed_audit_20261212/stage1_vs_ed.csv) · "
                  f"复算命令 `python -B crosscheck.py {n}`"])
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sizes", type=int, nargs="+", choices=(8, 12))
    for size in parser.parse_args().sizes:
        report = audit(size)
        text = json.dumps(report, default=lambda a: a.tolist(), allow_nan=False, indent=2)
        md = render(report)
        (HERE/f"crosscheck{size}.json").write_text(text+"\n", encoding="utf-8")
        (HERE/f"crosscheck{size}.md").write_text(md, encoding="utf-8")
        print(size, report["new_count"], report["joint"]["both"]["wald"])
