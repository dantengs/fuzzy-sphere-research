"""Matched Stage 1 log fits and unmodified c6777ab held-out diagnostics.

Run with python -B paired.py. The first row of each resampling array is
the unmodified estimate. Treat the three blocks as parts of the same chain.
"""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
src = HERE.parents[1] / "dqcp_standalone"
if src.is_dir():
    sys.path.insert(0, str(src))
from frontend import archive, rng, variational as var
from frontend.statistics import covariance_factor

CHANNELS = ("phi_perp", "dJ", "tensor_T", "dT")
DIFF = "optimized_minus_baseline"
DRIFT = "delayed_minus_original"


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def stream(seed, task, i):
    x = rng.initial_state(seed, task, int(i))
    return archive.identity([x.dtype.str, x.shape, hashlib.sha256(x.tobytes()).hexdigest()])


def check_plan(n, plan, old, data, partial):
    c, h = plan["config"], old["config"]
    check(c["n"] == h["N"] == n and h["blocks"] == 3 and h["n_anchors"] == 4,
          "invalid dimension, blocks or anchors")
    for k in ("slices", "dt", "g", "measure_every", "warmup", "block_length", "step",
              "collective_step", "bridge_theta0", "bridge_geometry", "bridge_weight", "init_mode"):
        check(c[k] == h[k], "mismatched historical " + k)
    t = np.array(h["taus"])
    check(t[0] == 0 and np.allclose(np.diff(t), c["dt"], atol=1e-12, rtol=0), "time grid")
    pairs = np.array(c["pairs"]).reshape(len(t), 4, 2)
    check(np.array_equal(pairs, h["pairs_by_tau"]), "mismatched anchors")
    check(plan["training_ids"] == "id % 3 == 0", "training convention")
    check(plan["test"] == 2*plan["train"] == h["n_chains"], "planned group sizes")
    for key in CHANNELS:
        for label, lohi in (("original", plan["window"]), ("delayed", np.array(plan["window"])+plan["shift"])):
            check(np.allclose(lohi, old["channels"][key][label]["window"], atol=1e-12, rtol=0),
                  "mismatched fit window")
    ids, streams, w = data["id"], data["streams"], data["weight"]
    count = plan["train"] + plan["test"]
    k = len(ids)
    check(ids.shape == (k,) and ids.dtype.kind in "iu" and len(np.unique(ids)) == k and
          np.all((ids >= 0) & (ids < count)), "chain IDs")
    check(partial or k == count, "incomplete group, use --partial for an interim diagnostic")
    check(min(np.count_nonzero(ids % 3 == 0), np.count_nonzero(ids % 3 != 0)) >= 3, "need 3+3 chains")
    check(streams.shape == (k,) and streams.dtype.kind == "U" and len(set(streams)) == k and
          np.array_equal(streams, [stream(c["root_seed"], c["task_id"], i) for i in ids]), "RNG mismatch")
    check(set(streams).isdisjoint(stream(h["seed"], h["task_id"], i) for i in range(h["n_chains"])),
          "overlap with historical RNG")
    check(w.shape == (k, 3) and w.dtype.kind == "f" and np.all((w > 0) & (w <= c["block_length"])),
          "invalid block weights")
    for key in CHANNELS:
        x = data[key]
        check(x.shape == (k, 3, len(t), 2, 2) and x.dtype == np.complex128 and np.isfinite(x).all(),
              "invalid " + key)
    return t[1:]


def estimate(rows, ids, nt=0, ref=None):
    """For a held-out statistic, labels are ordered training, then validation."""
    v = float(rows[0])
    deleted = rows[1:]
    check(len(deleted) == len(ids), "wrong resample count")
    if nt:
        a = covariance_factor(deleted[:nt])
        b = covariance_factor(deleted[nt:])
        weights = np.concatenate((a, b))**2
    else:
        weights = covariance_factor(deleted)**2
    total = float(weights.sum())
    se = np.sqrt(total)
    top = int(np.argmax(weights))
    result = dict(value=v, se=float(se), z_zero=float(v/se) if se else None,
                  max_chain_variance_share=float(weights[top]/total) if total else None,
                  max_chain_id=int(ids[top]) if total else None,
                  max_delete_change=float(np.max(np.abs(deleted-v))))
    if nt:
        result.update(se_train=float(np.sqrt(weights[:nt].sum())),
                      se_validation=float(np.sqrt(weights[nt:].sum())))
    if ref:
        dse = np.hypot(se, ref["se"])
        delta = v-ref["value"]
        result.update(minus_historical=delta, independent_se=float(dse), z_vs_historical=float(delta/dse),
                      se_ratio_to_historical=float(se/ref["se"]))
    return result


def ols(t, x, mask):
    """Stage 1 convention. Any nonpositive delete-one estimate vetoes that fit."""
    y = x[:, mask].real
    if (y <= 0).any() or not np.isfinite(y).all():
        return None
    u = t[mask] - t[mask].mean()
    gaps = -(np.log(y) @ u)/(u @ u)
    return gaps if (gaps > 0).all() and np.isfinite(gaps).all() else None


def channel(x, w, ids, streams, t, plan, history):
    train = ids % 3 == 0
    nt = int(train.sum())
    held_ids = np.r_[ids[train], ids[~train]]

    def group(mask, blocks=slice(None)):
        return dict(numerator=x[mask][:, blocks, 1:].sum(axis=1),
                    weight=w[mask][:, blocks].sum(axis=1), streams=streams[mask])

    def index(tau):
        i, = np.flatnonzero(np.isclose(t, tau, rtol=0, atol=1e-12))
        return int(i)

    a, b = map(index, plan["window"])
    i, j = index(plan["t0"]), index(plan["td"])
    training = group(train)
    native = var.analyze(training, group(~train), t, i, j, range(a, b+1), rules=plan["rules"])
    report = dict(native=native, ols={}, block3_minus_block1={})
    vectors = None
    if native.get("training", {}).get("status") == "SOLVED":
        v = var._train(var._ratios(training, len(t)), i, j, {})
        vectors = np.concatenate((v, np.broadcast_to(v[0], (len(ids)-nt, 2))))

    def curves(blocks):
        pooled = var._ratios(group(slice(None), blocks), len(t))
        held = var._ratios(group(~train, blocks), len(t))
        resampled = np.concatenate((np.broadcast_to(held[0], (nt+1, *held.shape[1:])), held[1:]))
        result = dict(all=pooled[:, :, 0, 0], baseline=resampled[:, :, 0, 0])
        fraction = np.zeros(len(t))
        if vectors is not None:
            terms = vectors.conj()[:, None, :, None] * resampled * vectors[:, None, None, :]
            result["optimized"] = terms.sum(axis=(2, 3))
            norm = np.abs(terms).sum(axis=(2, 3))
            fraction = np.divide(abs(result["optimized"]), norm,
                                 out=np.zeros_like(norm), where=norm > 0).min(axis=0)
        return result, fraction

    windows = {k: history[k]["window"] for k in ("original", "delayed")}

    def fits(blocks):
        cs, fraction = curves(blocks)
        rows = {}
        for label, (lo, hi) in windows.items():
            mask = (t >= lo-1e-12) & (t <= hi+1e-12)
            fit = {k: ols(t, curve, mask) for k, curve in cs.items()}
            if np.any(fraction[mask] <= var._EPS):
                fit["optimized"] = None
            fit[DIFF] = (fit["optimized"]-fit["baseline"]
                         if fit["optimized"] is not None and fit["baseline"] is not None else None)
            rows[label] = fit
        rows[DRIFT] = subtract(rows["delayed"], rows["original"])
        return rows

    def subtract(u, v):
        return {k: u[k]-v[k] if u[k] is not None and v[k] is not None else None for k in u}

    # Check that the OLS and original estimator use the same projected signals.
    cs, _ = curves(slice(None))
    for key in ("baseline", "optimized"):
        if key in native:
            np.testing.assert_allclose(cs[key][0].real, native[key]["signal"], rtol=2e-12, atol=1e-13)
    y = cs["all"].real
    sy = np.sqrt((covariance_factor(y[1:])**2).sum(axis=0))
    prev = history["curve"]
    old_se = np.array(prev["se"][1:])
    report["all_curve"] = dict(taus=t.tolist(), values=y[0].tolist(), se=sy.tolist(),
                               z_vs_historical=((y[0]-prev["values"][1:])/np.hypot(sy, old_se)).tolist())
    pooled = fits(slice(None))
    first, last = fits(slice(0, 1)), fits(slice(2, 3))
    for label, fit in pooled.items():
        ref = history[label]["ols"]
        report["ols"][label] = dict(historical=ref)
        report["block3_minus_block1"][label] = {}
        for dst, rows in (("ols", fit), ("block3_minus_block1", subtract(last[label], first[label]))):
            for key, y in rows.items():
                reference = ref if dst == "ols" and key != DIFF else None
                if y is None:
                    est = dict(status="UNRESOLVED", reason=native.get("training", {}).get("status")
                               if vectors is None and key in ("optimized", DIFF)
                               else "NONPOSITIVE_NONDECAYING_OR_CANCELLED_FIT")
                else:
                    est = estimate(y, ids if key == "all" else held_ids, 0 if key == "all" else nt, reference)
                report[dst][label][key] = est
    return report


def analyze(n, data, plan, old, partial=False):
    t = check_plan(n, plan, old, data, partial)
    ids, w, streams = data["id"], data["weight"], data["streams"]
    train = ids % 3 == 0
    total = w.sum(axis=1)
    report = dict(complete=len(ids) == plan["train"] + plan["test"], n_all=len(ids),
                  n_training=int(train.sum()), n_validation=int((~train).sum()),
                  n_historical=old["config"]["n_chains"], training_ids=ids[train].tolist(),
                  validation_ids=ids[~train].tolist(), window=plan["window"], shift=plan["shift"],
                  chain_weight_share_max=float(total.max()/total.sum()),
                  chain_weight_ess=float(total.sum()**2/(total@total)), channels={})
    for name in CHANNELS:
        report["channels"][name] = channel(data[name], w, ids, streams, t, plan, old["channels"][name])
    return report


def render(result):
    def number(est):
        return ("%.5f ± %.5f" % (est["value"], est["se"])) if "value" in est else "未解"

    def z(est):
        return "%+.2f" % est["z_vs_historical"] if "z_vs_historical" in est else "—"

    out = ["# V2 同窗比较", "",
           "所有能量均用窗内各点等权拟合 log C，误差为整链 jackknife 标准误。"
           "验证组配对差按投影减原基计算。训练删链重求向量，验证删链使用完整训练组的向量。"
           "z 表示全样本原基减旧 V2，再除以两个独立误差的平方和开根号。",
           "", "最后一列沿用原程序对投影信号的判据，使用原窗的平均相邻斜率和后移一格的检查。"
           "同窗 OLS 数字均供诊断，未解通道仍列出可计算的量。"]
    for n in ("8", "12"):
        if n not in result:
            continue
        d = result[n]
        status = "全量" if d["complete"] else "中期，未满额"
        out += ["", f"## N={n}（{status}）", "",
                f"旧 V2 共 {d['n_historical']} 链，新样本 {d['n_all']} 链，"
                f"其中训练 {d['n_training']} 链，验证 {d['n_validation']} 链。", "",
                "|通道|时间窗|旧 V2|全样本原基|z|验证原基|验证投影|配对差|原窗诊断|",
                "|---|---|---:|---:|---:|---:|---:|---:|---|"]
        for name, c in d["channels"].items():
            for key in ("original", "delayed", DRIFT):
                fits = c["ols"][key]
                if key == DRIFT:
                    times = "后移减原窗"
                else:
                    shift = d["shift"] if key == "delayed" else 0
                    times = "–".join("%.2f" % (t + shift) for t in d["window"])
                native = c["native"]
                verdict = native.get("reason", native["status"]) if key == "original" else ""
                out.append("|" + "|".join([name, times, number(fits["historical"]), number(fits["all"]),
                                            z(fits["all"]), number(fits["baseline"]), number(fits["optimized"]),
                                            number(fits[DIFF]), verdict]) + "|")
    return "\n".join(out) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--n", action="append", type=int, choices=[8, 12])
    ap.add_argument("--partial", action="store_true")
    ap.add_argument("--out", type=Path, help="Output stem under study directory, or absolute")
    args = ap.parse_args()
    stem = HERE / (args.out or ("paired-partial" if args.partial else "paired"))
    history = HERE / "historical" / "historical.json"
    old = json.loads(history.read_text(encoding="utf-8"))
    result = dict(method={
        "ols": "Diagnostic negative OLS slope, log of real ratio vs tau, equal weights, inclusive.",
        "native": "c6777ab adjacent slopes and one-grid shift. Native rules alone set native status.",
        "resampling": "Full center. Independent training and validation chain jackknives, retrain for each training deletion.",
        "contrast": "Same validation fields for optimized minus baseline. Delayed minus original uses the same deleted chains.",
        "blocks": "Per-block ratios. B3 minus B1 holds the full-time training procedure fixed for both blocks.",
        "historical": "Independent old Stage 1 data. No tuning based on historical or ED energies.",
        "chain_weight_ess": "Kish count from total weight per chain. Excludes serial correlation within chains."
    }, sha256={history.name: archive.digest(history), "paired.py": archive.digest(Path(__file__)),
               "variational.py": archive.digest(Path(var.__file__))})
    for n in args.n or [8, 12]:
        plan, path = HERE / f"n{n}.json", HERE / f"new{n}.npz"
        if not args.partial:
            from verify import verify
            verify(n)
        result["sha256"].update({p.name: archive.digest(p) for p in (plan, path)})
        with np.load(path, allow_pickle=False) as data:
            report = analyze(n, data, json.loads(plan.read_text(encoding="utf-8")), old[str(n)], args.partial)
        check(result["sha256"][path.name] == archive.digest(path), "archive changed")
        result[str(n)] = report
        print(n, report["n_all"], report["n_training"], report["n_validation"])
        for name, c in report["channels"].items():
            f = c["ols"]["original"]
            print(name, *(f[k].get("value") for k in ("historical", "all", "baseline", "optimized", DIFF)),
                  c["native"].get("reason", c["native"]["status"]))
    doc = json.dumps(result, indent=2, allow_nan=False) + "\n"
    table = render(result)
    stem.with_suffix(".json").write_text(doc, encoding="utf-8")
    stem.with_suffix(".md").write_text(table, encoding="utf-8")


if __name__ == "__main__":
    main()
