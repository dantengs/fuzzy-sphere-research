"""Positive-lag scalar Hankel GEVP. Run with python -B lag_test.py."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE.with_name("var_scale_20261212")
sys.path.insert(0, str(HERE.parents[1] / "dqcp_standalone"))
from frontend import variational as var

DT, I, J = .04, 2, 6
WINDOWS = {8: (6, 15), 12: (7, 18)}
CHANNELS = ("phi_perp", "dJ", "tensor_T", "dT")


def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def ratios(x, w):
    def rows(y):
        total = y.sum(axis=0, keepdims=True)
        return np.concatenate([total, total-y])
    return rows(x)/rows(w)[:, None]


def hankel(x, s):
    # Real part of the 00 element, with real trial vectors. Keep complex
    # estimators for validation so that cancellation can be monitored.
    return x[:, np.arange(x.shape[1]-2*s)[:, None, None]+s*np.array([[0,1],[1,2]])]


def estimate(y, nt):
    if y is None:
        return None
    def se(z):
        return np.sqrt((len(z)-1)*np.mean((z-z.mean())**2))
    a, b = se(y[1:nt+1]), se(y[nt+1:])
    return dict(value=float(y[0]), se=float(np.hypot(a,b)), se_train=float(a),
                se_validation=float(b), max_delete_change=float(abs(y[1:]-y[0]).max()))


def fit(x, lo, hi, fraction=None):
    if x is None:
        return None, {"status":"TRAIN_FAILED"}
    y = x[:, lo:hi+1].real
    bad = (y <= 0) | ~np.isfinite(y)
    if fraction is not None:
        bad |= fraction[:,lo:hi+1] <= var._EPS
    if bad.any():
        return None, dict(status="INVALID_SIGNAL", n_bad_rows=int(bad.any(axis=1).sum()),
                          central_bad=bool(bad[0].any()))
    t = DT*np.arange(lo,hi+1)
    u = t-t.mean()
    gap = -(np.log(y) @ u)/(u @ u)
    bad = (gap<=0) | ~np.isfinite(gap)
    if bad.any():
        return None, dict(status="INVALID_GAP", n_bad_rows=int(bad.sum()),
                          central_bad=bool(bad[0]))
    np.testing.assert_allclose(gap[0], -np.polyfit(t,np.log(y[0]),1)[0], atol=1e-11)
    return gap, {"status":"OK"}


def analyze(x, w, ids, n, s):
    a,b = WINDOWS[n]
    assert b+2*s<x.shape[1]
    train = ids%3 == 0
    nt = int(train.sum())
    mat = hankel(ratios(x[train], w[train]).real,s)
    val = ratios(x[~train],w[~train])
    curves = np.concatenate((np.repeat(val[:1],nt,axis=0),val))
    info = {}
    v = var._train(mat,I,J,info)
    out = dict(training=info)
    projected = fraction = None
    if v is None:
        failed = {}
        for i,h in zip([-1]+ids[train].tolist(),mat):
            item = {}
            if var._train(h[None],I,J,item) is None:
                failed[str(i)] = item["status"]
        out["failed_training_ids_minus1_is_central"] = failed
    else:
        # Independent check of the eigenpair in the original, unscaled basis.
        rhs = mat[:,I] @ v[:,:,None]
        lhs = mat[:,J] @ v[:,:,None]
        lam = (lhs*rhs).sum(axis=(1,2))/(rhs*rhs).sum(axis=(1,2))
        np.testing.assert_allclose(lhs,lam[:,None,None]*rhs,rtol=1e-9,atol=1e-10)
        np.testing.assert_allclose((v*rhs[:,:,0]).sum(axis=1),1.,atol=1e-9)
        ev = info["metric_eigenvalues"]
        info.update(scaled_condition=ev[1]/ev[0],leading_lambda_range=[lam.min(),lam.max()],
                    leading_ge_one=int((lam>=1).sum()),n_rows=len(lam))
        vec = np.concatenate((v,np.repeat(v[:1],len(ids)-nt,axis=0)))
        terms = hankel(curves,s)*vec[:,None,:,None]*vec[:,None,None,:]
        projected = terms.sum(axis=(-2,-1))
        norm = abs(terms).sum(axis=(-2,-1))
        fraction = np.divide(abs(projected),norm,out=np.zeros_like(norm),where=norm>0)
        out["min_fraction_main"] = float(fraction[:,a:b+1].min())
    prev = {}
    for label,lo in (("main",a),("later",a+2)):
        base,base_status = fit(curves,lo,b)
        lag,lag_status = fit(projected,lo,b,fraction)
        paired = lag-base if lag is not None and base is not None else None
        row = dict(window=[lo*DT,b*DT],base_status=base_status,lag_status=lag_status,
                   base=estimate(base,nt),lag=estimate(lag,nt),delta=estimate(paired,nt))
        if paired is not None:
            row["se_ratio"] = row["lag"]["se"]/row["base"]["se"]
        out[label] = row
        for k,y in (("base",base),("lag",lag),("delta",paired)):
            if label=="later":
                out.setdefault("later_minus_main",{})[k] = estimate(
                    None if y is None or prev[k] is None else y-prev[k],nt)
            prev[k] = y
    return out


def selfcheck():
    t = DT*np.arange(21)
    y = np.exp(-1.5*t)+.45*np.exp(-7*t)
    m = hankel(y[None],2)
    v = var._train(m,I,J,{})[0]
    np.testing.assert_allclose(v @ m[0] @ v,np.exp(-1.5*(t[:-4]-t[I])),atol=1e-11)
    np.testing.assert_allclose(fit((v @ m[0] @ v)[None],6,15)[0],1.5,atol=1e-11)
    assert var._train(hankel(np.ones((1,21)),2),I,J,{}) is None
    assert fit(-y[None],6,15)[0] is None
    np.testing.assert_allclose(estimate(np.array([1.,3.,-1.,2.,0.]),2)["se"],np.sqrt(5))


def fmt(y):
    return "—" if y is None else f"{y['value']:.4f} ± {y['se']:.4f}"


def main():
    selfcheck()
    results = dict(dt=DT,t0=DT*I,td=DT*J,split="train id%3==0",numpy=np.__version__,
                   python=sys.version,script_sha256=digest(__file__),solver_sha256=digest(var.__file__))
    lines = ["# 正时间平移的标量 GEVP", "",
             "运行 python -B lag_test.py。两指数解析投影、秩亏、负信号及独立误差合成自检随脚本执行。","",
             "用每链三块的带权分子和除以相应总权重，跨链也按总和之比计算。取原通道 00 元，构造 Hᵢⱼ(t) = C(t+(i+j)s)，i,j ∈ {0,1}。在训练组 id % 3 = 0 用 Re H(.24) v = λ Re H(.08) v 的最大特征值模态，沿用现有缩放和秩判据。验证组用 Re(vᵀ H v) 和 Re C 做等权 log-OLS，给出裸隙。N8 用 [.24,.60]，N12 用 [.28,.72]。延后窗将下界增加 .08。", "",
             "训练删链重求 v，验证删链固定 v，两组 jackknife 方差分别中心化后相加。差值与窗口漂移均配对。任一次训练失败、非正信号、数值消去或非正隙均使对应拟合不可用。表中 λ 为中心训练值，λ≥1 或次根≤0 提示两衰减模态假设存疑，保留诊断值。SE 比为投影除以同验证组原始误差。利用较晚时间点会改变有效时间支持，漂移小不能单独证明偏差小。未使用 ED。",""]
    for s in (2,1):
        section = f"shift_{s*DT:.2f}"
        results[section] = {}
        lines += [f"## s = {s*DT:.2f}（{'主分析' if s==2 else '敏感性'}）","",
                  "|N|通道|训练两根 小/大|原始|投影|投影减原始|SE 比|原始延后漂移|投影延后漂移|状态|",
                  "|---|---|---|---|---|---|---|---|---|---|"]
        for n in WINDOWS:
            path = DATA/f"new{n}.npz"
            with np.load(path) as f:
                ids,w = f["id"],f["weight"]
                assert len(np.unique(ids))==len(ids) and w.shape==(len(ids),3)
                assert np.isfinite(w).all() and (w>0).all()
                results[f"input{n}"] = dict(sha256=digest(path),n_train=int((ids%3==0).sum()),
                                              n_validation=int((ids%3!=0).sum()))
                for key in CHANNELS:
                    x = f[key]
                    assert x.shape[:2]==w.shape and x.shape[3:]==(2,2) and np.isfinite(x).all()
                    r = analyze(x[:,:,:,0,0].sum(axis=1),w.sum(axis=1),ids,n,s)
                    results[section][f"{n}_{key}"] = r
                    m,d = r["main"],r["later_minus_main"]
                    roots = "/".join(f"{v:.3f}" for v in r["training"].get("eigenvalues",[]))
                    status = m["lag_status"]["status"] if r["training"]["status"]=="SOLVED" else r["training"]["status"]
                    ratio = f"{m['se_ratio']:.2f}" if "se_ratio" in m else "—"
                    lines.append(f"|{n}|{key}|{roots}|{fmt(m['base'])}|{fmt(m['lag'])}|{fmt(m['delta'])}|{ratio}|{fmt(d['base'])}|{fmt(d['lag'])}|{status}|")
        mainfits = [r["main"] for r in results[section].values()]
        ratios_ok = [m["se_ratio"] for m in mainfits if "se_ratio" in m]
        central = sum(m["lag_status"].get("central_bad", False) for m in mainfits)
        deletes = sum(m["lag_status"].get("central_bad") is False for m in mainfits)
        train_fail = sum(m["lag_status"]["status"]=="TRAIN_FAILED" for m in mainfits)
        gain = sum(r<1 for r in ratios_ok)
        lines += ["", f"共 {len(mainfits)} 项，训练失败 {train_fail} 项，中心拟合失败 {central} 项，"
                  f"仅删链拟合失败 {deletes} 项。可比较 {len(ratios_ok)} 项，其中 {gain} 项标准误降低。"
                  "OK 仅表示通过数值拟合检查。估计误差不涵盖谱截断和投影时间有限产生的偏差。",""]
    (HERE/"lag_results.json").write_text(json.dumps(results,indent=2,allow_nan=False),encoding="utf-8")
    (HERE/"lag_results.md").write_text("\n".join(lines),encoding="utf-8")


if __name__ == "__main__":
    main()
