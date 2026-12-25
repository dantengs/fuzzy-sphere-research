"""Paired self-normalized chain jackknife. Only the chain index is resampled."""
from pathlib import Path
import csv
import json
import sys
import numpy as np

BASE = Path(__file__).resolve().parent
PLAN = json.loads((BASE/"plan.json").read_text())
WINDOWS = PLAN["windows"]
# Mean C++ timings per 288-measurement baseline chain, supplied by the main reviewer.
PRODUCTION = dict(sampling_s=21.0152830679, green_s=1.5327490324,
                  contraction_s=0.0906157130, checkpoint_s=0.03291054)


def check(ok, message):
    if not ok:
        raise RuntimeError(message)


def write(path, rows):
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def full_delete(x):
    # First entry is the full sum. Sum the retained rows directly on each deletion.
    return np.stack([x.sum(axis=0)] + [np.delete(x,i,axis=0).sum(axis=0) for i in range(len(x))])


def ratios(a, name):
    den = full_delete(a[name+"_den"])
    check(np.all(den>0), "invalid normalization")
    r = {}
    for k in ("one","late","two","j","energy"):
        x = a[name+"_"+k]
        r[k] = full_delete(x) / den.reshape((-1,) + (1,)*(x.ndim-1))
    r["disc"] = r["late"][..., :,None] * r["one"][...,None,:]
    r["conn"] = r["two"] - r["disc"]
    check(all(np.isfinite(v).all() for v in r.values()), "invalid mean")
    return r


def factors(x):
    d = x[1:] - x[1]
    return (d - d.mean(axis=0))*np.sqrt((len(d)-1)/len(d))


def se(x):
    return np.linalg.norm(factors(x), axis=0)


def divide(a,b):
    return float(a/b) if b>0 else None


def block(r):
    c = r["conn"].real[...,1:,1:]
    return (c + np.swapaxes(c,-1,-2)) / 2


def metric(name, start, stop, p, b, cost):
    xp = p[:,start:stop+1].sum(axis=1)
    xb = b[:,start:stop+1].sum(axis=1)
    row = dict(window=name, first=start, last=stop)
    for label, x in (("point",xp), ("orbit",xb), ("change",xb-xp)):
        err = se(x)
        norm, sigma = np.linalg.norm(x[0]), np.linalg.norm(err)
        row.update({label+"_norm": norm, label+"_err": sigma, label+"_snr": divide(norm,sigma)})
        for i,j in ((0,0),(0,1),(1,1)):
            key = label+"_"+str(2+2*i)+str(2+2*j)
            row.update({key:x[0,i,j], key+"_se":err[i,j], key+"_abs_snr":divide(abs(x[0,i,j]),err[i,j])})
    for label in ("", "_22", "_24", "_44"):
        suffix = label+"_se" if label else "_err"
        factor = divide(row["point"+suffix], row["orbit"+suffix])
        row["se_gain"+label] = factor
        row["equal_variance_gain"+label] = None if factor is None else factor**2 / cost
    return row


def pool(out):
    meta, data, rotations = [], [], []
    for i in range(64):
        d = out/("pilot" if i < 5 else "main")
        m = json.loads((d/f"c{i:02d}.json").read_text())
        check(m["chain"] == i and m["record"] == 144, "chain order")
        with np.load(d/f"c{i:02d}.npz", allow_pickle=False) as f:
            a = {k:f[k] for k in f.files if not k.startswith("shift_")}
            w = np.exp(a["logW"]-np.logaddexp.reduce(a["logW"]))
            q = np.exp(a["log0"]-np.logaddexp.reduce(a["log0"]))
            # Independent direction of calculation, aggregating complex numerators directly.
            ratio = np.exp(a["log0"]-np.logaddexp.reduce(a["logW"]))
            check(len(w)==200 and abs(a["orbit_den"]-ratio.sum())<1e-11, "orbit normalization")
            for key in ("one","late","two","j","energy"):
                x = f["shift_"+key]
                direct = (x * ratio.reshape((-1,)+(1,)*(x.ndim-1))).sum(axis=0)
                check(np.allclose(direct,a["orbit_"+key],atol=2e-10,rtol=2e-10), "conditional numerator")
            rotations.append(dict(chain=i, point_den=a["point_den"], orbit_den=a["orbit_den"],
                                  physical_concentration_count=1/(q@q), bridge_concentration_count=1/(w@w),
                                  original_physical_share=q[0], peak_physical_share=q.max()))
        data.append(a)
        meta.append(m)
    for key in ("chain","field","run_id"):
        check(len({r[key] for r in meta})==64, "duplicate "+key)
    a = {k:np.stack([r[k] for r in data]) for k in data[0]}
    point, orbit = (ratios(a,k) for k in ("point","orbit"))
    result = out/"pooled"
    result.mkdir()
    np.savez(result/"estimates.npz", **{mode+"_"+k:v for mode,d in (("point",point),("orbit",orbit)) for k,v in d.items()})
    np.savez(result/"inputs.npz", **a)
    write(result/"orientation.csv", rotations)
    write(result/"resources.csv", [{k:v for k,v in m.items() if k!="errors"} for m in meta])
    metric_names = ("orbit_cpu_s","point_cpu_s","orbit_wall_s","point_wall_s","replay_wall_s","elapsed_s")
    avg = {k:np.mean([r[k] for r in meta]) for k in metric_names}
    baseline = {k:v/288 for k,v in PRODUCTION.items()}
    base_s = sum(baseline.values())
    # Proxy with identical sampling work and checkpoint cost. It excludes mask replay.
    paired_s = baseline["sampling_s"] + baseline["checkpoint_s"] + avg["orbit_cpu_s"]
    cost = paired_s/base_s
    summary = dict(chains=64, shifts_per_field=200, record=144, tau_unit=.08, per_measurement_s=baseline,
                   production_s=base_s, conditional_estimate_s=paired_s, cost_ratio=cost, required_se_gain=np.sqrt(cost),
                   mean_resources=avg, max_worker_rss_kib=max(x["worker_rss_kib"] for x in meta),
                   max_child_rss_kib=max(x["child_rss_kib"] for x in meta),
                   max_errors={k:max(x["errors"].get(k,0.) for x in meta) for k in meta[0]["errors"]},
                   n_promoted=sum(x["promoted"] for x in meta))
    for label in ("point","orbit"):
        den = a[label+"_den"]
        summary[label+"_den_mean"] = float(den.mean())
        summary[label+"_den_kish"] = float(den.sum()**2/(den@den))
    ps, bs = block(point), block(orbit)
    write(result/"windows.csv", [metric(k,i,j,ps,bs,cost) for k,(i,j) in WINDOWS.items()])
    write(result/"cuts.csv", [metric("cut",i,i,ps,bs,cost) for i in range(12)])
    rows = []
    for k in point:
        for part, project in (("Re",np.real),("Im",np.imag)):
            p,b = project(point[k]),project(orbit[k])
            for idx in np.ndindex(p.shape[1:]):
                x,y = p[(slice(None),)+idx], b[(slice(None),)+idx]
                j = idx[0] if idx else 0
                rows.append(dict(channel=k, part=part, family=k!="disc", j=j, tau=round(.08*j,4),
                                 modes="".join(str(2*i) for i in idx[1:]), point=x[0], point_se=se(x),
                                 orbit=y[0], orbit_se=se(y), change=(y-x)[0], paired_se=se(y-x)))
    check(sum(x["family"] for x in rows)==602, "raw family")
    write(result/"entries.csv",rows)
    with (result/"summary.json").open("x") as f:
        json.dump(summary,f,indent=2,allow_nan=False)


if __name__ == "__main__":
    pool(Path(sys.argv[1]))
