"""LQ1 predeclared exploratory PP1 fits and paired, independent depth check."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import time

import numpy as np
from scipy.special import softmax
from scipy.stats import t

from . import archive, protocol, lqcd_input, lqcd_depth
from .lqcd_fit import I, J, STEP, WINDOWS, fit, metric, moments, failure, NUMERICAL
from .physical_statistics import _clean, _gevp


GROUPS = 16
K = (1, 2, 3)


def geometry(y):
    """Use the actual PP1 three-column direction for the paired baseline."""
    d = y[0].diagonal()
    scale = 1/np.sqrt(np.where(d > 0, d, np.nan))
    v, e, transfer = _gevp(y[None], scale[None])
    g = y[0]*scale[:, None]*scale
    schur = np.nan
    if np.isfinite(g).all() and e[0, 0] > 0:
        schur = g[2, 2]-g[2, :2]@np.linalg.solve(g[:2, :2], g[:2, 2])
    return dict(direction=v[0], metric=e[0], transfer=transfer[0], contact_residual=schur)


def baseline(y, v):
    curve = v@y@v
    logs = np.log(np.where(curve > 0, curve, np.nan))
    out = {}
    for width in (5, 8):
        j = np.arange(width)-(width-1)/2
        for band, section in (("early", logs[1:1+width]), ("late", logs[-width:])):
            out[f"{band}.pp{width}"] = -(section@j)/(j@j*STEP)
    return out


def _lowest(row):
    return row["energy"][0] if row["energy"] is not None else np.nan


def train(x, w, shrink):
    y, cov = moments(x, w)
    info = geometry(y)
    info.update(n=len(w), shrink=shrink, models={}, weights={}, raw_eigenvalues=[])
    matrices = {}
    s = np.sqrt(cov.diagonal())
    if (s > 0).all():
        r = cov/s[:, None]/s
        info["raw_eigenvalues"] = np.linalg.eigvalsh(r)
    for band, (starts, hi) in WINDOWS.items():
        scores = {}
        for lo in starts:
            section = slice(6*(lo-1), 6*hi)
            try:
                a = metric(cov[section, section], shrink)
            except NUMERICAL:
                a = None
            matrices[band, lo] = a
            for k in K:
                key = f"{band}.{lo}.{k}"
                row = fit(y[lo:hi+1, I, J], a, k) if a is not None else failure("metric")
                score = np.nan if row["loss"] is None else row["loss"]+8*k+12*(lo-starts[0])
                info["models"][key] = dict(row, score=score, lo=lo, hi=hi, states=k)
                scores[key] = score
        values = np.array(list(scores.values()))
        weights = softmax(-values/2) if np.isfinite(values).all() else np.full_like(values, np.nan)
        info["weights"][band] = dict(zip(scores, weights))
    return info, matrices


def evaluate(training, x, w):
    info, matrices = training
    y = x.sum(0)/w.sum()
    values = baseline(y, info["direction"])
    models, quality = {}, {}
    for band, weights in info["weights"].items():
        for key in weights:
            row = info["models"][key]
            lo, hi, k = row["lo"], row["hi"], row["states"]
            a = matrices[band, lo]
            models[key] = (fit(y[lo:hi+1, I, J], a*np.sqrt(len(w)/info["n"]), k)
                           if a is not None else failure("metric"))
            values[key] = _lowest(models[key])
            if lo == WINDOWS[band][0][0]:
                values[f"{band}.k{k}"] = values[key]
        avg = sum(wt*values[m] for m, wt in weights.items())
        values[band+".avg"] = avg
        spread = np.sqrt(sum(wt*(values[m]-avg)**2 for m, wt in weights.items()))
        quality[band] = dict(spread=spread)
        for warning in ("weak", "high_loss", "boundary"):
            for role, rows in (("train", info["models"]), ("eval", models)):
                quality[band][role+"_"+warning] = sum(
                    wt for m, wt in weights.items() if warning in rows[m]["warnings"])
    for key in ("avg", "pp5", "pp8", "k1", "k2", "k3"):
        values["drift."+key] = values["late."+key]-values["early."+key]
    return dict(n=len(w), models=models, values=values, quality=quality)


def _drop(data, group):
    if group is None:
        return data
    x, w = data
    if len(w) % GROUPS:
        raise ValueError("unequal delete groups")
    keep = np.arange(len(w))//(len(w)//GROUPS) != group
    return x[keep], w[keep]


def _case(args):
    samples, role, group, shrink = args
    training = train(*_drop(samples["train"], group if role == "train" else None), shrink)
    out = dict(train=training[0], deleted=role, group=group, shrink=shrink)
    for key in samples:
        if key != "train":
            out[key] = evaluate(training, *_drop(samples[key], group if key == role else None))
    return out


def estimate(center, deletes, family=1):
    """Independent stratified delete-group jackknife, on already paired differences."""
    variances = {}
    failures = 0
    for name, x in deletes.items():
        a = np.array(x)
        if len(a) != GROUPS:
            raise ValueError("missing deletion")
        failures += int(np.count_nonzero(~np.isfinite(a)))
        variances[name] = (GROUPS-1)*np.var(a)
    valid = np.isfinite(center) and not failures
    se = np.sqrt(sum(variances.values())) if valid else np.nan
    radius = t.ppf(1-.025/family, GROUPS-1)*se
    return dict(value=center, se=se, failed_deletes=failures, variance=variances,
                interval=[center-radius, center+radius], family=family)


def _bounds(interval):
    a, b = interval
    if not np.isfinite(interval).all():
        return np.nan, np.nan
    return (0. if a <= 0 <= b else min(abs(a), abs(b)), max(abs(a), abs(b)))


def summarize(rows, roles):
    central = rows[0]
    deletions = {role: [r for r in rows if r["deleted"] == role] for role in roles}
    result = {}
    for side in roles[1:] + (["difference"] if "short" in roles else []):
        relevant = roles if side == "difference" else ["train", side]
        table = {}
        for key in central["long"]["values"]:
            def value(row):
                if side == "difference":
                    return row["short"]["values"][key]-row["long"]["values"][key]
                return row[side]["values"][key]
            family = 1
            if side == "long" and key in ("drift.avg", "drift.pp5", "drift.pp8"):
                family = 6
            if side == "difference" and key == "all.avg":
                family = 2
            table[key] = estimate(value(central), {
                role: [value(r) for r in deletions[role]] for role in relevant}, family)
        result[side] = table
    long = result["long"]
    _, upper = _bounds(long["drift.avg"]["interval"])
    result["improvement"] = {name: bool(
        upper < _bounds(long["drift."+name]["interval"])[0] and
        long["late.avg"]["se"] <= long["late."+name]["se"]) for name in ("pp5", "pp8")}
    return result


def raw_comparison(samples):
    """Unprojected matrix changes, including contact, without any fitted direction."""
    def mean(data):
        x, w = data
        return x.sum(0)[:, I, J]/w.sum()
    tables = {}
    for side in ("long", "short"):
        data = samples[side]
        tables[side] = mean(data), np.array([mean(_drop(data, i)) for i in range(GROUPS)])
    y, a = tables["short"]
    z, b = tables["long"]
    delta = y-z
    se = np.sqrt((GROUPS-1)*(a.var(0)+b.var(0)))
    radius = se*t.ppf(1-.025/(2*delta.size), GROUPS-1)
    return dict(short=y, long=z, delta=delta, se=se, radius=radius,
                family=2*delta.size, excluded_zero=int(np.sum(abs(delta) > radius)))


def analyze(samples, pool):
    roles = list(samples)
    tasks = [(samples, None, None, .5)]
    tasks.extend((samples, role, i, .5) for role in roles for i in range(GROUPS))
    tasks.extend((samples, None, None, a) for a in (.25, 1.))
    rows = list(pool.map(_case, tasks))
    report = summarize(rows[:-2], roles)
    if "short" in roles:
        report["matrix"] = raw_comparison(samples)
    return report, rows


def study(root, output, jobs, depth=None, pin=None, seal=None):
    if jobs < 1 or bool(depth) != bool(pin and seal) or (not depth and (pin or seal)):
        raise ValueError("supply jobs >= 1 and either all or none of depth/pin/seal")
    protected = [root.resolve()]
    if depth:
        protected.append(depth.resolve())

    def write(stage):
        result = dict(schema="lqcd-t/1", input=lqcd_input.REPORT, depth=pin, seal=seal,
                      runtime=protocol.runtime(), sizes={}, files={},
                      protocol=archive.digest(protocol.SOURCE/"docs"/"lqcd_protocol.md"))
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            for n in (8, 12):
                start = time.monotonic()
                x, w = lqcd_input.load_pp1(root, n)
                data = dict(train=(x[:128], w[:128]), long=(x[128:], w[128:]))
                if depth:
                    data["short"] = lqcd_depth.load_depth(depth, pin, seal, n)
                report, rows = analyze(data, pool)
                result["sizes"][str(n)] = _clean(report)
                path = stage/f"n{n}_fits.json"
                archive.atomic(path, archive.canon(_clean(rows))+b"\n")
                result["files"][path.name] = archive.digest(path)
                print(f"N={n} processed {len(rows)} cases in {time.monotonic()-start:.2f}s",
                      flush=True)
        result["improved"] = all(all(r["improvement"].values()) for r in result["sizes"].values())
        archive.write_json(stage/"report.json", result)
        digest = archive.digest(stage/"report.json")
        archive.atomic(stage/"COMPLETE", digest.encode())
        return digest
    return protocol.publish(output, write, *protected)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path, help="locked PP1 archive")
    p.add_argument("output", type=Path)
    p.add_argument("--jobs", type=int, default=1)
    p.add_argument("--depth", type=Path, help="sealed independent short study")
    p.add_argument("--pin", help="registered depth plan digest")
    p.add_argument("--seal", help="depth seal digest")
    print(study(**vars(p.parse_args())))


if __name__ == "__main__":
    main()
