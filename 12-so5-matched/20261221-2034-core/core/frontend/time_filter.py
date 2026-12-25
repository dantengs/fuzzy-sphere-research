"""CF2 single-operator exploratory slopes from complete v4 native chains."""
import argparse
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import analysis, archive, config, operators, protocol
from .crossfit import GROUPS, PAIRS, _deletions, _native, _paired, _estimate


def _train(x, w, b, null):
    total = x.sum(0)
    if np.any(total <= 0):
        return None, "nonpositive"
    # d log(C_j) for the ratio C_j = sum(x_ij)/sum(w_i).
    d = x/total - (w/w.sum())[:, None]
    v = d.T @ d
    if np.min(v.diagonal()) <= (32*np.finfo(float).eps)**2/len(w):
        return None, "unresolved_covariance"
    ridge = np.sqrt(len(b)/len(w))*np.diag(v.diagonal())
    try:
        # a = b + null u. Only the correction is penalized.
        u = np.linalg.solve(null.T @ (v+ridge) @ null, -null.T @ v @ b)
    except np.linalg.LinAlgError:
        return None, "singular_filter"
    a = b+null @ u
    if not np.isfinite(a).all():
        return None, "invalid_filter"
    return a, None


def _log_gain(x, w, b, null):
    """Nested whole-group jackknife. Never regroup surviving chains after a deletion."""
    from functools import lru_cache

    ids = np.arange(len(w)).reshape(2, GROUPS, -1)

    @lru_cache(None)
    def plan(side, omit):
        keep = ids[side, [g for g in range(GROUPS) if g not in omit]].ravel()
        y, wt = x[keep], w[keep]
        a, _ = _train(y, wt, b, null)
        if a is None:
            return np.full_like(b, np.nan), np.full_like(b, np.nan)
        return a, np.log(y.sum(0)/wt.sum())

    values = []
    for pair in PAIRS:
        outer = [frozenset([i-1]) if i else frozenset() for i in pair]
        variance = np.zeros(2)
        for side in (0, 1):
            other, y = plan(1-side, outer[1-side])
            slopes = []
            for group in range(GROUPS):
                if group not in outer[side]:
                    a, z = plan(side, outer[side] | {group})
                    slopes.append([b @ (y+z)/2, (a @ y+other @ z)/2])
            variance += (len(slopes)-1)*np.var(slopes, axis=0)
        values.append(np.log(variance[0]/variance[1]) if np.all(variance > 0) else np.nan)
    return _estimate(values)


def analyze(x, w, dt, *, nested=False):
    """Positive-grid weighted numerators (no equal time), in two preordered folds."""
    x, w = np.asarray(x), np.asarray(w)
    if (x.ndim != 2 or x.shape[1] < 7 or w.shape != (len(x),) or
            len(x) < 2*GROUPS or len(x) % (2*GROUPS) or
            x.dtype.kind not in "iuf" or w.dtype.kind not in "iuf" or
            not np.isfinite(x).all() or not np.isfinite(w).all() or np.any(w <= 0)
            or type(dt) not in (int, float) or not np.isfinite(dt) or dt <= 0):
        raise ValueError("expected finite chain data, equal groups, positive weights and spacing")
    p = x.shape[1]
    width = 2*max(2, int(np.ceil(np.sqrt(p-1)/2)))
    i = (p-1-width)//2
    j = i+width
    b = np.zeros(p)
    b[i], b[j] = 1/width, -1/width
    poly = np.vander(np.linspace(-1., 1., p), 4, increasing=True)
    null = np.linalg.qr(poly, mode="complete")[0][:, 4:]
    plans, raw, filtered = [], [], []
    for data, weights in zip(np.split(x.astype(float), 2), np.split(w.astype(float), 2)):
        batch = []
        for c, wt in _deletions(data, weights):
            a, flag = _train(c, wt, b, null)
            mean = c.sum(0)/wt.sum()
            batch.append(dict(coefficients=a, failure=flag,
                              log_curve=np.log(np.where(mean > 0, mean, np.nan))))
        plans.append(batch)
    for left, right in PAIRS:
        pair = plans[0][left], plans[1][right]
        ctrl, new = [], []
        for train, held in (pair, pair[::-1]):
            y = held["log_curve"]
            a = train["coefficients"]
            ctrl.append((y[i]-y[j])/width)
            new.append(a @ y if a is not None else np.nan)
        raw.append(ctrl)
        filtered.append(new)
    raw = np.array(raw)/dt
    base = _paired(raw, raw)
    estimate = _paired(np.array(filtered)/dt, raw)
    delta = estimate["minus_baseline"]
    if delta["se"] is not None and abs(delta["value"]) > 2*delta["se"]+512*np.finfo(float).eps/dt:
        estimate["warnings"].append("paired_shift")
    gain = None
    if all(row["se"] and "unresolved_error" not in row["warnings"] for row in (base, estimate)):
        gain = (base["se"]/estimate["se"])**2
    log_gain = _log_gain(x.astype(float), w.astype(float), b, null) if nested and gain else None
    return _native(dict(indices=[i+1, j+1], dt=dt, raw=base, filtered=estimate, variance_gain=gain,
                        log_variance_gain=log_gain,
                        training=plans, status="EXPLORATORY_FINITE_TIME"))


def from_chains(folders):
    """Read existing spin block sums. This path never requires a second operator."""
    inputs = []
    fields = set()
    for folder in folders:
        row = analysis._load(folder)
        info, _, _, series = row
        if info["versions"] != config.VERSIONS or info["config"]["n"] < 3:
            raise ValueError("expected v4 chains with all four spin channels")
        # Require the actual bytes and stream to match the config, not only metadata.
        data = archive.read(Path(folder)/"input.bin")
        static = {k: data[k] for k in ("u_hat", "rho", "bridges", "w_anti", "w0", "op_row", "op_value")}
        payload, _, _, hashes = config.encode(info["config"], config.tensors(info["config"], static))
        if sha256(payload).hexdigest() != info["input_sha256"] or hashes != info["arrays"]:
            raise ValueError("inconsistent configuration or stream")
        seen = {v.tobytes() for v in series["field_sha256"]}
        if fields.intersection(seen):
            raise ValueError("field shared across chains")
        fields.update(seen)
        inputs.append(row)
    analysis._checked(inputs)
    cfg = inputs[0][0]["config"]
    inputs.sort(key=lambda x: sha256(("archive-split-v1/"+x[0]["arrays"]["rng_state"]).encode()).digest())
    lag = np.diff(cfg["pairs"], axis=1).ravel()
    grid = np.unique(lag[lag > 0])
    if not len(grid) or not np.array_equal(grid, grid[0]*np.arange(1, len(grid)+1)):
        raise ValueError("expected uniform positive lags from one interval")
    w = np.array([sum(r[2][b]["weight"] for b in analysis.BLOCKS) for r in inputs])
    y = np.stack([sum(r[2][b]["spin"] for b in analysis.BLOCKS) for r in inputs])
    mean = np.stack([y[:, lag == t].mean(axis=1) for t in grid], axis=1)
    channels = {}
    for j, (name, _) in enumerate(operators.widths(cfg["n"])):
        if name in ("phi_perp", "dJ", "tensor_T", "dT"):
            row = analyze(mean[:, :, j].real, w, float(grid[0]*cfg["dt"]), nested=True)
            row["imag_mean"] = (mean[:, :, j].imag.sum(0)/w.sum()).tolist()
            channels[name] = row
    return dict(status="EXPLORATORY_FINITE_TIME", schema="cf2-native/1", runtime=protocol.runtime(),
                chains=[r[1] for r in inputs], channels=channels, grid=grid.tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chains", nargs="+", type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    out = args.output.parent.resolve(strict=True)/args.output.name
    if protocol.SOURCE in out.parents or any(p.resolve() in out.parents for p in args.chains):
        parser.error("write outside the source and chain directories")
    payload = archive.canon(from_chains(args.chains))
    with out.open("xb") as stream:
        stream.write(payload+b"\n")
