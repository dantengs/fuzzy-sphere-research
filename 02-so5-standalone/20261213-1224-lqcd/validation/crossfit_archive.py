"""Read only pinned configuration and block sums of the exploratory 20261212 archive."""
from hashlib import sha256
import io
import json
from pathlib import Path
import re

import numpy as np

from frontend import archive, config, rng
from frontend.anchor_measure import _crossfit
from frontend.crossfit import PAIRS, _paired, _native, _deletions
from frontend.statistics import covariance_factor
from .mask_archive import CHANNELS, _order


def _array(z, name, shape, dtype):
    if name not in z:
        raise ValueError("missing archive array " + name)
    a = z[name]
    if (a.shape != shape or a.dtype != np.dtype(dtype)
            or (a.dtype.kind != "U" and not np.isfinite(a).all())):
        raise ValueError("invalid archive array " + name)
    return a


def _order_and_check(z, cfg, count, seen):
    if not np.array_equal(_array(z, "id", (count,), "<i8"), np.arange(count)):
        raise ValueError("incomplete or disordered chain IDs")
    keys = {}
    for name in ("streams", "run", "trajectory", "checkpoint"):
        ids = _array(z, name, (count,), "<U64").tolist()
        if (any(not re.fullmatch("[0-9a-f]{64}", v) for v in ids)
                or len(set(ids)) != count or seen[name].intersection(ids)):
            raise ValueError("invalid or reused " + name)
        seen[name].update(ids)
        keys[name] = ids

    fields = _array(z, "field_sha256", (count, 3 * cfg["block_length"], 32), "u1")
    for i, row in enumerate(fields):
        state = rng.initial_state(cfg["root_seed"], cfg["task_id"], i)
        stream = archive.identity([state.dtype.str, state.shape, sha256(state.tobytes()).hexdigest()])
        if stream != keys["streams"][i]:
            raise ValueError("stream does not match the registered chain")
        if sha256(row.tobytes()).hexdigest() != keys["trajectory"][i]:
            raise ValueError("invalid trajectory digest")
        # Rejections may repeat a field within one Markov chain.
        hashes = set(np.ascontiguousarray(row).view("V32").ravel().tolist())
        if seen["fields"].intersection(hashes):
            raise ValueError("measurement field shared across chains")
        seen["fields"].update(hashes)
    return sorted(range(count), key=lambda i: _order(keys["streams"][i]))


def _drift(x, weights):
    """Last minus first weighted block mean with paired whole-chain deletion."""
    w = weights.reshape(weights.shape + (1,) * (x.ndim - 2))
    total, denominator = x.sum(axis=0), w.sum(axis=0)
    center = total / denominator
    delete = (total - x) / (denominator - w)
    factor = covariance_factor(delete[:, -1] - delete[:, 0])
    return dict(delta=(center[-1] - center[0]).tolist(),
                se=np.linalg.norm(factor, axis=0).tolist())


def _odd_check(raw, weight, dt):
    """Only the first reflection control is still observable after anchor averaging."""
    width = 2*max(2, int(np.ceil(np.sqrt(raw.shape[1]-2)/2)))
    lo = 1+(raw.shape[1]-2-width)//2
    x = raw[:, [lo, lo+width]].real
    folds = [list(_deletions(v, w)) for v, w in zip(np.split(x, 2), np.split(weight, 2))]
    slopes, plans = [], []
    for i, j in PAIRS:
        a, b = folds[0][i], folds[1][j]
        fold = np.repeat([0, 1], [len(a[0]), len(b[0])])
        data = np.concatenate((a[0], b[0]))
        w = np.concatenate((a[1], b[1]))
        y = data[:, :, 0, 0]
        z = (data[:, :, 0, 1]-data[:, :, 1, 0])/2
        beta = np.stack([_crossfit(y[:, t], z[:, t, None], w, fold)[1][:, 0] for t in (0, 1)], axis=1)
        plans.append(beta)
        both = np.stack((y, y-z*beta[fold]))
        means = np.stack([both[:, fold == f].sum(axis=1)/w[fold == f].sum() for f in (1, 0)])
        logs = np.log(np.where(means > 0, means, np.nan))
        slopes.append((logs[..., 0]-logs[..., 1])/(width*dt))
    base, corrected = np.moveaxis(np.array(slopes), -1, 0)
    return _native(dict(bounds=[lo, lo+width], beta_by_held_fold=plans,
                        raw=_paired(base, base), corrected=_paired(corrected, base)))


def _size(z, cfg, count, seen):
    nt, extra = divmod(len(cfg["pairs"]), 4)
    if (extra or [b-a for a, b in cfg["pairs"]] != np.repeat(np.arange(nt), 4).tolist()
            or cfg["g"] != 1 or cfg["chain_id"] != 0 or cfg["bridge_weight"] <= 0):
        raise ValueError("expected the four-anchor archive at g=1")
    if len(z.files) != len(set(z.files)):
        raise ValueError("duplicate array name")
    order = _order_and_check(z, cfg, count, seen)
    b = cfg["block_length"]
    weights = _array(z, "weight", (count, 3), "<f8")
    w2 = _array(z, "w2", (count,), "<f8")
    w = weights.sum(axis=1)
    tol = 64 * np.finfo(float).eps
    if (np.any(weights <= 0) or np.any(weights > b) or np.any(w2 <= 0)
            or np.any((weights**2).sum(axis=1) / b > w2 * (1 + tol))
            or np.any(w2 > w * (1 + tol))):
        raise ValueError("invalid bridge weight moments")
    wall, probe = [_array(z, name, (count,), "<f8") for name in ("wall", "probe_time")]
    if np.any(wall <= 0) or np.any(probe <= 0):
        raise ValueError("invalid timing")
    checks = {k for k in z.files if k.startswith("error_")}
    required = {"error_" + prefix + ch for prefix in ("", "weighted_", "sum_") for ch in CHANNELS}
    if not required.issubset(checks):
        raise ValueError("missing archived replay checks")
    errors = np.stack([_array(z, k, (count,), "<f8") for k in sorted(checks)])
    if np.any(errors < 0) or np.any(errors > 1e-9):
        raise ValueError("invalid archived replay error")
    drift = {key: _drift(_array(z, key, (count, 3), "<c16").real, weights)
             for key in ("energy", "m2")}
    # Timings and Kish diagnostics pertain to the entire size, shared across channels.
    info = dict(n=cfg["n"], dt=cfg["dt"], config=cfg, chains=count, order=order,
                wall_s=float(wall.sum()), probe_s=float(probe.sum()), replay_max=float(errors.max()),
                kish_chains=float(w.sum()**2 / (w @ w)),
                kish_measurements=float(w.sum()**2 / w2.sum()),
                max_chain_weight_share=float(w.max() / w.sum()))
    for key in CHANNELS:
        data = _array(z, key, (count, 3, nt, 2, 2), "<c16")
        native = _array(z, "native_" + key, (count, 3, nt), "<c16")
        projected = data[..., 0, 0]
        norm = np.maximum(1., np.maximum(abs(projected), abs(native)))
        error = float(np.max(abs(projected - native) / norm))
        numerator = data.sum(axis=1)
        total = numerator.sum(axis=0)
        imag = float(np.max(abs(total.imag)))
        if error > 1e-9 or imag > 1e-9 * np.max(abs(total)):
            raise ValueError("native or imaginary mismatch in " + key)
        # Input already includes one bridge weight and the mean over M and anchors.
        c = 0.5 * (numerator.real + numerator.real.swapaxes(-1, -2))
        record = dict(info, channel=key, native_max=error, max_abs_imag_mean=imag / float(w.sum()),
                      odd_control=_odd_check(numerator[order], w[order], cfg["dt"]),
                      last_minus_first=dict(drift, raw_00=_drift(native.real, weights)))
        yield record, c[order], w[order]


def load(source: Path, pin: str):
    """Return (metadata, weighted real symmetric numerator, weight) for all eight cases.

    The first axis follows the stream hash order. No global rescaling or division
    is performed on fit inputs. Drift statistics never enter the fit.
    """
    source = Path(source)
    manifest = (source / "SHA256SUMS").read_bytes()
    if sha256(manifest).hexdigest() != pin:
        raise ValueError("source manifest pin mismatch")
    expected = {}
    for line in manifest.decode().splitlines():
        if line.strip():
            h, name = line.split(None, 1)
            if name in expected:
                raise ValueError("duplicate manifest entry")
            expected[name] = h

    def read(name):
        data = (source / name).read_bytes()
        if sha256(data).hexdigest() != expected.get(name):
            raise ValueError("source digest mismatch " + name)
        return data

    seen = {k: set() for k in ("streams", "run", "trajectory", "checkpoint", "fields")}
    result = []
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        for n, count in ((8, 384), (12, 768)):
            cfg = config.validate(json.loads(read(f"n{n}.json"))["config"])
            if cfg["n"] != n:
                raise ValueError("archive size mismatch")
            with np.load(io.BytesIO(read(f"new{n}.npz")), allow_pickle=False) as z:
                result.extend(_size(z, cfg, count, seen))
    return result
