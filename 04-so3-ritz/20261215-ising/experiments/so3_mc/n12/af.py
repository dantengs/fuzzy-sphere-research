"""N=12 determinant pilot. Call only inside the sealed worker."""
import hashlib
from itertools import combinations
import json
import math
import os
from pathlib import Path
import sys

import numba
import numpy as np
import scipy
from scipy.special import stdtrit

import fields

HERE = Path(__file__).resolve().parent
PLAN = (HERE / "af.json").read_bytes()
C = json.loads(PLAN)
JOBS = ("af04a", "af04b", "af02a", "af02b")
NAMES = ("vac", "J", "phi")
G, W, T = C["groups"], C["walkers"], len(C["theta"])
THREADS = (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMBA_NUM_THREADS",
    "OMP_NUM_THREADS",
)


def require(ok):
    if not ok:
        raise ValueError("invalid AF pilot input or invariant")


def environment():
    versions = (
        sys.version.split()[0],
        np.__version__,
        scipy.__version__,
        numba.__version__,
    )
    require(versions == ("3.9.25", "2.0.2", "1.13.1", "0.60.0"))
    require(all(os.environ.get(k) == "1" for k in THREADS))
    require(os.environ.get("SLURM_CPUS_PER_TASK", "1") == "1")
    require(numba.config.NUMBA_NUM_THREADS == 1)
    require(Path(fields.__file__).resolve() == HERE.parent / "fields.py")
    forbidden = {"reference", "dqcp_v2.ed", "dqcp_v2.operators"}
    require(not forbidden.intersection(sys.modules))
    require(tuple(C["channels"]) == fields.NAMES == NAMES)
    require(C["n"] == 12 and C["g"] == 1)
    require((G, W, T) == (64, 96, 4) and C["replay_group"] == 0)
    require(C["theta"] == [0.08, 0.16, 0.24, 0.32])
    require(C["primary"] == [0, 0.08])
    require(C["legacy"] == [0.16, 0.24])
    require(C["primary_tests"] == 2 * len(JOBS))
    require(set(C["jobs"]) == set(JOBS))
    require([C["jobs"][j]["dt"] for j in JOBS]
            == [0.04, 0.04, 0.02, 0.02])
    seeds = {C["jobs"][j]["seed"] for j in JOBS}
    require(len(seeds) == len(JOBS))
    require(all(s // 10000 == 411212 for s in seeds))
    require((HERE / "af.json").read_bytes() == PLAN)
    return versions


def identifiers(label):
    job = C["jobs"][label]
    keys = [
        [job["seed"], C["n"], round(job["dt"] * 10000), i]
        for i in range(G)
    ]
    return dict(
        keys=np.array(keys, dtype="<u8"),
        config_sha256=np.frombuffer(
            hashlib.sha256(PLAN).digest(), dtype="u1"
        ),
    )


def draw(prop, key):
    seq = np.random.SeedSequence(key.tolist())
    rng = np.random.Generator(np.random.PCG64DXSM(seq))
    return fields.group(prop, C["theta"], W, rng)


def same(x, y):
    return (
        x.dtype == y.dtype
        and x.shape == y.shape
        and x.tobytes() == y.tobytes()
    )


def read_raw(label, path):
    ids = identifiers(label)
    with np.load(path, allow_pickle=False) as f:
        require(sorted(f.files) == sorted(["data", "diag", *ids]))
        require(all(same(f[k], v) for k, v in ids.items()))
        data, diag = f["data"], f["diag"]

    require(data.shape == (G, T, 3, 5))
    require(diag.shape == (G, T, 3))
    for x in (data, diag):
        require(x.dtype == np.dtype("<f8"))
        require(x.flags.c_contiguous and np.isfinite(x).all())

    re, im, mag, neg, peak = np.moveaxis(data, -1, 0)
    require(np.all((mag >= 0) & (mag <= peak * (1 + 1e-12))))
    require(np.all(np.hypot(re, im) <= mag * (1 + 1e-12)))
    require(np.all((neg >= 0) & (neg <= 1)))
    require(np.all(abs(W * neg - np.rint(W * neg)) < 1e-12))

    guide, family, error = np.moveaxis(diag, -1, 0)
    require(np.all(guide > 0))
    require(np.all((family >= 1) & (family <= W)))
    require(np.all(family == np.rint(family)))
    require(np.all(np.diff(family, axis=1) <= 0))
    require(np.all((error >= 0) & (error <= C["max_metric_error"])))
    return data, diag


def stats(x):
    require(x.shape == (G + 1,) and np.isfinite(x).all())
    center = x[1:].mean()
    delta = x[1:] - center
    return dict(
        value=float(x[0]),
        se=math.sqrt((G - 1) / G * (delta @ delta)),
        jack_bias=float((G - 1) * (center - x[0])),
    )


def point(raw, replica):
    amp = stats(replica[:, 0])
    flags = []
    if replica[:, 0].min() <= 0:
        flags.append("NONPOSITIVE")

    sign = im = ess = share = None
    if replica[:, 2].min() > 0:
        sign = stats(replica[:, 0] / replica[:, 2])

    if np.any(raw[:, 2] <= 0) or sign is None:
        flags.append("ZERO_MODULUS")
    else:
        im = float(np.max(abs(raw[:, 1]) / raw[:, 2]))
        if im > C["max_relative_imag"]:
            flags.append("IMAGINARY")

    if raw[:, 2].sum() > 0:
        w = raw[:, 2] / raw[:, 2].sum()
        ess, share = float(1 / (w @ w)), float(w.max())
        if ess < G * C["min_ess_fraction"] or share > C["max_share"]:
            flags.append("CONCENTRATION")

    if any(
        s is None or s["value"] < C["min_snr"] * s["se"]
        for s in (amp, sign)
    ):
        flags.append("LOW_SIGNAL")

    return dict(
        amplitude=amp,
        sign=sign,
        effective_groups=ess,
        max_share=share,
        max_relative_imag=im,
        negative_fraction=float(replica[0, 3]),
        max_modulus=float(raw[:, 4].max()),
        flags=flags,
    )


def analysis(data, diag):
    total = data.sum(axis=0, keepdims=True)
    reps = np.concatenate([total / G, (total - data) / (G - 1)])
    crit = float(stdtrit(
        G - 1,
        1 - C["family_alpha"] / (2 * C["primary_tests"]),
    ))
    previous = np.ones((G + 1, 3))
    last_flags = {k: [] for k in NAMES}
    left, windows = 0.0, []

    for i, right in enumerate(C["theta"]):
        points = {
            k: point(data[:, i, j], reps[:, i, j])
            for j, k in enumerate(NAMES)
        }
        flags = {k: v["flags"] for k, v in points.items()}
        current = reps[:, i, :, 0]
        primary = [left, right] == C["primary"]
        slopes = {}

        for j, k in enumerate(NAMES[1:], 1):
            problems = sorted(set(
                last_flags["vac"] + last_flags[k]
                + flags["vac"] + flags[k]
            ))
            item = dict(flags=problems, estimate=None)
            slopes[k] = item
            if problems:
                continue

            start = np.log(previous[:, j]) - np.log(previous[:, 0])
            end = np.log(current[:, j]) - np.log(current[:, 0])
            s = stats((start - end) / (right - left))
            item["estimate"] = s
            se, value = s["se"], s["value"]

            if se <= 0:
                problems.append("ZERO_SE")
            if abs(s["jack_bias"]) > C["max_abs_bias_se"] * se:
                problems.append("LARGE_JACK_BIAS")
            if primary:
                item["interval"] = [value - crit * se, value + crit * se]
                if abs(value) <= crit * se:
                    problems.append("INCLUDES_ZERO")

        windows.append(dict(
            left=left,
            right=right,
            primary=primary,
            points=points,
            slopes=slopes,
            min_families=int(diag[:, i, 1].min()),
            max_metric_error=float(diag[:, i, 2].max()),
        ))
        left, previous, last_flags = right, current, flags

    return dict(critical_t=crit, windows=windows)


def aggregate(paths):
    """Machine only. Supply all four verified raw.npz paths."""
    require(set(paths) == set(JOBS))
    runs = {
        j: analysis(*read_raw(j, Path(paths[j])))
        for j in JOBS
    }
    decisions = {}

    for name in NAMES[1:]:
        items = {
            j: runs[j]["windows"][0]["slopes"][name]
            for j in JOBS
        }
        flags = sorted({f for x in items.values() for f in x["flags"]})
        pairs = []

        if any(x["estimate"] is None for x in items.values()):
            status = "unreportable"
        else:
            for a, b in combinations(JOBS, 2):
                s, t = items[a]["estimate"], items[b]["estimate"]
                diff = s["value"] - t["value"]
                err = math.hypot(s["se"], t["se"])
                pairs.append(dict(a=a, b=b, difference=diff, se=err))
                if abs(diff) > C["max_pair_z"] * err:
                    flags.append("PAIR_DISAGREEMENT")
                if s["value"] * t["value"] <= 0:
                    flags.append("NO_COMMON_SIGN")

            status = (
                "not_resolved" if flags
                else "replicated_nonzero_short_time_slope"
            )

        decisions[name] = dict(
            status=status,
            flags=sorted(set(flags)),
            pairs=pairs,
        )

    result = dict(runs=runs, decisions=decisions)
    json.dumps(result, allow_nan=False)
    return result


def run(label, out):
    require(label in JOBS and out.is_dir() and not any(out.iterdir()))
    data = np.empty((G, T, 3, 5), dtype="<f8")
    diag = np.empty((G, T, 3), dtype="<f8")
    ids = identifiers(label)
    count, phase, replay = 0, "setup", {}

    try:
        versions = environment()
        prop = fields.QuadratureStrang2(
            C["n"], C["g"], C["jobs"][label]["dt"],
            field_dist="gaussian", backend="numba",
        )
        require(prop.backend == "numba" and prop.n_fields == 2208)

        with np.errstate(invalid="raise", over="raise", divide="raise"):
            phase = "sampling"
            for i, key in enumerate(ids["keys"]):
                a, d = draw(prop, key)
                require(a.shape == data.shape[1:])
                require(d.shape == diag.shape[1:])
                require(a.dtype == d.dtype == data.dtype)
                data[i], diag[i] = a, d
                count += 1
                require(np.isfinite(a).all() and np.isfinite(d).all())

            phase = "archive"
            path = out / "raw.npz"
            np.savez_compressed(path, data=data, diag=diag, **ids)
            x, y = read_raw(label, path)
            require(same(data, x) and same(diag, y))

            phase = "replay"
            k = C["replay_group"]
            a, d = draw(prop, ids["keys"][k])
            replay = dict(replay_data=a, replay_diag=d)
            require(same(a, x[k]) and same(d, y[k]))

            phase = "analysis"
            result = analysis(x, y)

        require(environment() == versions)
        phase = "summary"
        result.update(
            label=label,
            config=C,
            versions=versions,
            backend=prop.backend,
            threads={k: os.environ[k] for k in THREADS},
            replay=True,
            raw_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        )
        with (out / "summary.json").open("x", encoding="utf-8") as f:
            json.dump(result, f, sort_keys=True, allow_nan=False)

    except BaseException as exc:
        np.savez_compressed(
            out / "failed.npz",
            phase=phase,
            error=type(exc).__name__,
            label=label,
            rows=count,
            data=data[:count],
            diag=diag[:count],
            **ids,
            **replay,
        )
        raise
