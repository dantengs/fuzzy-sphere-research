"""af_verify.py -- independent sealed verification of the N=12 AF pilot.

No import of af, occupation-basis code, ED, or reference estimators.
All numerical evidence belongs exclusively in the private audit directory.
"""

import hashlib
import io
import json
import math
import os
from pathlib import Path
import sys
import warnings
import zipfile

import numpy as np
import scipy
from scipy.special import stdtr, stdtrit


HERE = Path(__file__).resolve().parent
N, G, W = 12, 64, 96
CHANNELS = ("vac", "J", "phi")
TIMES = (0.08, 0.16, 0.24, 0.32)
JOBS = {
    "af04a": (0.04, 4112120401),
    "af04b": (0.04, 4112120402),
    "af02a": (0.02, 4112120201),
    "af02b": (0.02, 4112120202),
}
VERSIONS = ["3.9.25", "2.0.2", "1.13.1", "0.60.0"]
THREADS = (
    "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "NUMBA_NUM_THREADS", "OMP_NUM_THREADS",
)
EXTRA_THREADS = (
    "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
)
SCHEMA = {
    "data": ("<f8", (64, 4, 3, 5)),
    "diag": ("<f8", (64, 4, 3)),
    "keys": ("<u8", (64, 4)),
    "config_sha256": ("|u1", (32,)),
}
CONFIG = dict(
    version="so3-n12-af/1",
    source="4ecd75f",
    n=12,
    g=1,
    channels=list(CHANNELS),
    jobs={k: dict(dt=v[0], seed=v[1]) for k, v in JOBS.items()},
    theta=list(TIMES),
    primary=[0.0, 0.08],
    legacy=[0.16, 0.24],
    groups=64,
    walkers=96,
    replay_group=0,
    min_snr=5.0,
    min_ess_fraction=0.5,
    max_share=0.1,
    max_relative_imag=1e-8,
    max_metric_error=1e-8,
    family_alpha=0.05,
    primary_tests=8,
    max_abs_bias_se=0.5,
    max_pair_z=3.0,
)
TOLERANCES = dict(
    raw_replay="exact C-order bytes",
    discrete_fields="exact",
    summary_rtol=5e-12,
    summary_atol=5e-13,
    explicit_deletion_eps=256,
    walker_bounds=2e-12,
    dense_layer_rtol=5e-11,
    dense_layer_atol=5e-11,
    charge_phase_atol=1e-8,
    dense_projection_rtol=2e-8,
    dense_projection_atol=2e-9,
    identity_atol=2e-11,
    student_tail_atol=2e-12,
)


class IntegrityError(Exception):
    pass


def _need(condition, code):
    if not condition:
        raise IntegrityError(code)


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _unique(pairs):
    d = {}
    for k, v in pairs:
        _need(k not in d, "duplicate_json_key")
        d[k] = v
    return d


def _invalid_constant(value):
    raise IntegrityError("nonfinite_json_constant")


def _json(data):
    return json.loads(
        data.decode("utf-8"),
        object_pairs_hook=_unique,
        parse_constant=_invalid_constant,
    )


def _canonical(value):
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), allow_nan=False
    )


def _match(actual, expected, path):
    _need(type(actual) is type(expected), path + ".type")
    if isinstance(expected, dict):
        _need(set(actual) == set(expected), path + ".keys")
        for key, v in expected.items():
            _match(actual[key], v, path + "." + key)
    elif isinstance(expected, list):
        _need(len(actual) == len(expected), path + ".length")
        for i, v in enumerate(expected):
            _match(actual[i], v, path + "." + str(i))
    elif isinstance(expected, float):
        _need(math.isfinite(actual) and math.isfinite(expected),
              path + ".finite")
        _need(math.isclose(
            actual, expected,
            rel_tol=TOLERANCES["summary_rtol"],
            abs_tol=TOLERANCES["summary_atol"],
        ), path + ".value")
    else:
        _need(actual == expected, path + ".value")


def _keys(label):
    dt, seed = JOBS[label]
    return np.array(
        [[seed, N, round(dt * 10000), g] for g in range(G)],
        dtype="<u8",
    )


def _runtime():
    import numba
    import fields

    actual = [
        sys.version.split()[0], np.__version__,
        scipy.__version__, numba.__version__,
    ]
    _need(actual == VERSIONS, "runtime_versions")
    _need(all(os.getenv(k) == "1" for k in THREADS + EXTRA_THREADS),
          "runtime_threads")
    _need(os.getenv("SLURM_CPUS_PER_TASK", "1") == "1", "cpu_count")
    _need(numba.config.NUMBA_NUM_THREADS == 1, "numba_configuration")
    _need(numba.get_num_threads() == 1, "numba_threads")
    _need(tuple(fields.NAMES) == CHANNELS, "field_channels")
    _need(Path(fields.__file__).resolve() == HERE.parent / "fields.py",
          "fields_origin")
    _need(not {"reference", "dqcp_v2.ed", "dqcp_v2.operators"}
          .intersection(sys.modules), "forbidden_import")
    return fields


def _sources(fields):
    root = HERE.parents[2]
    paths = {
        "af_verify.py": Path(__file__).resolve(),
        "af.json": HERE / "af.json",
        "fields.py": Path(fields.__file__).resolve(),
    }
    for name in ("model", "propagator", "native"):
        mod = sys.modules["dqcp_v2." + name]
        p = Path(mod.__file__).resolve()
        _need(p == root / "reference" / "dqcp_v2" / (name + ".py"),
              "dependency_origin")
        paths[name + ".py"] = p
    return {k: _sha(p.read_bytes()) for k, p in paths.items()}


def _archive(blob):
    arrays = {}
    expected = {k + ".npy" for k in SCHEMA}
    with zipfile.ZipFile(io.BytesIO(blob)) as archive:
        entries = archive.infolist()
        _need(len(entries) == len(expected), "archive_count")
        _need({i.filename for i in entries} == expected, "archive_names")
        for info in entries:
            name = info.filename[:-4]
            dtype, shape = SCHEMA[name]
            size = math.prod(shape) * np.dtype(dtype).itemsize
            _need(size < info.file_size <= size + 4096, "member_size")
            _need(info.compress_type == zipfile.ZIP_DEFLATED,
                  "member_compression")
            stream = io.BytesIO(archive.read(info))
            _need(np.lib.format.read_magic(stream) == (1, 0),
                  "npy_version")
            dims, fortran, dt = np.lib.format.read_array_header_1_0(stream)
            _need(dims == shape and not fortran, "npy_shape_order")
            _need(dt.str == dtype and dt.fields is None
                  and not dt.hasobject, "npy_dtype")
            payload = stream.read()
            _need(len(payload) == size, "npy_payload")
            x = np.frombuffer(payload, dtype=dt).copy().reshape(shape)
            _need(x.flags.c_contiguous, "npy_layout")
            arrays[name] = x
    return arrays


def _bounds(x, d):
    _need(np.isfinite(x).all() and np.isfinite(d).all(), "nonfinite_raw")
    re, im, mag, neg, peak = np.moveaxis(x, -1, 0)
    tol = TOLERANCES["walker_bounds"]
    _need(np.all(mag >= 0) and np.all(peak >= 0), "negative_modulus")
    _need(np.all(mag <= peak * (1 + tol)), "mean_above_max")
    _need(np.all(peak <= W * mag * (1 + tol)), "max_above_sum")
    _need(np.all(np.hypot(re, im) <= mag * (1 + tol)), "triangle")
    _need(np.all((neg >= 0) & (neg <= 1)), "negative_fraction")
    _need(np.all(np.abs(W * neg - np.rint(W * neg)) < 1e-12),
          "fraction_quantization")
    _need(np.all(re >= -(neg + tol) * peak), "negative_count_bound")
    _need(np.all(re <= (1 - neg + tol) * peak), "positive_count_bound")
    guide, family, error = d.T
    _need(np.all(guide > 0), "guide")
    _need(np.all((family >= 1) & (family <= W)), "family_range")
    _need(np.array_equal(family, np.rint(family)), "family_integer")
    _need(np.all(np.diff(family) <= 0), "family_increase")
    _need(np.all((error >= 0) & (error <= 1e-8)), "metric_gate")


def _load(label, source, evidence):
    _need(label in JOBS, "label")
    config_bytes = (HERE / "af.json").read_bytes()
    _need(_canonical(_json(config_bytes)) == _canonical(CONFIG),
          "frozen_configuration")
    raw_path = source / "raw.npz"
    summary_path = source / "summary.json"
    _need(all(p.is_file() and not p.is_symlink()
              for p in (raw_path, summary_path)), "input_files")
    blob = raw_path.read_bytes()
    summary_bytes = summary_path.read_bytes()
    evidence.update(
        raw_sha256=_sha(blob),
        summary_sha256=_sha(summary_bytes),
        config_sha256=_sha(config_bytes),
    )
    summary = _json(summary_bytes)
    expected = dict(
        label=label, config=CONFIG, versions=VERSIONS,
        backend="numba", threads={k: "1" for k in THREADS},
        replay=True, raw_sha256=_sha(blob),
    )
    _need(type(summary) is dict, "summary_object")
    _need(set(summary) == set(expected) | {"critical_t", "windows"},
          "summary_schema")
    _need(_canonical({k: summary[k] for k in expected})
          == _canonical(expected), "summary_header")
    a = _archive(blob)
    _need(a["config_sha256"].tobytes()
          == hashlib.sha256(config_bytes).digest(), "config_digest")
    keys = _keys(label)
    _need(a["keys"].tobytes() == keys.tobytes(), "stream_identifiers")
    _need(len(set(map(tuple, keys.tolist()))) == G, "reused_stream")
    evidence["header_verified"] = True
    evidence["groups"] = []
    for i in range(G):
        x, d = a["data"][i], a["diag"][i]
        item = dict(group=i, key=keys[i].tolist())
        evidence["groups"].append(item)
        _bounds(x, d)
        item.update(
            bounds_verified=True,
            data_sha256=_sha(x.tobytes()),
            diag_sha256=_sha(d.tobytes()),
            families=d[:, 1].astype(int).tolist(),
            guide=d[:, 0].tolist(),
            metric_error=d[:, 2].tolist(),
        )
    return a["data"], a["diag"], summary


def _replicas(data, evidence):
    # Retain the specified float64 summation convention for exact gates.
    # Check every deletion separately by actually omitting its row.
    whole = np.add.reduce(data, axis=0)
    r = np.empty((G + 1,) + data.shape[1:], dtype=np.float64)
    r[0] = whole / G
    extended = data.astype(np.longdouble)
    scale = np.mean(np.abs(extended), axis=0)
    floor = np.finfo(np.float64).tiny
    limit = TOLERANCES["explicit_deletion_eps"] * np.finfo(float).eps
    maximum = 0.0
    for i in range(G + 1):
        if i:
            r[i] = (whole - data[i - 1]) / (G - 1)
            reference = np.delete(extended, i - 1, axis=0).mean(axis=0)
        else:
            reference = extended.mean(axis=0)
        err = float(np.max(np.abs(reference - r[i])
                           / np.maximum(scale, floor)))
        _need(err <= limit, "explicit_deletion")
        maximum = max(maximum, err)
        if i:
            evidence["groups"][i - 1]["deletion_verified"] = True
    evidence["deletion_max_scaled_error"] = maximum
    evidence["longdouble_mantissa_bits"] = int(
        np.finfo(np.longdouble).nmant
    )
    return r


def _jack(values):
    _need(values.shape == (G + 1,) and np.isfinite(values).all(),
          "jackknife_input")
    deleted = values[1:]
    center = float(np.mean(deleted))
    residual = deleted - center
    variance = (G - 1) / G * float(np.dot(residual, residual))
    # Independent scalar reduction checks the jackknife multiplier.
    alternate = math.fsum(float(z) ** 2 for z in residual) * (G - 1) / G
    _need(math.isclose(variance, alternate, rel_tol=5e-14, abs_tol=1e-300),
          "jackknife_variance")
    return dict(
        value=float(values[0]),
        se=math.sqrt(variance),
        jack_bias=float((G - 1) * (center - values[0])),
    )


def _point(x, r):
    amplitude = _jack(r[:, 0])
    sign = None
    if np.all(r[:, 2] > 0):
        sign = _jack(np.divide(r[:, 0], r[:, 2]))
    flags = []
    if not np.all(r[:, 0] > 0):
        flags.append("NONPOSITIVE")
    mag = x[:, 2]
    imaginary = None
    if sign is None or not np.all(mag > 0):
        flags.append("ZERO_MODULUS")
    else:
        imaginary = float(np.max(np.abs(x[:, 1]) / mag))
        if imaginary > 1e-8:
            flags.append("IMAGINARY")
    ess = share = None
    weight_sum = mag.sum()
    if weight_sum > 0:
        proportions = mag / weight_sum
        share = float(max(proportions))
        ess = float(1.0 / np.dot(proportions, proportions))
        if ess < 32 or share > 0.1:
            flags.append("CONCENTRATION")
    if (sign is None or amplitude["value"] < 5 * amplitude["se"]
            or sign["value"] < 5 * sign["se"]):
        flags.append("LOW_SIGNAL")
    return dict(
        amplitude=amplitude,
        sign=sign,
        effective_groups=ess,
        max_share=share,
        max_relative_imag=imaginary,
        negative_fraction=float(r[0, 3]),
        max_modulus=float(np.max(x[:, 4])),
        flags=flags,
    )


def _reduce(data, diag, evidence):
    r = _replicas(data, evidence)
    critical = float(stdtrit(63, 1 - 0.05 / 16))
    _need(abs(float(stdtr(63, -critical)) - 0.05 / 16)
          <= TOLERANCES["student_tail_atol"], "student_tail")
    times = (0.0,) + TIMES
    endpoints = [{name: dict(flags=[]) for name in CHANNELS}]
    means = [np.ones((G + 1, 3))]
    for t in range(4):
        endpoints.append({
            name: _point(data[:, t, j], r[:, t, j])
            for j, name in enumerate(CHANNELS)
        })
        means.append(r[:, t, :, 0])

    windows = []
    for t in range(4):
        slopes = {}
        for j, name in enumerate(CHANNELS[1:], 1):
            excluded = sorted({
                flag
                for side in (t, t + 1)
                for key in ("vac", name)
                for flag in endpoints[side][key]["flags"]
            })
            item = dict(flags=excluded, estimate=None)
            slopes[name] = item
            if excluded:
                continue

            def log_ratio(side):
                m = means[side]
                return np.log(m[:, j]) - np.log(m[:, 0])

            width = times[t + 1] - times[t]
            values = (log_ratio(t) - log_ratio(t + 1)) / width
            s = _jack(values)
            item["estimate"] = s
            v, e = s["value"], s["se"]
            if e <= 0:
                excluded.append("ZERO_SE")
            if abs(s["jack_bias"]) > e / 2:
                excluded.append("LARGE_JACK_BIAS")
            if t == 0:
                radius = critical * e
                item["interval"] = [v - radius, v + radius]
                if abs(v) <= radius:
                    excluded.append("INCLUDES_ZERO")

        windows.append(dict(
            left=times[t],
            right=times[t + 1],
            primary=(t == 0),
            points=endpoints[t + 1],
            slopes=slopes,
            min_families=int(np.min(diag[:, t, 1])),
            max_metric_error=float(np.max(diag[:, t, 2])),
        ))
    return dict(critical_t=critical, windows=windows)


def _verify_summary(data, diag, summary, evidence):
    calculation = _reduce(data, diag, evidence)
    actual = {k: summary[k] for k in ("critical_t", "windows")}
    _match(actual, calculation, "analysis")
    evidence["statistics"] = calculation
    evidence["summary_verified"] = True
    return calculation


def _pauli():
    return (
        np.eye(2, dtype=complex),
        np.array([[0, 1], [1, 0]], complex),
        np.array([[0, -1j], [1j, 0]], complex),
        np.diag([1, -1]).astype(complex),
    )


def _dense_layer(prop, noise, actual):
    # Direct dense multiplication of all 2208 unfused factors.
    pauli = _pauli()
    couplings = (0.75, -0.25, -0.25, 0.25)
    eye = np.eye(24, dtype=complex)
    product = eye.copy()
    phase = 0.0
    for index, xi in enumerate(noise):
        visit, c = divmod(index, 4)
        q = visit
        if visit >= 276:
            q, c = 551 - visit, 3 - c
        u = prop.u_hat[q]
        projector = np.outer(u, u.conj())
        alpha = math.sqrt(prop.dt * abs(couplings[c])) * prop.rho[q] * xi
        z = 1j * alpha if c in (0, 3) else complex(alpha)
        delta = (np.cosh(z) - 1) * pauli[0] + np.sinh(z) * pauli[c]
        product = product @ (eye + np.kron(projector, delta))
        if c == 0:
            phase += 2 * alpha
    residual = float(np.max(np.abs(product - actual)))
    _need(np.allclose(
        product, actual,
        rtol=TOLERANCES["dense_layer_rtol"],
        atol=TOLERANCES["dense_layer_atol"],
    ), "independent_layer")
    phase_error = float(abs(np.linalg.det(actual) - np.exp(1j * phase)))
    _need(phase_error <= TOLERANCES["charge_phase_atol"], "charge_phase")
    return dict(max_layer_error=residual, phase_error=phase_error)


def _mixed_minor(a, b, c, d):
    # Coefficient of xy in det(a + xb + yc + xyd).
    # Replace one bra row and one ket column, including their intersection.
    h = a.shape[0]
    blocks = np.broadcast_to(a, (h, h, h, h)).copy()
    for i in range(h):
        blocks[i, :, i, :] = b[i]
    for j in range(h):
        blocks[:, j, :, j] = c[:, j]
    ii, jj = np.indices((h, h))
    blocks[ii, jj, ii, jj] = d
    with np.errstate(divide="ignore", invalid="ignore", under="ignore"):
        terms = np.linalg.det(blocks)
    _need(np.isfinite(terms).all(), "minor_finiteness")
    return terms.sum()


def _dense_projection(u):
    # Independent 48-mode spin/valley Slater construction.
    # Eight Legendre nodes integrate the polynomial including 1-x^2.
    u = np.asarray(u, dtype=complex)
    full = np.einsum(
        "ivjw,st->isvjtw", u.reshape(N, 2, N, 2), np.eye(2)
    ).reshape(48, 48)
    occupied = np.array([4 * m + f for m in range(N) for f in (0, 3)])
    north = np.eye(48)[:, occupied]
    partner = np.eye(48)[:, occupied ^ 1]
    orbital = np.diag(np.arange(N) - 5.5)
    identity, x, y, z = _pauli()
    # The other six symplectic generators annihilate the north bra.
    generators = [
        np.kron(orbital, np.kron(s, v))
        for s, v in ((x, identity), (y, identity), (z, x), (z, y))
    ]
    left = north.T @ full
    inserted = [(gen @ north).conj().T @ full for gen in generators]
    nodes, weights = np.polynomial.legendre.leggauss(8)
    result = np.zeros(3, complex)
    for angle, w in zip(nodes, weights):
        c = math.sqrt((1 + angle) / 2)
        s = math.sqrt((1 - angle) / 2)
        for direction in (-1, 1):
            right = c * north + direction * s * partner
            overlap = left @ right
            vacuum = np.linalg.det(overlap)
            current = 0j
            for gen, bra in zip(generators, inserted):
                ket = gen @ right
                current += _mixed_minor(
                    overlap, bra @ right, left @ ket, bra @ ket
                )
            result += (3 / 8) * w * (1 - angle ** 2) * np.array(
                [vacuum, current / 10, angle * vacuum]
            )
    return result / np.linalg.det(u)


def _projection_check(u, observed):
    norm = _dense_projection(np.eye(24, dtype=complex))
    m2 = sum((j - 5.5) ** 2 for j in range(N))
    expected = np.array([
        6 / (14 * 15),
        m2 / 5 * 6 / (13 * 14) * (1 + 33 / 15),
        6 / (14 * 15) * 12 / 16,
    ])
    _need(np.allclose(norm, expected, rtol=0,
                      atol=TOLERANCES["identity_atol"]),
          "identity_projection")
    direct = _dense_projection(u) / norm
    _need(np.allclose(
        direct, observed,
        rtol=TOLERANCES["dense_projection_rtol"],
        atol=TOLERANCES["dense_projection_atol"],
    ), "independent_projection")
    return dict(
        identity_error=np.abs(norm - expected).tolist(),
        projection_error=np.abs(direct - observed).tolist(),
        legendre_nodes=8,
        occupied_modes=24,
        nonvanishing_generators=4,
    )


def _replay_group(fields, prop, key, independent):
    # Preserve floating operation order for the byte comparison.
    rng = np.random.Generator(np.random.PCG64DXSM(
        np.random.SeedSequence(key)
    ))
    interval = round(0.08 / prop.dt)
    last = 4 * interval
    u = np.broadcast_to(np.eye(24), (W, 24, 24))
    metric = np.tile([1.0, -1.0], N)
    families = np.arange(W)
    old = np.ones(W)
    scale = 1.0
    data = np.empty((4, 3, 5), dtype="<f8")
    diag = np.empty((4, 3), dtype="<f8")
    extra = {}
    for step in range(1, last + 1):
        noise = rng.standard_normal((W, 2208))
        layer = prop.layer(noise)
        _need(layer.shape == (W, 24, 24)
              and layer.dtype == np.dtype("complex128"), "layer_shape")
        if independent and step == 1:
            extra["layer"] = _dense_layer(prop, noise[0], layer[0])
        candidate = layer @ u
        new = np.abs(np.linalg.det(candidate[:, ::2, ::2])) ** 2
        ratio = new / old
        _need(np.isfinite(ratio).all() and np.all(ratio > 0),
              "replay_guide")

        if step % interval == 0:
            t = step // interval - 1
            weights = fields.weights(candidate)
            _need(weights.shape == (W, 3), "weights_shape")
            if independent and t == 0:
                extra["projection"] = _projection_check(
                    candidate[0], weights[0]
                )
            z = scale * weights / old[:, None]
            _need(np.isfinite(z).all(), "walker_finiteness")
            modulus = np.abs(z)
            data[t, :, 0] = z.real.mean(axis=0)
            data[t, :, 1] = z.imag.mean(axis=0)
            data[t, :, 2] = modulus.mean(axis=0)
            data[t, :, 3] = (z.real < 0).mean(axis=0)
            data[t, :, 4] = modulus.max(axis=0)
            gram = (candidate.conj().swapaxes(1, 2) * metric) @ candidate
            error = np.max(np.abs(gram - np.diag(metric)))
            _need(error <= 1e-8, "replay_metric")
            diag[t] = [
                scale * ratio.mean(),
                np.unique(families).size,
                error,
            ]

        if step != last:
            scale *= ratio.mean()
            order = rng.permutation(W)
            cumulative = np.cumsum(ratio[order])
            positions = (np.arange(W) + rng.random()) * (cumulative[-1] / W)
            parents = order[np.searchsorted(cumulative, positions)]
            u = candidate[parents]
            old = new[parents]
            families = families[parents]

    return data, diag, extra


def _replay(label, fields, data, diag, evidence):
    dt, seed = JOBS[label]
    prop = fields.QuadratureStrang2(
        N, 1, dt, field_dist="gaussian", backend="numba"
    )
    _need(prop.backend == "numba" and prop.use_numba
          and prop.field_dist == "gaussian", "backend")
    _need((prop.n, prop.g, prop.dt, prop.n_points, prop.n_fields)
          == (12, 1.0, dt, 276, 2208), "propagator_configuration")
    _need(prop.active_channels == (0, 1, 2, 3), "active_channels")
    _need(np.array_equal(prop.couplings, [0.75, -0.25, -0.25, 0.25]),
          "coupling_signs")
    _need(prop.u_hat.shape == (276, 12) and prop.rho.shape == (276,),
          "quadrature_shape")
    _need(np.all(prop.rho > 0)
          and abs(float(prop.rho @ prop.rho) - 23) < 1e-11,
          "quadrature_scale")
    evidence["replayed_groups"] = 0
    for i in range(G):
        evidence["active_group"] = i
        key = [seed, 12, round(dt * 10000), i]
        x, d, extra = _replay_group(fields, prop, key, i == 0)
        item = evidence["groups"][i]
        item.update(
            replay_data_sha256=_sha(x.tobytes()),
            replay_diag_sha256=_sha(d.tobytes()),
        )
        _need(x.tobytes() == data[i].tobytes(), "group_data_bytes")
        _need(d.tobytes() == diag[i].tobytes(), "group_diag_bytes")
        item["byte_replay_verified"] = True
        if extra:
            item["independent_checks"] = extra
        evidence["replayed_groups"] += 1
    del evidence["active_group"]
    evidence["coverage"] = dict(
        groups=G,
        walkers_per_group=W,
        layers_per_group=round(0.32 / dt),
        walker_layers=G * W * round(0.32 / dt),
        raw_statistics=int(data.size),
        diagnostics=int(diag.size),
        paired_deletions=G,
        endpoints=4,
        channels=3,
        target_windows=8,
        independent_layer_samples=1,
        independent_projection_samples=1,
        independent_identity_checks=1,
    )


def _combined_decisions(runs):
    decisions = {}
    labels = tuple(JOBS)
    for name in CHANNELS[1:]:
        primary = [runs[k]["windows"][0]["slopes"][name] for k in labels]
        reasons = {f for item in primary for f in item["flags"]}
        estimates = [item["estimate"] for item in primary]
        pairs = []
        if any(s is None for s in estimates):
            status = "unreportable"
        else:
            positive = all(s["value"] > 0 for s in estimates)
            negative = all(s["value"] < 0 for s in estimates)
            if not (positive or negative):
                reasons.add("NO_COMMON_SIGN")
            for i in range(4):
                for j in range(i + 1, 4):
                    a, b = estimates[i], estimates[j]
                    difference = a["value"] - b["value"]
                    uncertainty = math.hypot(a["se"], b["se"])
                    pairs.append(dict(
                        a=labels[i], b=labels[j],
                        difference=difference, se=uncertainty,
                    ))
                    if abs(difference) > 3 * uncertainty:
                        reasons.add("PAIR_DISAGREEMENT")
            status = ("not_resolved" if reasons else
                      "replicated_nonzero_short_time_slope")
        decisions[name] = dict(
            status=status, flags=sorted(reasons), pairs=pairs,
        )
    return decisions


def check_combined(inputs, result):
    """Supply four authenticated source directories and af.aggregate output.

    Requires successful per-label audits as an external prerequisite.
    Returns None on consistency. Does not print, persist or return results.
    """
    try:
        with warnings.catch_warnings(), np.errstate(
            invalid="raise", over="raise", divide="raise"
        ):
            warnings.simplefilter("error", RuntimeWarning)
            _need(set(inputs) == set(JOBS), "combined_labels")
            directories = [Path(inputs[k]).resolve() for k in JOBS]
            _need(len(set(directories)) == 4, "duplicate_directory")
            runs = {}
            streams = set()
            for label, directory in zip(JOBS, directories):
                evidence = {}
                data, diag, summary = _load(label, directory, evidence)
                runs[label] = _verify_summary(data, diag, summary, evidence)
                streams.update(map(tuple, _keys(label).tolist()))
            _need(len(streams) == 4 * G, "combined_streams")
            expected = dict(
                runs=runs, decisions=_combined_decisions(runs)
            )
            _match(result, expected, "combined")
    except Exception:
        raise RuntimeError("sealed combined AF verification failed") from None


def run(label, source, out):
    """Verify one authenticated job. Write only out/audit.json."""
    out = Path(out)
    source = Path(source)
    report = dict(
        schema="so3-n12-af-independent-audit/1",
        label=label if label in JOBS else "invalid",
        ok=False,
        phase="initialization",
        tolerances=TOLERANCES,
    )
    failed = False
    try:
        _need(out.is_dir() and not any(out.iterdir()), "audit_directory")
        _need(source.resolve() != out.resolve(), "directory_separation")
        _need(label in JOBS, "invalid_label")
        with warnings.catch_warnings(), np.errstate(
            invalid="raise", over="raise", divide="raise"
        ):
            warnings.simplefilter("error", RuntimeWarning)
            report["phase"] = "runtime"
            fields = _runtime()
            report["source_sha256"] = _sources(fields)
            report["versions"] = VERSIONS
            report["thread_environment"] = {
                k: os.environ[k] for k in THREADS + EXTRA_THREADS
            }
            report["phase"] = "archive"
            data, diag, summary = _load(label, source, report)
            report["phase"] = "independent_reduction"
            _verify_summary(data, diag, summary, report)
            report["phase"] = "full_replay"
            _replay(label, fields, data, diag, report)
            report["phase"] = "final_integrity"
            _runtime()
            _need(report["source_sha256"] == _sources(fields),
                  "source_changed")
            _need(report["raw_sha256"]
                  == _sha((source / "raw.npz").read_bytes()), "raw_changed")
            _need(report["summary_sha256"]
                  == _sha((source / "summary.json").read_bytes()),
                  "summary_changed")
            report["phase"] = "complete"
            report["ok"] = True
            _canonical(report)
    except BaseException as exc:
        failed = True
        report["ok"] = False
        report["error_type"] = type(exc).__name__
        report["failed_check"] = (
            str(exc) if isinstance(exc, IntegrityError)
            else "execution_failure"
        )

    try:
        encoded = _canonical(report) + "\n"
    except Exception:
        failed = True
        encoded = _canonical(dict(
            schema=report["schema"],
            label=report["label"],
            ok=False,
            phase=report["phase"],
            failed_check="audit_serialization",
        )) + "\n"
    with (out / "audit.json").open("x", encoding="utf-8") as f:
        f.write(encoded)
    if failed:
        raise RuntimeError("sealed AF verification failed") from None
