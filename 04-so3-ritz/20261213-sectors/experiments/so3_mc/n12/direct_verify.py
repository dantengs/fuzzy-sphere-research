"""Independent sealed audit of the frozen N=12 direct estimator.

Python 3.9.25, NumPy 2.0.2, SciPy 1.13.1, Numba 0.60.0.
No reference vectors, ED modules, historical results or fitted parameters.

The dispatcher must isolate stdout, stderr and all files in out.
Successful verification concerns implementation and provenance.
It does not imply that any physical signal is statistically resolved.
"""

import hashlib
import io
import json
import math
import os
import platform
import re
import sys
import zipfile
from decimal import Decimal, localcontext
from pathlib import Path


HERE = Path(__file__).resolve().parent
N = 12
G = 64
D = 1536
U = 23
GRID = 1 << 53
EPS = 2.0 ** -52

CFG = {
    "schema": "so3-direct/1",
    "problem": "N12-contact-g1-projected-shell",
    "n": 12,
    "g": 1,
    "streams": {"dmain": 4122127301, "drep": 4122127302},
    "groups": 64,
    "draws_per_stratum": 1536,
    "uniform_fraction": 0.02,
    "rank_cut": 1.e-9,
    "depth": {"vac": 2, "J": 2, "phi": 2, "T": 1},
    "min_snr": 5.0,
    "min_group_fraction": 0.5,
    "max_group_share": 0.10,
    "max_draw_share": 0.02,
    "max_delete_se": 0.50,
    "max_bias_se": 0.50,
    "max_check_se": 5.0,
    "max_replica_se": 4.0,
    "roundoff": 1.e-10,
}

VERSIONS = ["3.9.25", "2.0.2", "1.13.1", "0.60.0"]
THREADS = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMBA_NUM_THREADS",
    "SLURM_CPUS_PER_TASK",
)
RNG = {
    "generator": "PCG64DXSM",
    "key": ["seed", "n", "current", "level", "group"],
}
PRIMARY = ["vac2", "J2", "phi2", "S2", "T1"]
ORDERS = ("00", "01", "02", "11", "12", "22")
SHORT = ("00", "01", "11")
SPECS = {
    "vac1": ("vac1", 0, None),
    "vac2": ("vac2", 0, None),
    "J1": ("J1", 0, "vac1"),
    "J2": ("J2", 0, "vac2"),
    "phi1": ("phi1", 0, "vac1"),
    "phi2": ("phi2", 0, "vac2"),
    "S2": ("vac2", 1, "vac2"),
    "T1": ("T1", 0, "vac1"),
}
LAYOUT = {
    "vac": ("f", 0, ORDERS),
    "phi": ("f", 6, ORDERS),
    "T": ("f", 12, SHORT),
    "J": ("j", 0, ORDERS),
}

np = None


class AuditFailure(Exception):
    """Only fixed, nonphysical error identifiers may be used."""


def _need(condition, code):
    if not condition:
        raise AuditFailure(code)


def _numpy():
    global np
    if np is None:
        import numpy
        np = numpy


def _digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def _valid_hash(x):
    return type(x) is str and re.fullmatch("[0-9a-f]{64}", x) is not None


def _wire(x):
    return json.dumps(
        x, sort_keys=True, separators=(",", ":"), allow_nan=False
    ).encode("utf8")


def _pairs(pairs):
    out = {}
    for k, v in pairs:
        _need(k not in out, "DUPLICATE_JSON_KEY")
        out[k] = v
    return out


def _bad_number(_):
    raise AuditFailure("NONFINITE_JSON")


def _read_json(path):
    _need(path.is_file() and not path.is_symlink(), "JSON_PATH")
    _need(path.stat().st_size <= 64 * 1024 * 1024, "JSON_SIZE")
    data = json.loads(
        path.read_bytes(),
        object_pairs_hook=_pairs,
        parse_constant=_bad_number,
    )
    _wire(data)
    return data


def _exact(a, b, code):
    _need(_wire(a) == _wire(b), code)


def _match(actual, expected, code="STATISTIC_MISMATCH"):
    """Strict structure and discrete decisions, small binary64 allowance."""
    if isinstance(expected, dict):
        _need(type(actual) is dict and set(actual) == set(expected), code)
        for key, value in expected.items():
            _match(actual[key], value, code)
        return
    if isinstance(expected, list):
        _need(type(actual) is list and len(actual) == len(expected), code)
        for x, y in zip(actual, expected):
            _match(x, y, code)
        return
    if isinstance(expected, float):
        _need(type(actual) is float, code)
        _need(math.isfinite(actual) and math.isfinite(expected), code)
        if actual != expected:
            _need(actual != 0.0 and expected != 0.0, code)
            _need((actual < 0.0) == (expected < 0.0), code)
            _need(
                abs(actual - expected)
                <= 32 * max(math.ulp(actual), math.ulp(expected)),
                code,
            )
        return
    _need(type(actual) is type(expected) and actual == expected, code)


def _bytes(a, b):
    _need(
        a.shape == b.shape
        and a.dtype.str == b.dtype.str
        and a.tobytes(order="C") == b.tobytes(order="C"),
        "REPLAY_BYTES",
    )


def _save(out, record):
    payload = _wire(record) + b"\n"
    temp = out / ".audit.json.tmp"
    with temp.open("wb") as f:
        f.write(payload)
        f.flush()
        os.fsync(f.fileno())
    os.replace(str(temp), str(out / "audit.json"))


def _schema():
    shapes = {}
    for p, width, core in (("f", 15, 1), ("j", 6, 24)):
        for level in range(3):
            tag = p + str(level)
            axes = [G, D] if level else [core]
            shapes[tag] = [axes + [2, width], np.dtype("float64").str]
            shapes[tag + "keys"] = [axes, np.dtype("int64").str]
            if level:
                shapes[tag + "p"] = [axes, np.dtype("float64").str]
    return shapes


def _meta(label, summary):
    _need(label in CFG["streams"], "LABEL")
    _need(
        set(summary) == {
            "schema", "label", "seed", "config", "status", "versions",
            "threads", "sources", "rng", "f", "j", "raw", "analysis",
        },
        "METADATA_KEYS",
    )
    for field, expected in (
        ("schema", CFG["schema"]),
        ("label", label),
        ("seed", CFG["streams"][label]),
        ("config", CFG),
        ("versions", VERSIONS),
        ("status", "COMPLETE"),
        ("rng", RNG),
    ):
        _exact(summary[field], expected, "METADATA_VALUE")

    t = summary["threads"]
    _need(type(t) is dict and set(t) == set(THREADS), "THREAD_METADATA")
    _need(all(t[k] == "1" for k in THREADS[:-1]), "THREAD_LIMIT")
    _need(t[THREADS[-1]] in (None, "1"), "TASK_CPUS")

    sources = summary["sources"]
    _need(
        set(sources) == {"direct.py", "direct.json", "states.py"}
        and all(_valid_hash(v) for v in sources.values()),
        "SOURCE_METADATA",
    )
    raw = summary["raw"]
    _need(
        set(raw) == {"file", "sha256", "arrays"}
        and raw["file"] == "raw.npz"
        and _valid_hash(raw["sha256"]),
        "RAW_METADATA",
    )
    _exact(raw["arrays"], _schema(), "ARRAY_METADATA")

    for p, core in (("f", 1), ("j", 24)):
        obj = summary[p]
        _need(
            set(obj) == {"sizes", "completed", "replayed"}
            and obj["replayed"] is True,
            "FAMILY_METADATA",
        )
        _exact(obj["completed"], [G, G], "INCOMPLETE_GROUPS")
        sizes = obj["sizes"]
        _need(
            type(sizes) is list and len(sizes) == 3
            and sizes[0] == core
            and all(type(x) is int and x > 0 for x in sizes),
            "STRATUM_SIZES",
        )

    a = summary["analysis"]
    _need(
        set(a) == {
            "schema", "scope", "groups", "unit", "primary",
            "moments", "tables", "roots", "estimates",
        },
        "ANALYSIS_LAYOUT",
    )
    for key, expected in (
        ("schema", CFG["schema"]),
        ("scope", "single_stream"),
        ("groups", G),
        ("unit", U),
        ("primary", PRIMARY),
    ):
        _exact(a[key], expected, "ANALYSIS_METADATA")

    tables = {"vac1", "vac2", "J1", "J2", "phi1", "phi2", "T1"}
    _need(
        set(a["moments"]) == set(LAYOUT)
        and set(a["tables"]) == tables
        and set(a["roots"]) == tables
        and set(a["estimates"]) == set(SPECS),
        "ANALYSIS_CHANNELS",
    )


def _source_hashes():
    paths = (
        HERE / "direct.py",
        HERE / "direct.json",
        HERE.parent / "states.py",
    )
    for path in paths:
        _need(
            path.is_file() and not path.is_symlink(),
            "SOURCE_PATH",
        )
    _exact(_read_json(paths[1]), CFG, "FROZEN_CONFIG")
    state = paths[2].read_bytes()
    _need(b".bit_count(" not in state, "STATE_COMPATIBILITY")
    for x in (
        "pair", "(bits & (i-1))", "(tmp & (j-1))",
        "(pair & 3)", "(pair & 12)", "(pair & 9)",
        "(pair & 6)", "b", "(b & 3)", "(b & 5)",
    ):
        replacement = b"bin(" + x.encode("ascii") + b").count('1')"
        _need(state.count(replacement) == 1, "STATE_COMPATIBILITY")
    return {p.name: _digest(p) for p in paths}


def _runtime(summary):
    _need(
        all(os.environ.get(k) == "1" for k in THREADS[:-1]),
        "AUDITOR_THREADS",
    )
    _need(
        os.environ.get("SLURM_CPUS_PER_TASK") in (None, "1"),
        "AUDITOR_TASK_CPUS",
    )
    for key in (
        "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        _need(os.environ.get(key) in (None, "1"), "AUXILIARY_THREADS")

    _numpy()
    import scipy
    import numba

    versions = [
        platform.python_version(), np.__version__,
        scipy.__version__, numba.__version__,
    ]
    _exact(versions, VERSIONS, "AUDITOR_VERSIONS")
    _need(numba.get_num_threads() == 1, "AUDITOR_NUMBA_THREADS")
    _need(sys.byteorder == "little", "BYTE_ORDER")
    _exact(_source_hashes(), summary["sources"], "SOURCE_DIGEST")

    import direct

    _need(
        Path(direct.__file__).resolve() == HERE / "direct.py"
        and Path(direct.states.__file__).resolve()
        == HERE.parent / "states.py",
        "IMPORT_ORIGIN",
    )
    _exact(direct.CFG, CFG, "IMPORTED_CONFIG")
    _need(
        "dqcp_v2.ed" not in sys.modules
        and "reference" not in sys.modules,
        "REFERENCE_IMPORT",
    )
    return direct


def _load_raw(path, rawmeta):
    _need(path.is_file() and not path.is_symlink(), "RAW_PATH")
    _need(path.stat().st_size <= 256 * 1024 * 1024, "RAW_FILE_SIZE")
    _need(_digest(path) == rawmeta["sha256"], "RAW_DIGEST")
    schema = _schema()
    raw = {}
    with zipfile.ZipFile(path, "r") as z:
        entries = z.infolist()
        names = [item.filename for item in entries]
        _need(
            len(names) == len(set(names))
            and set(names) == {k + ".npy" for k in schema},
            "ARCHIVE_MEMBERS",
        )
        for info in entries:
            key = info.filename[:-4]
            dims, dtype = schema[key]
            nbytes = math.prod(dims) * 8
            _need(
                nbytes < info.file_size <= nbytes + 4096,
                "ARRAY_SIZE",
            )
            payload = z.read(info)
            buf = io.BytesIO(payload)
            _need(
                np.lib.format.read_magic(buf) == (1, 0),
                "NPY_VERSION",
            )
            shape, fortran, dt = np.lib.format.read_array_header_1_0(buf)
            _need(
                tuple(dims) == shape and not fortran
                and dt.str == dtype and not dt.hasobject
                and dt.fields is None
                and len(payload) - buf.tell() == nbytes,
                "NPY_HEADER",
            )
            x = np.frombuffer(
                payload, dtype=dt, count=math.prod(dims), offset=buf.tell()
            ).reshape(shape).copy(order="C")
            _need(np.isfinite(x).all(), "NONFINITE_RAW")
            raw[key] = x

    bound = 3 ** (2 * N) * 2 ** (2 * N)
    for p in ("f", "j"):
        for level in range(3):
            tag = p + str(level)
            keys = raw[tag + "keys"]
            _need(
                np.all(keys >= 0) and np.all(keys < bound),
                "PACKED_KEY_RANGE",
            )
            if not level:
                _need(
                    len(np.unique(keys)) == len(keys),
                    "CORE_KEY_DUPLICATE",
                )
            else:
                pr = raw[tag + "p"]
                ticks = pr * GRID
                _need(
                    np.all(pr > 0.0) and np.all(pr <= 1.0)
                    and np.all(ticks == np.floor(ticks)),
                    "SAMPLED_MASS",
                )

            x = raw[tag]
            signed, absolute = x[..., 0, :], x[..., 1, :]
            _need(
                np.all(absolute >= 0.0)
                and np.all(
                    np.abs(signed)
                    <= absolute + CFG["roundoff"] * np.maximum(1., absolute)
                ),
                "SIGNED_ABSOLUTE_INVARIANT",
            )
    return raw


def _partition(env):
    n, current, keys, v, spin, kernel = env
    _need(
        n == N and keys.ndim == 1
        and keys.dtype == np.dtype("int64")
        and v.shape == (len(keys), 3 if current else 5)
        and v.dtype == np.dtype("float64")
        and spin.shape == keys.shape
        and kernel.shape == (N + 1, N + 1, 2),
        "SPARSE_LAYOUT",
    )
    _need(
        np.all(keys[1:] > keys[:-1])
        and np.all(keys >= 0)
        and np.all(keys < 3 ** (2 * N) * 2 ** (2 * N))
        and np.all(np.abs(spin) == int(current))
        and np.isfinite(v).all()
        and np.isfinite(kernel).all(),
        "SPARSE_INVARIANTS",
    )
    core = v[:, 0] != 0.
    middle = v[:, 1] != 0.
    if not current:
        middle |= v[:, 3] != 0.
    middle &= ~core
    outer = ~(core | middle)
    rows = tuple(np.nonzero(mask)[0] for mask in (core, middle, outer))
    _need(
        sum(len(r) for r in rows) == len(keys)
        and all(len(r) for r in rows),
        "PARTITION",
    )
    return rows


def _grid(direct, env, rows):
    """Rebuild the rounded CDF and independently inspect integer cells."""
    v = env[3]
    mix = np.zeros(len(rows), dtype=np.float64)
    active = []
    for j in range(v.shape[1]):
        w = np.square(v[rows, j])
        norm = np.add.reduce(w)
        _need(math.isfinite(float(norm)), "PROPOSAL_NORM")
        if norm > 0.:
            mix += w / norm
            active.append(j)
    _need(bool(active), "EMPTY_PROPOSAL")
    s = float(np.add.reduce(mix))
    _need(
        abs(s - len(active)) <= 1.e-10 * len(active),
        "COLUMN_NORMALIZATION",
    )
    mix *= (1. - CFG["uniform_fraction"]) / s
    mix += CFG["uniform_fraction"] / len(rows)
    _need(
        np.isfinite(mix).all() and np.all(mix > 0.),
        "PROPOSAL_SUPPORT",
    )

    cumulative = np.add.accumulate(mix)
    cumulative /= cumulative[-1]
    cumulative *= float(GRID)
    np.ceil(cumulative, out=cumulative)
    ticks = cumulative.astype(np.int64)
    del cumulative
    cells = np.empty_like(ticks)
    cells[0] = ticks[0]
    np.subtract(ticks[1:], ticks[:-1], out=cells[1:])
    _need(
        ticks[-1] == GRID and np.all(cells > 0)
        and int(cells.sum(dtype=np.int64)) == GRID,
        "CDF_INTEGER_CELLS",
    )

    # Bound normalized cumulative rounding against the original mixture.
    # Work in chunks to limit peak memory on the large current stratum.
    for start in range(0, len(rows), 262144):
        sl = slice(start, min(start + 262144, len(rows)))
        observed = cells[sl].astype(float) / GRID
        target = mix[sl]
        _need(
            np.all(
                np.abs(observed - target)
                <= 16 * EPS + 8 * len(rows) * EPS * target
            ),
            "PROPOSAL_ROUNDING",
        )
    del mix

    producer_cdf = direct.proposal(env, rows, CFG["uniform_fraction"])
    _need(
        producer_cdf.shape == ticks.shape
        and producer_cdf.dtype == np.dtype("float64"),
        "PROPOSAL_LAYOUT",
    )
    for start in range(0, len(rows), 262144):
        sl = slice(start, min(start + 262144, len(rows)))
        _bytes(producer_cdf[sl], ticks[sl].astype(float) / GRID)
    del producer_cdf
    return ticks, cells, active


def _replay_family(direct, raw, summary, p, audit):
    current = p == "j"
    env = direct.prepare(N, current)
    _need(bool(env[1]) == current, "FAMILY_IDENTITY")
    rows = _partition(env)
    _exact(
        [len(r) for r in rows], summary[p]["sizes"],
        "SPARSE_SUPPORT_SIZES",
    )
    keys = env[2]
    core = rows[0]
    _bytes(raw[p + "0keys"], keys[core])
    _bytes(raw[p + "0"], direct.contract(*env, core))

    support = {}
    for level in (1, 2):
        candidates = rows[level]
        ticks, cells, active = _grid(direct, env, candidates)
        tag = p + str(level)
        support[level] = set(active)
        seed_records = []
        audit["seeds"][tag] = seed_records
        for group in range(G):
            seed = [
                CFG["streams"][summary["label"]],
                N, int(current), level, group,
            ]
            seq = np.random.SeedSequence(seed)
            engine = np.random.PCG64DXSM(seq)
            words = engine.random_raw(D)
            # Generator.random uses the upper 53 bits. For integer
            # thresholds t, u < t is equivalent to u + 1 <= t.
            uniform = (words >> np.uint64(11)).astype(np.int64)
            positions = np.searchsorted(ticks, uniform + 1, side="left")
            _need(
                np.all(positions >= 0) and np.all(positions < len(ticks)),
                "DRAW_INDEX",
            )
            indices = candidates[positions]
            prob = cells[positions].astype(float) / GRID
            _bytes(raw[tag + "keys"][group], keys[indices])
            _bytes(raw[tag + "p"][group], prob)
            result = direct.contract(*env, indices)
            result /= prob[:, None, None]
            _bytes(raw[tag][group], result)
            seed_records.append(seed)

        _need(len(seed_records) == G, "SEED_COVERAGE")
        audit["replayed"][tag] = G
        del ticks, cells

    audit["core_replayed"][p] = len(core)
    del env, rows
    return support


def _jack(values, sampled=True):
    """Reproduce decisions and cross-check centered jackknife arithmetic."""
    y = np.asarray(values, dtype=np.float64)
    _need(
        y.shape == (G + 1,) and np.isfinite(y).all(),
        "JACKKNIFE_INPUT",
    )
    full = float(y[0])
    drop = y[1:]
    if not sampled:
        _need(np.all(drop == full), "DETERMINISTIC_DRIFT")
        return {
            "value": full, "se": 0., "jack_bias": 0.,
            "max_delete": 0., "group": 0,
            "delete": [full] * G, "flags": [],
        }

    center = drop[0] if np.all(drop == drop[0]) else drop.mean()
    se = float(np.sqrt((G - 1) * np.mean((drop - center) ** 2)))
    bias = float((G - 1) * (center - y[0]))
    shifts = np.abs(drop - y[0])
    peak = int(np.argmax(shifts))
    maximum = float(shifts[peak])

    # Independent calculation uses an origin near the observations.
    diffs = [float(x) - full for x in drop]
    dc = math.fsum(diffs) / G
    stable_se = math.sqrt(
        ((G - 1) / G) * math.fsum((x - dc) ** 2 for x in diffs)
    )
    stable_bias = (G - 1) * dc
    scale = max(abs(full), max(abs(float(x)) for x in drop), 1.e-300)
    _need(
        math.isfinite(se) and math.isfinite(bias)
        and abs(se - stable_se) <= 64 * EPS * math.sqrt(G) * scale
        and abs(bias - stable_bias) <= 64 * EPS * G * scale,
        "JACKKNIFE_ARITHMETIC",
    )
    _need(
        peak == next(i for i, x in enumerate(diffs)
                     if abs(x) == max(map(abs, diffs))),
        "MAX_DELETE_TIE",
    )

    flags = []
    floor = CFG["roundoff"] * max(1., abs(full))
    if maximum > CFG["max_delete_se"] * se + floor:
        flags.append("INFLUENCE")
    if abs(bias) > CFG["max_bias_se"] * se + floor:
        flags.append("BIAS")
    return {
        "value": full, "se": se, "jack_bias": bias,
        "max_delete": maximum, "group": peak,
        "delete": drop.tolist(), "flags": flags,
    }


def _vector(stat):
    return np.asarray([stat["value"]] + stat["delete"], dtype=float)


def _flat(stat):
    x = stat["delete"]
    return all(v == x[0] for v in x[1:])


def _prefix(origin, item):
    return [origin + "/" + f for f in item["flags"]]


def _limits(effective, group_share, draw_share):
    return (
        effective < CFG["min_group_fraction"] * G
        or group_share > CFG["max_group_share"]
        or draw_share > CFG["max_draw_share"]
    )


def _sample_screen(parts, possible):
    """Absolute peer-weight concentration without any exact-core mass."""
    signed = np.zeros(G, dtype=np.longdouble)
    absolute = np.zeros(G, dtype=np.longdouble)
    best = -1.
    where = None
    for level, arr in parts:
        signed += np.sum(arr[:, :, 0], axis=1, dtype=np.longdouble)
        mass = arr[:, :, 1]
        absolute += np.sum(mass, axis=1, dtype=np.longdouble)
        q = int(np.argmax(mass))
        value = float(mass.flat[q])
        if value > best:
            best = value
            where = [int(level), q // D, q % D]

    total = np.sum(absolute, dtype=np.longdouble)
    net = np.sum(signed, dtype=np.longdouble)
    result = {
        "left_support": bool(possible),
        "signed": float(net / (G * D)),
        "absolute": float(total / (G * D)),
        "flags": [],
    }
    if not possible:
        _need(total == 0 and net == 0, "STRUCTURAL_ZERO")
        result["status"] = "STRUCTURAL_ZERO"
        return result
    if total == 0:
        result.update(status="NO_OBSERVED_MASS",
                      flags=["NO_SAMPLED_MASS"])
        return result

    weight = absolute / total
    eff = float(1 / np.sum(weight * weight, dtype=np.longdouble))
    peak = int(np.argmax(weight))
    gs = float(weight[peak])
    ds = float(np.longdouble(best) / total)
    ratio = float(net / total)
    _need(
        1 - 1.e-10 <= eff <= G + 1.e-10
        and 0 <= ds <= gs + 1.e-12
        and abs(ratio) <= 1 + 1.e-10,
        "SAMPLED_WEIGHT_INVARIANT",
    )
    result.update(
        status="OBSERVED",
        effective_groups=eff,
        max_group_share=gs,
        max_group=peak,
        max_draw_share=ds,
        max_draw=where,
        sign=ratio,
        negative_mass_fraction=(1 - ratio) / 2,
    )
    if _limits(eff, gs, ds):
        result["flags"].append("SAMPLED_CONCENTRATION")
    if np.min(total - absolute) <= 0:
        result["flags"].append("SAMPLED_MASS_LOST_ON_DELETION")
    return result


def _folds(core, parts):
    """Binary64 reduction plus independent extended-precision deletions."""
    base = np.add.reduce(core, axis=0)
    a, b = parts
    grouped = base + a.mean(axis=1) + b.mean(axis=1)
    sums = np.add.reduce(grouped, axis=0, keepdims=True)
    values = np.vstack((sums / G, (sums - grouped) / (G - 1)))

    c = np.sum(core, axis=0, dtype=np.longdouble)
    independent = (
        np.sum(a, axis=1, dtype=np.longdouble) / D
        + np.sum(b, axis=1, dtype=np.longdouble) / D
    )
    ref = np.empty((G + 1, 2), dtype=np.longdouble)
    ref[0] = c + np.sum(independent, axis=0, dtype=np.longdouble) / G
    for i in range(G):
        ref[i + 1] = c + (
            np.sum(independent[:i], axis=0, dtype=np.longdouble)
            + np.sum(independent[i + 1:], axis=0, dtype=np.longdouble)
        ) / (G - 1)

    scale = max(float(ref[0, 1]), 1.e-300)
    _need(
        np.isfinite(values).all()
        and np.max(np.abs(ref - values))
        <= 8 * (D + G + len(core)) * EPS * scale,
        "INDEPENDENT_MOMENT_SUM",
    )
    return base, grouped, values


def _moment(raw, p, i, key, channel, support, audit):
    core = raw[p + "0"][:, :, i]
    parts = [raw[p + str(level)][:, :, :, i] for level in (1, 2)]
    sampled = channel == "T" or key[0] != "0"
    base, grouped, folds = _folds(core, parts)
    name = channel + "/" + key

    if not sampled:
        _need(
            all(not np.any(a != 0.) for a in parts),
            "CORE_LEAKAGE",
        )
        folds = np.tile(base, (G + 1, 1))
    else:
        left = (3 if channel == "T" else 0) + int(key[0])
        active = {k: left in support[p][k] for k in (1, 2)}
        screens = {
            str(k): _sample_screen([(k, parts[k - 1])], active[k])
            for k in (1, 2)
        }
        screens["all"] = _sample_screen(
            [(1, parts[0]), (2, parts[1])], any(active.values())
        )
        audit["sampled_portion"][name] = screens
        for tag, obj in screens.items():
            for flag in obj["flags"]:
                audit["supplemental_flags"].append(
                    name + "/" + tag + "/" + flag
                )

    signed = folds[:, 0]
    absolute = folds[:, 1]
    item = _jack(signed, sampled)
    item.update(abs_peers=float(absolute[0]), sampled=sampled)
    if not sampled:
        item.update(
            effective_groups=float(G), max_group_share=1. / G,
            max_draw_share=0.,
        )
    if np.min(absolute) <= 0:
        item["flags"].append("NO_MASS")
        return signed, item

    ratios = signed / absolute
    _need(
        np.all(np.abs(ratios) <= 1 + 2.e-10),
        "SIGN_RANGE",
    )
    sign = _jack(ratios, sampled)
    item["sign"] = sign
    item["negative_mass_fraction"] = (1 - sign["value"]) / 2
    item["negative_mass"] = _jack((1. - ratios) / 2., sampled)

    if sampled:
        mass = grouped[:, 1]
        denom = mass.sum()
        shares = mass / denom
        eff = float(1 / (shares @ shares))
        gs = float(np.max(shares))
        ds = float(
            max(np.max(a[:, :, 1]) for a in parts) / D / denom
        )
        item.update(
            effective_groups=eff, max_group_share=gs,
            max_draw_share=ds,
        )
        if _limits(eff, gs, ds):
            item["flags"].append("CONCENTRATION")
        if sign["flags"] or any(
            abs(t["value"]) <= CFG["min_snr"] * t["se"]
            for t in (item, sign)
        ):
            item["flags"].append("SIGN_OR_SNR")
        if _flat(item):
            audit["supplemental_flags"].append(
                name + "/IDENTICAL_SIGNED_DELETIONS"
            )
        if _flat(sign):
            audit["constant_sign_deletions"].append(name)
    elif signed[0] == 0 or ratios[0] == 0:
        item["flags"].append("SIGN_OR_SNR")
    return signed, item


def _analytic(m, depth):
    """Independent Jacobi-polynomial solution at 70 decimal digits.

    The basis is 1 and (C-a)/b under the normalized moment functional.
    Residuals use the Schur complement of the two lower moments.
    """
    with localcontext() as ctx:
        ctx.prec = 70
        z = [Decimal.from_float(float(x)) for x in m]
        one = Decimal(1)
        two = Decimal(2)
        q = [x / z[0] for x in z]
        a = q[1]
        b2 = q[2] - a * a
        if depth == 1:
            return [1.], [float(a)], [float(b2 * U * U)]

        rho = abs(z[1]) / (z[0] * z[2]).sqrt()
        metric = [float(one - rho), float(one + rho)]
        if b2 <= 0:
            return metric, None, None
        d = (q[3] - two * a * q[2] + a ** 3) / b2
        sep = ((a - d) ** 2 + 4 * b2).sqrt()
        low = (a + d - sep) / two
        high = (a + d + sep) / two
        tail = (
            (q[4] - two * a * q[3] + a * a * q[2]) / b2
            - b2 - d * d
        )
        fraction = (one - (d - a) / sep) / two
        return (
            metric,
            [float(low), float(high)],
            [
                float(U * U * tail * fraction),
                float(U * U * tail * (one - fraction)),
            ],
        )


def _ritz(m, depth, audit):
    """Certify rank and analytic roots, retaining binary64 gate semantics."""
    gram = np.array(
        [[m[i + j] for j in range(depth)] for i in range(depth)]
    )
    ins = np.array(
        [[m[i + j + 1] for j in range(depth)] for i in range(depth)]
    )
    square = np.array(
        [[m[i + j + 2] for j in range(depth)] for i in range(depth)]
    )
    if np.any(np.diag(gram) <= 0):
        return 0, [], None, None, True

    reference_metric, ref_e, ref_r = _analytic(m, depth)
    s = np.sqrt(np.diag(gram))
    pair = np.multiply.outer(s, s)
    normalized = gram / pair
    eig, basis = np.linalg.eigh(normalized)
    _need(np.isfinite(eig).all(), "METRIC_FINITE")
    mtol = 64 * EPS * max(1., max(map(abs, reference_metric)))
    _need(
        np.max(np.abs(eig - reference_metric)) <= mtol,
        "ANALYTIC_METRIC",
    )
    cut = CFG["rank_cut"]
    rank = int(np.count_nonzero(eig > cut * eig[-1]))
    independent_rank = sum(
        v > cut * reference_metric[-1] for v in reference_metric
    )
    near = any(
        abs(v - cut * reference_metric[-1]) <= 2 * mtol
        for v in reference_metric
    )
    _need(rank == independent_rank or near, "RANK_DECISION")
    if near:
        audit["rounding"]["rank_boundary"] += 1
    if rank < depth:
        return rank, eig.tolist(), None, None, False

    _need(ref_e is not None and ref_r is not None, "ANALYTIC_RANK")
    # Binary64 path fixes signs and threshold decisions near roundoff.
    transform = basis / s[:, None] / np.sqrt(eig)
    h = transform.T @ ins @ transform
    energy, axes = np.linalg.eigh((h + h.T) / 2)
    coeffs = transform @ axes
    rr = np.empty(depth)
    for k in range(depth):
        t = energy[k]
        c = coeffs[:, k]
        matrix = square - 2 * t * ins + t * t * gram
        rr[k] = U ** 2 * (c @ matrix @ c)

    _need(
        np.isfinite(energy).all() and np.isfinite(rr).all()
        and np.all(energy[1:] >= energy[:-1]),
        "RITZ_FINITE_ORDER",
    )
    minimum = float(eig[0])
    hscale = max(
        1., float(np.max(np.abs(ins / pair))),
        max(map(abs, ref_e)), float(np.max(np.abs(energy))),
    )
    etol = 512 * EPS * hscale / minimum
    _need(
        np.max(np.abs(energy - ref_e)) <= etol,
        "ANALYTIC_RITZ_ENERGY",
    )
    orth = coeffs.T @ gram @ coeffs
    _need(
        np.max(np.abs(orth - np.eye(depth)))
        <= 512 * EPS / minimum,
        "RITZ_NORMALIZATION",
    )
    reduced = coeffs.T @ ins @ coeffs
    _need(
        np.max(np.abs(reduced - np.diag(energy))) <= 4 * etol,
        "RITZ_STATIONARITY",
    )

    scale_w = max(
        1., hscale ** 2,
        float(np.max(np.abs(square / pair))),
        float(np.max(np.abs(coeffs.T @ square @ coeffs))),
    )
    rtol = 2048 * EPS * U ** 2 * scale_w / minimum
    if depth == 2:
        separation = ref_e[1] - ref_e[0]
        unresolved_rotation = separation <= 16 * etol
        if unresolved_rotation:
            audit["rounding"]["root_cluster"] += 1
        else:
            rtol += (
                16 * etol / separation
                * max(abs(ref_r[0]), abs(ref_r[1]))
            )
    else:
        unresolved_rotation = False

    # The trace is invariant under rotations within a degenerate cluster.
    _need(
        abs(math.fsum(map(float, rr)) - math.fsum(ref_r))
        <= 4 * depth * rtol,
        "ANALYTIC_RESIDUAL_TRACE",
    )
    if not unresolved_rotation:
        _need(
            np.max(np.abs(rr - ref_r)) <= 4 * rtol,
            "ANALYTIC_SIGNED_RESIDUAL",
        )
    audit["rounding"]["residual_near_zero"] += sum(
        bool(abs(float(r)) <= 4 * rtol) for r in rr
    )
    return rank, eig.tolist(), U * (1 + energy), rr, False


def _table(channel, depth, data, report, audit):
    sequence = SHORT if channel == "T" else ("00", "01", "02", "12", "22")
    used = sequence[:2 * depth + 1]
    sampled = channel == "T" or depth == 2
    a = np.column_stack([data[k] for k in used])
    _need(
        a.shape == (G + 1, 2 * depth + 1) and np.isfinite(a).all(),
        "HANKEL_LAYOUT",
    )
    flags = []
    controls = list(used)
    if depth == 2:
        controls.extend(("11", "11_minus_02"))
    for key in controls:
        flags.extend(_prefix(key, report[key]))

    rows = [_ritz(m, depth, audit) for m in a]
    ranks = [x[0] for x in rows]
    metrics = [x[1] for x in rows]
    invalid = [x[4] for x in rows]
    available = all(r == depth for r in ranks)
    if not available:
        flags.append("RANK_LOSS")
    if any(invalid):
        flags.append("NONPOSITIVE_METRIC_DIAGONAL")
    table = {
        "depth": depth,
        "channel": channel,
        "sampled": sampled,
        "order": list(used),
        "ranks": ranks,
        "metric": metrics,
        "invalid_diagonal": invalid,
        "available": available,
        "flags": sorted(set(flags)),
        "full_and_delete": a.tolist(),
    }
    roots = []
    if not available:
        return table, roots

    energies = np.stack([x[2] for x in rows])
    residual2 = np.stack([x[3] for x in rows])
    for k in range(depth):
        e = _jack(energies[:, k], sampled)
        r = _jack(residual2[:, k], sampled)
        reasons = flags + _prefix("energy", e) + _prefix("residual2", r)
        negatives = residual2[:, k] < 0.
        residual = None
        if np.any(negatives):
            reasons.append("NEGATIVE_RESIDUAL2")
        else:
            residual = _jack(np.sqrt(residual2[:, k]), sampled)
            reasons.extend(_prefix("residual", residual))
        roots.append({
            "index": k,
            "energy": e,
            "residual2": r,
            "residual": residual,
            "negative_full": bool(negatives[0]),
            "negative_groups": np.nonzero(negatives[1:])[0].tolist(),
            "flags": sorted(set(reasons)),
        })
    return table, roots


def _selection(tables, roots, audit=None):
    out = {}
    for label, (source, index, base) in SPECS.items():
        required = [(source, index)]
        if base is not None:
            required.append((base, 0))
        sampled = any(tables[k]["sampled"] for k, _ in required)
        kind = "energy" if base is None else "trial_gap"
        row = {
            "primary": label in PRIMARY,
            "source": source,
            "root": index,
            "vacuum": base,
            "sampled": sampled,
            "kind": kind,
            "replication_checked": False,
        }
        reasons = []
        absent = False
        for name, ix in required:
            table = tables[name]
            origin = name + "[" + str(ix) + "]"
            _need(
                len(roots[name]) == (
                    table["depth"] if table["available"] else 0
                ),
                "ROOT_AVAILABILITY",
            )
            if not table["available"]:
                absent = True
                reasons.extend(_prefix(origin, table))
                reasons.append(origin + "/MISSING")
            else:
                _need(ix < len(roots[name]), "SELECTED_ROOT")
                reasons.extend(_prefix(origin, roots[name][ix]))
        if absent:
            row.update(status="MISSING", flags=sorted(set(reasons)))
            out[label] = row
            continue

        values = _vector(roots[source][index]["energy"])
        if base is not None:
            values = values - _vector(roots[base][0]["energy"])
        stat = _jack(values, sampled)
        reasons.extend(_prefix("estimate", stat))
        if base is not None:
            if stat["value"] <= 0.:
                reasons.append("NONPOSITIVE_GAP")
            if stat["value"] <= CFG["min_snr"] * stat["se"]:
                reasons.append("GAP_SNR")
        if sampled and stat["se"] == 0.:
            reasons.append("NO_STOCHASTIC_VARIATION")
        if sampled and _flat(stat) and audit is not None:
            audit["supplemental_flags"].append(
                label + "/NO_EMPIRICAL_DELETE_SPREAD"
            )
            if stat["se"] != 0.:
                audit["rounding"]["false_positive_se"] += 1

        row.update(stat)
        row["flags"] = sorted(set(reasons))
        row["status"] = "UNRESOLVED" if reasons else "TRIAL_ONLY"
        if label == "S2":
            row["kind"] = "ordered_scalar_ritz_separation"
        out[label] = row
    return out


def _required_kind(expected, actual):
    expected["S2"]["kind"] = "ordered_scalar_ritz_separation"
    _need(actual["S2"]["kind"] == expected["S2"]["kind"], "S2_KIND")


def _analysis(raw, summary, support, audit):
    moments = {}
    tables = {}
    roots = {}
    for channel, (p, offset, order) in LAYOUT.items():
        data, report = {}, {}
        for j, key in enumerate(order):
            data[key], report[key] = _moment(
                raw, p, offset + j, key, channel, support, audit
            )
        if channel != "T":
            discrepancy = _jack(data["11"] - data["02"])
            floor = CFG["roundoff"] * max(
                1., abs(float(data["11"][0])), abs(float(data["02"][0]))
            )
            limit = CFG["max_check_se"] * discrepancy["se"] + floor
            discrepancy.update(tolerance=float(floor), limit=float(limit))
            if abs(discrepancy["value"]) > limit:
                discrepancy["flags"].append("INSERTION_IDENTITY")
            report["11_minus_02"] = discrepancy
        moments[channel] = report

        for depth in range(1, CFG["depth"][channel] + 1):
            key = channel + str(depth)
            tables[key], roots[key] = _table(
                channel, depth, data, report, audit
            )

    estimates = _selection(tables, roots, audit)
    actual = summary["analysis"]
    _required_kind(estimates, actual["estimates"])

    expected = {
        "schema": CFG["schema"],
        "scope": "single_stream",
        "groups": G,
        "unit": U,
        "primary": PRIMARY,
        "moments": moments,
        "tables": tables,
        "roots": roots,
        "estimates": estimates,
    }
    for field in ("moments", "tables", "roots", "estimates"):
        _match(actual[field], expected[field], "VERIFY_" + field.upper())

    audit["supplemental_flags"] = sorted(set(audit["supplemental_flags"]))
    audit["constant_sign_deletions"].sort()
    audit["checks"] = {
        "moment_reduction": True,
        "all_group_deletions": True,
        "analytic_ritz": True,
        "signed_residuals": True,
        "rank_and_order": True,
        "bounded_weight_diagnostics": True,
        "reported_flags": True,
        "selection": True,
    }


def _combined(summaries, combined):
    _numpy()
    _need(set(summaries) == set(CFG["streams"]), "COMBINED_JOBS")
    labels = ("dmain", "drep")
    for job in labels:
        s = summaries[job]
        _meta(job, s)
        a = s["analysis"]
        reselected = _selection(a["tables"], a["roots"])
        _required_kind(reselected, a["estimates"])
        _match(a["estimates"], reselected, "COMBINED_SELECTION")

    left, right = (summaries[k] for k in labels)
    for key in ("sources", "rng", "versions", "config"):
        _exact(left[key], right[key], "COMBINED_SNAPSHOT")
    _exact(
        left["raw"]["arrays"], right["raw"]["arrays"],
        "COMBINED_ARRAY_SCHEMA",
    )
    for p in ("f", "j"):
        _exact(left[p]["sizes"], right[p]["sizes"], "COMBINED_SUPPORT")
    _need(
        left["seed"] != right["seed"]
        and left["raw"]["sha256"] != right["raw"]["sha256"],
        "REPLICA_IDENTITY",
    )

    comparisons = {}
    for label in SPECS:
        a, b = (
            summaries[k]["analysis"]["estimates"][label] for k in labels
        )
        for field in ("primary", "source", "root", "vacuum", "sampled"):
            _exact(a[field], b[field], "REPLICA_DEFINITION")
        missing = any(x["status"] == "MISSING" for x in (a, b))
        _need(a["kind"] == b["kind"], "REPLICA_KIND")
        kind = a["kind"]

        flags = [
            job + "/" + flag
            for job, x in zip(labels, (a, b))
            for flag in x["flags"]
        ]
        row = {
            "primary": label in PRIMARY,
            "kind": kind,
            "sampled": a["sampled"],
            "dmain": a,
            "drep": b,
            "replication_checked": False,
            "stochastic_replication": False,
        }
        if missing:
            row.update(
                status="MISSING", flags=sorted(set(flags + ["MISSING"]))
            )
            comparisons[label] = row
            continue

        for job, stat in zip(labels, (a, b)):
            _need(
                stat["status"] in ("TRIAL_ONLY", "UNRESOLVED")
                and len(stat["delete"]) == G
                and stat["se"] >= 0
                and all(math.isfinite(x) for x in (
                    [stat["value"], stat["se"]] + stat["delete"]
                )),
                "REPLICA_STATISTIC",
            )
            if stat["status"] == "UNRESOLVED":
                flags.append(job + "/UNRESOLVED")

        difference = float(a["value"] - b["value"])
        se = math.hypot(a["se"], b["se"])
        floor = CFG["roundoff"] * max(
            1., abs(a["value"]), abs(b["value"])
        )
        if a["sampled"]:
            limit = CFG["max_replica_se"] * se + floor
            evidence = (
                a["se"] > 0. and b["se"] > 0.
                and not _flat(a) and not _flat(b)
            )
            if not evidence:
                flags.append("NO_STOCHASTIC_VARIATION")
            if abs(difference) > limit:
                flags.append("REPLICA_DISCREPANCY")
            row["stochastic_replication"] = evidence
        else:
            _need(se == 0., "CORE_REPLICA_SE")
            limit = floor
            if abs(difference) > limit:
                flags.append("CORE_DISCREPANCY")

        row.update(
            difference=difference,
            combined_se=se,
            roundoff=float(floor),
            limit=float(limit),
            discrepancy_se=(
                float(abs(difference) / se) if se > 0. else None
            ),
            replication_checked=True,
            flags=sorted(set(flags)),
            status="UNRESOLVED" if flags else "TRIAL_ONLY",
        )
        comparisons[label] = row

    expected = {
        "schema": CFG["schema"],
        "scope": "independent_stream_comparison",
        "primary": PRIMARY,
        "sources": left["sources"],
        "raw_sha256": {
            job: summaries[job]["raw"]["sha256"] for job in labels
        },
        "seeds": dict(CFG["streams"]),
        "pooled": False,
        "estimates": comparisons,
        "interpretation": "fixed_trial_subspaces_only",
    }
    # Embedded records must be exact copies, including all deletions.
    for label in SPECS:
        for job in labels:
            _exact(
                combined["estimates"][label][job],
                summaries[job]["analysis"]["estimates"][label],
                "REPLICA_EMBEDDED_RECORD",
            )
    _match(combined, expected, "AGGREGATE_MISMATCH")


def check_combined(summaries, combined):
    """Validate a decoded aggregate against both independently audited inputs.

    The dispatcher must bind these inputs to the successful per-job audit
    digests. This function has no access to the two raw directories.
    """
    try:
        _combined(summaries, combined)
    except BaseException:
        raise AuditFailure("COMBINED_VERIFICATION_FAILED") from None
    return True


def run(label, source, out):
    """Replay one complete production stream inside an isolated worker.

    source contains raw.npz and summary.json.
    out must be a fresh, empty, private directory.
    No physical statistic is returned or printed.
    """
    source = Path(source)
    out = Path(out)
    if (
        not out.is_dir() or out.is_symlink()
        or any(out.iterdir())
    ):
        raise AuditFailure("AUDIT_OUTPUT_DIRECTORY")

    record = {
        "schema": "so3-direct-independent-audit/1",
        "status": "FAILED",
        "phase": "INITIALIZATION",
        "label": label if label in CFG["streams"] else "INVALID",
        "scope": "single_stream_raw_and_statistics",
        "seeds": {},
        "replayed": {},
        "core_replayed": {},
        "sampled_portion": {},
        "supplemental_flags": [],
        "constant_sign_deletions": [],
        "rounding": {
            "rank_boundary": 0,
            "root_cluster": 0,
            "residual_near_zero": 0,
            "false_positive_se": 0,
        },
        "node": (
            os.uname().nodename if hasattr(os, "uname") else None
        ),
        "slurm_node": os.environ.get("SLURMD_NODENAME"),
        "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
        "producer_node_binding": "dispatcher_receipt_required",
        "certifies_physical_spectrum": False,
    }
    _save(out, record)

    try:
        _need(label in CFG["streams"], "LABEL")
        _need(
            source.is_dir() and not source.is_symlink()
            and source.resolve() != out.resolve(),
            "INPUT_DIRECTORY",
        )
        _need(
            not (source / "failure.json").exists()
            and not (source / "partial.npz").exists(),
            "PARTIAL_OR_FAILED_INPUT",
        )

        record["phase"] = "METADATA"
        summary_path = source / "summary.json"
        raw_path = source / "raw.npz"
        summary = _read_json(summary_path)
        summary_sha = _digest(summary_path)
        _numpy()
        _meta(label, summary)
        record["summary_sha256"] = summary_sha
        record["raw_sha256"] = summary["raw"]["sha256"]
        record["sources"] = dict(summary["sources"])
        record["validator_sha256"] = _digest(Path(__file__))
        record["configuration_sha256"] = hashlib.sha256(_wire(CFG)).hexdigest()
        record["phase"] = "RUNTIME_AND_SOURCE"
        direct = _runtime(summary)

        record["phase"] = "RAW_ARCHIVE"
        raw = _load_raw(raw_path, summary["raw"])
        record["array_sha256"] = {
            k: hashlib.sha256(memoryview(v).cast("B")).hexdigest()
            for k, v in raw.items()
        }
        support = {}
        for p in ("f", "j"):
            record["phase"] = "REPLAY_" + p.upper()
            _save(out, record)
            support[p] = _replay_family(direct, raw, summary, p, record)

        all_seeds = [
            tuple(item)
            for collection in record["seeds"].values()
            for item in collection
        ]
        expected_seeds = {
            (CFG["streams"][label], N, current, level, group)
            for current in (0, 1)
            for level in (1, 2)
            for group in range(G)
        }
        _need(
            len(all_seeds) == len(expected_seeds)
            and set(all_seeds) == expected_seeds
            and record["replayed"] == {
                "f1": G, "f2": G, "j1": G, "j2": G
            }
            and record["core_replayed"] == {"f": 1, "j": 24},
            "FULL_REPLAY_COVERAGE",
        )

        record["phase"] = "INDEPENDENT_STATISTICS"
        _save(out, record)
        _analysis(raw, summary, support, record)

        record["phase"] = "FINAL_INTEGRITY"
        _need(
            _digest(raw_path) == record["raw_sha256"]
            and _digest(summary_path) == record["summary_sha256"]
            and _digest(Path(__file__)) == record["validator_sha256"],
            "INPUT_DRIFT",
        )
        _exact(
            _source_hashes(), record["sources"], "SOURCE_DRIFT"
        )
        _need(
            "dqcp_v2.ed" not in sys.modules
            and "reference" not in sys.modules,
            "REFERENCE_IMPORT",
        )

        record["status"] = "PASS"
        record["phase"] = "COMPLETE"
        record["verification_only"] = True
        _save(out, record)
        return True

    except BaseException as exc:
        record["status"] = "FAILED"
        record["error"] = (
            exc.args[0]
            if isinstance(exc, AuditFailure)
            and exc.args
            and type(exc.args[0]) is str
            and re.fullmatch("[A-Z0-9_]+", exc.args[0])
            else "INTERNAL_OR_PROVENANCE_FAILURE"
        )
        try:
            _save(out, record)
        except BaseException:
            pass
        raise AuditFailure("DIRECT_AUDIT_FAILED") from None
