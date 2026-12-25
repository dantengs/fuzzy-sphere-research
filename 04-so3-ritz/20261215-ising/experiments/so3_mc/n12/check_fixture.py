"""Independent read-only numerical oracle for the synthetic fixture.

No imports from direct, direct_verify or direct_fixture.
The dispatcher supplies an independently pinned source snapshot.
"""

import hashlib
import io
import json
import math
import os
import platform
import zipfile
from pathlib import Path

import numba
import numpy as np
import scipy


HERE = Path(__file__).resolve().parent
LABEL = "dfixture"
TOL = 1.e-10
G, D, U = 64, 1536, 23


def _require(condition):
    if not condition:
        raise ArithmeticError("FIXTURE_EVIDENCE_MISMATCH")


def _digest(data):
    return hashlib.sha256(data).hexdigest()


def _read(path, limit):
    _require(
        path.is_file() and not path.is_symlink()
        and 0 < path.stat().st_size <= limit
    )
    return path.read_bytes()


def _sources():
    files = [
        HERE / "direct.py",
        HERE / "direct.json",
        HERE / "direct_verify.py",
        HERE / "direct_fixture.py",
        HERE.parent / "states.py",
    ]
    return {
        path.name: _digest(_read(path, 2 ** 20)) for path in files
    }


def _pairs(items):
    result = {}
    for key, value in items:
        _require(key not in result)
        result[key] = value
    return result


def _write(path, record):
    path.write_text(
        json.dumps(record, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf8",
    )


def _oracle(arrays, meta):
    visited = set()
    checked = {}

    def take(key, expected, exact=True):
        _require(key not in visited)
        visited.add(key)
        a = arrays[key]
        b = np.asarray(expected, dtype=np.float64)
        _require(
            a.shape == b.shape and a.dtype == np.dtype("float64")
            and np.isfinite(a).all() and np.isfinite(b).all()
        )
        if exact:
            _require(np.array_equal(a, b))
        else:
            for actual, target in zip(a.flat, b.flat):
                _require(
                    abs(float(actual) - float(target))
                    <= TOL * max(1., abs(float(target)))
                )

    def verify(key, expected, exact=False):
        take(key, expected, exact)
        take(key + "_ref", expected, exact)
        a, b = arrays[key], arrays[key + "_ref"]
        if exact:
            _require(np.array_equal(a, b))
        else:
            _require(np.all(
                np.abs(a - b) <= TOL * np.maximum(1., np.abs(b))
            ))
        checked[key] = {"exact": exact, "ok": True}

    leaf = .1
    step = math.ulp(leaf)
    take("precision_input", [leaf - step] + [leaf] * G)
    _require(np.mean(arrays["precision_input"][1:]) != leaf)
    verify("precision", [
        1, 0, 0, 63 * step, 63 * step, 0, 0, step, step,
    ], True)

    weights = [2 if i == 7 else 1 for i in range(G)]
    take("spike_compact", [[-w, w] for w in weights])
    total = sum(weights)
    eff = total ** 2 / sum(w * w for w in weights)
    peak = max(weights) / total
    _require(eff >= 32 and peak <= .10 and peak > .02)
    verify("draw_only", [eff, peak, peak] * 2)
    verify("draw_flags", [1, 1, 7, 1, 7, 13, -1, 1], True)

    all_gap = []
    all_se = []
    for case in range(3):
        prefix = "c" + str(case) + "_"
        missing = case == 2

        # Rebuild the compact input from independent row definitions.
        rows = []
        core = [
            1, 1, 1 if missing else 2, 0, 0, 1 if missing else 16,
            1, 2, 5, 0, 0, 0, 0, 0, 0, 1, 2, 5, 0, 0, 0,
        ]
        absolute = list(core)
        absolute[5] = 128
        rows.append([core, absolute])
        for i in range(G):
            a = 3 if missing else 3 + case + (-1 if i % 2 == 0 else 1) / 8
            q = (73 if i == 7 else 8) if missing else 32
            row = [
                0, 0, 0, 1 if missing else 2, 1 if missing else 4, 0,
                0, 0, 0, 5, 14, 0, 1, a, q, 0, 0, 0, 5, 14, 0,
            ]
            mass = list(row)
            if i == 7:
                mass[5] = mass[20] = 128
            rows.append([row, mass])
        outer = [0] * 21
        outer[11], outer[20] = 39, 64
        mass = list(outer)
        mass[20] = 128
        rows.extend([[outer, mass] for _ in range(G)])
        take(prefix + "input", rows)

        verify(prefix + "ranks", [1 if missing else 2] * 65, True)
        verify(prefix + "availability", [
            not missing, 0 if missing else 2, 1, missing,
            not missing, missing, missing, missing, 0,
            missing, 1, 0,
        ], True)
        if not missing:
            # The two normalized scalar roots are 0 and 2.
            verify(prefix + "scalar", [[23] * 65, [46] * 65])
            verify(prefix + "flat", [0, 0, 1, 1, 1], True)

        # Compute each deleted mean by summing all surviving rows.
        retained = arrays[prefix + "input"][1:65, 0]
        gaps, squares = [], []
        for omit in range(-1, G):
            indices = [i for i in range(G) if i != omit]
            m = math.fsum(float(retained[i, 13]) for i in indices) / len(indices)
            q = math.fsum(float(retained[i, 14]) for i in indices) / len(indices)
            gaps.append(U * (m - 1))
            squares.append(U * U * (q - m * m))
        center = math.fsum(gaps[1:]) / G
        se = math.sqrt(
            (G - 1) / G * math.fsum((x - center) ** 2 for x in gaps[1:])
        )
        all_gap.append(gaps[0])
        all_se.append(se)
        verify(prefix + "t_gap", gaps)
        verify(prefix + "t_se", se)
        verify(prefix + "t_r2", squares)
        negatives = [i for i, x in enumerate(squares[1:]) if x < 0]
        _require(squares[0] > 0 and negatives == ([7] if missing else []))
        verify(prefix + "t_negative", [
            0, 1, bool(negatives), bool(negatives), not missing, missing,
        ], True)

        # Synthetic phi moments give variance one and Jacobi diagonals
        # both equal to two. The fourth-moment Schur remainder is -2.
        remainder = 39 - 5 ** 2 - (14 - 2 * 5) ** 2
        _require(remainder == -2)
        phi_r2 = U ** 2 * remainder / 2
        verify(prefix + "negative_r2", [[phi_r2] * 65] * 2)
        verify(prefix + "negative_flags", [1, 1], True)

        x = arrays[prefix + "input"]

        def concentration(column, levels, core):
            baseline = float(x[0, 1, column]) if core else 0.
            group = []
            biggest = 0.
            for i in range(G):
                values = [
                    float(x[1 + G * (level - 1) + i, 1, column])
                    for level in levels
                ]
                biggest = max([biggest] + values)
                group.append(baseline + math.fsum(values))
            total_mass = math.fsum(group)
            return [
                total_mass ** 2 / math.fsum(y * y for y in group),
                max(group) / total_mass,
                biggest / (total_mass * D),
            ]

        metrics = [
            concentration(column, levels, core)
            for column in (5, 20)
            for levels, core in (((1, 2), True), ((1, 2), False), ((1,), False))
        ]
        verify(prefix + "mass", metrics)
        decisions = [
            e < 32 or g > .10 or d > .02 for e, g, d in metrics
        ]
        _require(decisions == [False, True, True, False, False, True])
        verify(prefix + "mass_flags", [
            decisions[0], decisions[3], decisions[1], 1,
            decisions[5], decisions[4], 1, 1, 1, 1, 7, 1, 7, 0,
        ], True)
        sampled = []
        for column in (5, 20):
            sampled.extend([
                math.fsum(map(float, x[1:, axis, column])) / G
                for axis in (0, 1)
            ])
        sign = sampled[2] / sampled[3]
        verify(prefix + "sampled", sampled + [sign, (1 - sign) / 2])

    verify("raw_rejections", [1, 1, 1], True)
    for i, (a, b) in enumerate(((0, 1), (0, 2), (2, 0))):
        prefix = "p" + str(i) + "_"
        absent = 2 in (a, b)
        difference = all_gap[a] - all_gap[b]
        sigma = math.sqrt(all_se[a] ** 2 + all_se[b] ** 2)
        floor = TOL * max(1., abs(all_gap[a]), abs(all_gap[b]))
        limit = 4 * sigma + floor
        stochastic = all_se[a] > 0 and all_se[b] > 0
        discrepancy = abs(difference) > limit
        verify(prefix + "states", [
            1, 0, 1, absent, not absent, 0, not absent, absent,
            a == 2, b == 2, 1, stochastic, discrepancy,
            not stochastic, 1, 1, 0, 0,
        ], True)
        verify(prefix + "numeric", [
            difference, sigma, floor, limit, abs(difference) / sigma, 0, 0,
        ])
        verify(prefix + "reject", [1, 1, 1], True)

    verify("flat_positive_se", [0, 1, 1], True)
    _require(visited == set(arrays))
    _require(meta["checks"] == checked)
    return len(checked)


def run(label, source, out):
    source, out = Path(source), Path(out)
    if (label != LABEL or not out.is_dir() or out.is_symlink()
            or any(out.iterdir()) or not source.is_dir()
            or source.is_symlink() or source.resolve() == out.resolve()):
        raise ValueError("FIXTURE_AUDIT_BOUNDARY")

    path = out / "audit.json"
    result = {
        "schema": "so3-direct-synthetic-recheck/1",
        "label": LABEL,
        "status": "FAILED",
        "synthetic_only": True,
        "physical_data": False,
    }
    _write(path, result)
    try:
        versions = [
            platform.python_version(), np.__version__,
            scipy.__version__, numba.__version__,
        ]
        _require(versions == ["3.9.25", "2.0.2", "1.13.1", "0.60.0"])
        _require(numba.get_num_threads() == 1)
        for key in (
            "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
            "MKL_NUM_THREADS", "NUMBA_NUM_THREADS",
        ):
            _require(os.environ.get(key) == "1")
        for key in (
            "SLURM_CPUS_PER_TASK", "BLIS_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS",
        ):
            _require(os.environ.get(key) in (None, "1"))

        sources = _sources()
        own = _digest(_read(Path(__file__), 2 ** 20))
        audit_bytes = _read(source / "audit.json", 2 ** 20)
        meta = json.loads(audit_bytes, object_pairs_hook=_pairs)
        _require(
            meta["schema"] == "so3-direct-synthetic-fixture/1"
            and meta["label"] == LABEL
            and meta["status"] == "COMPLETE"
            and meta["synthetic_only"] is True
            and meta["physical_data"] is False
            and meta["production_replay"] is False
            and meta["versions"] == versions
            and meta["sources"] == sources
            and meta["tolerance"] == TOL
            and "error" not in meta
        )
        archive = _read(source / "raw.npz", 2 ** 21)
        _require(_digest(archive) == meta["raw_sha256"])

        with zipfile.ZipFile(io.BytesIO(archive)) as z:
            entries = z.infolist()
            names = [entry.filename for entry in entries]
            _require(
                len(names) == len(set(names)) and len(names) <= 180
                and set(names) == {k + ".npy" for k in meta["arrays"]}
                and sum(e.file_size for e in entries) <= 2 ** 21
                and all(e.compress_type == zipfile.ZIP_STORED for e in entries)
            )
            arrays = {}
            for entry in entries:
                stream = io.BytesIO(z.read(entry))
                _require(np.lib.format.read_magic(stream) == (1, 0))
                shape, fortran, dtype = np.lib.format.read_array_header_1_0(
                    stream
                )
                _require(
                    not fortran and dtype == np.dtype("float64")
                    and dtype.fields is None and not dtype.hasobject
                    and len(shape) <= 4 and math.prod(shape) <= 10000
                )
                payload = stream.read()
                _require(len(payload) == 8 * math.prod(shape))
                key = entry.filename[:-4]
                a = np.frombuffer(payload, dtype=dtype).reshape(shape)
                _require(meta["arrays"][key] == [list(shape), dtype.str])
                arrays[key] = a

        count = _oracle(arrays, meta)
        _require(
            _sources() == sources
            and _digest(_read(Path(__file__), 2 ** 20)) == own
            and _read(source / "audit.json", 2 ** 20) == audit_bytes
            and _read(source / "raw.npz", 2 ** 21) == archive
        )
        result.update(
            status="PASS",
            checks_recomputed=count,
            arrays_verified=len(arrays),
            sources=sources,
            checker_sha256=own,
            fixture_audit_sha256=_digest(audit_bytes),
            fixture_raw_sha256=_digest(archive),
            versions=versions,
        )
        _write(path, result)
    except BaseException as exc:
        result.update(status="FAILED", error=type(exc).__name__)
        _write(path, result)
        raise ArithmeticError("SEALED_FIXTURE_RECHECK_FAILED") from None
