"""Deterministic first-layer projected moments for sealed workers."""

import json
import math
import os
import sys
from pathlib import Path

import numba
import numpy as np
import scipy

import direct


LABELS = {"first3": 3, "first4": 4, "first12": 12}
BATCH = 1024

# Columns of direct.contract retained in the raw evidence.
F_KEEP = (0, 1, 2, 3, 4, 6, 7, 8, 9, 10, 12, 13)
J_KEEP = (0, 1, 2, 3, 4)


def _check_runtime():
    versions = (
        sys.version_info[:3],
        np.__version__,
        scipy.__version__,
        numba.__version__,
    )
    if versions != ((3, 9, 25), "2.0.2", "1.13.1", "0.60.0"):
        raise RuntimeError("numerical runtime")

    threads = (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMBA_NUM_THREADS",
    )
    if (
        any(os.getenv(k) != "1" for k in threads)
        or os.getenv("SLURM_CPUS_PER_TASK", "1") != "1"
        or numba.get_num_threads() != 1
    ):
        raise RuntimeError("thread configuration")

    cfg = direct.CFG
    if (
        cfg["schema"] != "so3-direct/1"
        or (cfg["n"], cfg["g"]) != (12, 1)
        or cfg["rank_cut"] != 1.e-9
        or cfg["roundoff"] != 1.e-10
        or cfg["depth"] != {"vac": 2, "J": 2, "phi": 2, "T": 1}
    ):
        raise ValueError("frozen configuration")


def _rows(env):
    """Check the exact left support against the stored sparse columns."""
    n, current, keys, v, spin, kernel = env
    core, one, two = direct.strata(env)

    if (
        v.shape != (len(keys), 3 if current else 5)
        or spin.shape != keys.shape
        or not np.isfinite(v).all()
        or not np.isfinite(kernel).all()
    ):
        raise ArithmeticError("invalid sparse table")

    seed = v[:, 0] != 0.
    first = v[:, 1] != 0.
    if not current:
        first |= v[:, 3] != 0.

    # The complement has precisely zero left factors for every
    # retained moment. No amplitude threshold is used.
    if (
        not np.array_equal(core, np.flatnonzero(seed))
        or not np.array_equal(one, np.flatnonzero(first & ~seed))
        or not np.array_equal(two, np.flatnonzero(~(seed | first)))
        or len(core) != (2 * (n - n % 2) if current else 1)
        or len(core) + len(one) + len(two) != len(keys)
    ):
        raise ArithmeticError("left support partition")

    rows = np.concatenate((core, one)).astype("<i8", copy=False)
    sizes = np.asarray([len(core), len(one), len(two)], dtype="<i8")
    return rows, sizes


def _family(n, current):
    """Enumerate retained left rows with the full right rotation table."""
    # Also bounds the exclusive upper endpoint in contract's search.
    limit = 3**(2 * n) * 2**(2 * n)
    if limit >= 1 << 63 or 4 * n >= 63:
        raise OverflowError("determinant packing")

    env = direct.prepare(n, current)
    keys = env[2]

    if (
        keys.dtype != np.dtype(np.int64)
        or keys.ndim != 1
        or not len(keys)
        or keys[0] < 0
        or keys[-1] >= limit
        or np.any(keys[1:] <= keys[:-1])
    ):
        raise ArithmeticError("packed key ordering")

    rows, sizes = _rows(env)
    keep = J_KEEP if current else F_KEEP
    peers = np.empty((len(rows), 2, len(keep)), dtype="<f8")

    for start in range(0, len(rows), BATCH):
        part = slice(start, start + BATCH)
        selected = rows[part]

        # Only the left index vector is restricted. The full env
        # includes all compatible right peers from all three strata.
        block = direct.contract(*env, selected)
        if block.shape != (len(selected), 2, 6 if current else 15):
            raise ArithmeticError("contraction layout")

        # Discard the unused kernel outputs immediately. No fourth
        # moment or stress second moment is reduced or retained.
        np.take(block, keep, axis=2, out=peers[part])
        del block

    if (
        not np.isfinite(peers).all()
        or np.any(peers[:, 1, :] < 0.)
        or np.any(np.abs(peers[:, 0, :]) > peers[:, 1, :])
    ):
        raise ArithmeticError("invalid peer sums")

    return rows, keys[rows].astype("<i8", copy=False), peers, sizes


def _moments(peers):
    """Reduce signed row sums in core-then-first order."""
    values = [math.fsum(column) for column in peers[:, 0, :].T]

    if len(values) not in (2, 5) or not all(map(math.isfinite, values)):
        raise ArithmeticError("invalid moment reduction")

    if len(values) == 5:
        k02, k11 = values[2:4]
        tol = direct.CFG["roundoff"] * max(1., abs(k02), abs(k11))
        if abs(k11 - k02) > tol:
            raise ArithmeticError("insertion identity")

    return values


def _ritz(values, depth, unit):
    """Frozen normalized-metric rank policy, without residual moments."""
    if depth == 1:
        sequence = values[:2]
    elif depth == 2 and len(values) == 5:
        # K02 anchors the second moment. K11 is a separate check.
        sequence = (values[0], values[1], values[2], values[4])
    else:
        raise ValueError("unsupported projected depth")

    m = np.asarray(sequence, dtype=np.float64)
    indices = np.arange(depth)
    ij = np.add.outer(indices, indices)
    gram = m[ij]
    insertion = m[ij + 1]

    if np.any(gram.diagonal() <= 0.):
        return 0, []

    with np.errstate(over="raise", invalid="raise", divide="raise"):
        scale = np.sqrt(gram.diagonal())
        metric = gram / np.outer(scale, scale)
        val, vec = np.linalg.eigh(metric)

        if not np.isfinite(val).all() or not np.isfinite(vec).all():
            raise ArithmeticError("nonfinite metric eigensystem")

        rank = int(np.count_nonzero(
            val > direct.CFG["rank_cut"] * val[-1]
        ))
        if rank != depth:
            return rank, []

        w = vec / scale[:, None] / np.sqrt(val)
        h = w.T @ insertion @ w
        if not np.isfinite(h).all():
            raise ArithmeticError("nonfinite projected insertion")

        e, _ = np.linalg.eigh((h + h.T) / 2.)
        energy = unit * (1. + e)

    if not np.isfinite(energy).all() or np.any(np.diff(energy) < 0.):
        raise ArithmeticError("invalid ordered roots")

    return rank, energy.tolist()


def _project(n, moments):
    roots, ranks = {}, {}
    unit = 2 * n - 1

    for name, values in moments.items():
        for depth in range(1, direct.CFG["depth"][name] + 1):
            label = name + str(depth)
            ranks[label], roots[label] = _ritz(values, depth, unit)

    offsets = {}
    for label in ("J1", "phi1", "J2", "phi2", "T1"):
        source = roots[label]
        vacuum = roots["vac" + label[-1]]
        offsets[label] = (
            source[0] - vacuum[0] if source and vacuum else None
        )

    scalar = roots["vac2"]
    offsets["S2"] = scalar[1] - scalar[0] if scalar else None

    if any(
        x is not None and not math.isfinite(x)
        for x in offsets.values()
    ):
        raise ArithmeticError("nonfinite projected offset")

    return roots, ranks, offsets


def run(label, out):
    """Produce raw.npz and summary.json in an existing empty directory."""
    if label not in LABELS:
        raise ValueError("unknown first-layer label")

    out = Path(out)
    if not out.is_dir() or any(out.iterdir()):
        raise ValueError("empty output directory required")

    _check_runtime()
    n = LABELS[label]

    # Each family's full sparse environment is released on return.
    frows, fkeys, fpeers, fsizes = _family(n, False)
    jrows, jkeys, jpeers, jsizes = _family(n, True)

    raw_path = out / "raw.npz"
    with raw_path.open("xb") as stream:
        np.savez(
            stream,
            frows=frows,
            jrows=jrows,
            fkeys=fkeys,
            jkeys=jkeys,
            fpeers=fpeers,
            jpeers=jpeers,
            fsizes=fsizes,
            jsizes=jsizes,
        )

    moments = {
        "vac": _moments(fpeers[:, :, :5]),
        "phi": _moments(fpeers[:, :, 5:10]),
        "J": _moments(jpeers),
        "T": _moments(fpeers[:, :, 10:12]),
    }
    roots, ranks, offsets = _project(n, moments)

    summary = {
        "schema": "so3-first/1",
        "label": label,
        "n": n,
        "g": 1,
        "raw_sha256": direct.sha(raw_path),
        "moments": moments,
        "roots": roots,
        "ranks": ranks,
        "offsets": offsets,
    }

    encoded = json.dumps(
        summary, sort_keys=True, allow_nan=False
    ).encode("utf-8") + b"\n"

    with (out / "summary.json").open("xb") as stream:
        stream.write(encoded)
