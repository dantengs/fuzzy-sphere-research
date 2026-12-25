"""Independent private audit of shell-krylov/2-n5.

Entry point
    run(label, source, out)

Use a fresh isolated worker for each authenticated job. The dispatcher
must mask both descriptors before import, authenticate the original
freeze and archive, enforce filesystem isolation, and seal audit.json
even when this routine raises.

This is a post-run verification protocol. No sample, estimator,
registered threshold, time window or spectral selection is changed.

The MC and ED paths do not exchange measurements or spectra.

Numerical verification rules
----------------------------
* Discrete metadata, stream keys, labels, ranks, flags and omissions
  must agree exactly.
* Repeat group zero bitwise inside the current process.
* Require archived MC replay bitwise on the original nodes.
  Independent numerical checks use the separately declared tolerances.
* Independently reconstruct means and delete-group replicas using
  extended precision and explicit group removal.
* Verify retained Ritz roots using a generalized symmetric pencil.
  Allow a conditioning-dependent independent numerical tolerance.
  The original estimator must also reproduce the stored analysis.
* For ED, compare summed weights within degenerate clusters. Individual
  eigenvectors within a degenerate cluster have arbitrary orientation.
* Statistical flags are evidence and do not fail an audit.
* Implementation or integrity failures reject verification. An
  unexpected runtime exception leaves verification incomplete.

Limitations
-----------
An authenticated archive and reviewed source snapshot cannot prove
the absence of an undisclosed external execution or prior human
selection. The dispatcher must establish the original job identity,
source provenance, invocation and isolation. Replaying deterministic
streams is regression evidence, not a new independent MC experiment.
The checks do not certify mixing, continuum limits, asymptotic
projection, spectral completeness of the MC basis or physical claims.

Requires Python 3.9.25, NumPy 2.0.2, SciPy 1.13.1, Numba 0.60.0.
"""

import json
import math
import os
import sys
import time
import traceback
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import scipy
import scipy.linalg as la
import scipy.sparse as sp
from scipy.special import roots_legendre, roots_jacobi


HERE = Path(__file__).resolve().parent
MC = HERE.parent
LIB = MC.parents[1] / "reference" / "dqcp_v2"

NAMES = ("vac", "J", "phi", "T")
LABELS = {
    "vac": (0, 0, 1),
    "J": (1, 3, 1),
    "phi": (0, 2, -1),
    "T": (2, 0, 1),
}

DT = {
    "vmc": 0,
    "walk": 0,
    "af04": .04,
    "af02": .02,
}

V = dict(
    seed=3154782601,
    groups=128,
    draws=4096,
    depth=4,
    rank_cut=1e-9,
)

F = dict(
    seed=3154782603,
    steps=[.04, .02],
    theta=[.08, .16, .24, .32],
    groups=128,
    walkers=256,
    min_snr=5,
    min_ess_fraction=.5,
    max_share=.1,
)

PLAN = dict(
    version="shell-krylov/2-n5",
    n=[5],
    g=1,
    vmc=V,
    fields=F,
)

CFG = dict(
    PLAN,
    cache=8192,
    walk=dict(seed=3154782602, runs=1, steps=5),
)

# SHA256 of LF-separated basename:sha256 entries sorted by basename.
# Covers the reviewed snapshot, including the compatibility rewrite
# and concatenated MC plan.md. Generated plan.json is checked bytewise.
# The dispatcher should independently verify these pins before use.
PINS = dict(
    mc="5fb5f0bb35ba53407774a836ca07e26c0d400d0d292e885d6a428ede1f56d462",
    walk="d8a8e8da4b9a93944d3f5fca1387f6885286be59cb1cc304a87ccee99b1db88d",
    ed="2d87417d0ba5d106f3a5413d044f7d7403a78624362623ce6a52f9297166b68c",
)


class Invariant(Exception):
    pass


def need(ok, where):
    if not ok:
        raise Invariant(where)


def digest(data):
    return sha256(data).hexdigest()


def canon(x):
    return json.dumps(
        x,
        allow_nan=False,
        sort_keys=True,
        separators=(",", ":"),
    )


def read(path):
    def unique(items):
        result = dict(items)
        need(len(result) == len(items), "duplicate JSON key")
        return result

    obj = json.loads(path.read_bytes(), object_pairs_hook=unique)
    canon(obj)
    return obj


def same(a, b, path):
    need(canon(a) == canon(b), path)


def close(a, b, path, atol=2e-11, rtol=2e-10):
    a = np.asarray(a)
    b = np.asarray(b)

    need(a.shape == b.shape, (path, "shape"))
    need(np.isfinite(a).all(), (path, "nonfinite actual"))
    need(np.isfinite(b).all(), (path, "nonfinite expected"))

    error = np.abs(a-b)
    if np.any(error > atol + rtol*np.abs(b)):
        raise Invariant((
            path,
            "numerical discrepancy",
            float(error.max()),
            np.unravel_index(error.argmax(), error.shape),
        ))


def compare(got, want, path="result", tol=2e-10):
    if isinstance(want, dict):
        need(
            type(got) is dict and got.keys() == want.keys(),
            (path, "dictionary structure"),
        )
        for key, value in want.items():
            compare(got[key], value, path+"."+key, tol)

    elif isinstance(want, list):
        need(
            type(got) is list and len(got) == len(want),
            (path, "list structure"),
        )
        for index, value in enumerate(want):
            compare(got[index], value, path+"."+str(index), tol)

    elif isinstance(want, (float, np.floating)):
        need(
            type(got) is float
            and math.isclose(got, want, abs_tol=tol, rel_tol=tol),
            (path, "numeric field", got, want),
        )

    else:
        same(got, want, path)


def snapshot(label, log):
    import numba

    versions = [
        sys.version.split()[0],
        np.__version__,
        scipy.__version__,
        numba.__version__,
    ]
    log["versions"] = versions

    need(
        versions == ["3.9.25", "2.0.2", "1.13.1", "0.60.0"],
        "runtime",
    )
    need(not sys.flags.optimize, "optimized Python")
    need(numba.get_num_threads() == 1, "Numba thread count")

    for name in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "NUMBA_NUM_THREADS",
    ):
        need(os.environ.get(name) == "1", name)

    need(
        os.environ.get("SLURM_CPUS_PER_TASK", "1") == "1",
        "Slurm CPU count",
    )

    ed = label == "ed"
    kind = label if label in ("ed", "walk") else "mc"

    if ed:
        names = ["reference.py"]
    else:
        names = [
            "states.py",
            "fields.py",
            "sample.py",
            "analyse.py",
            "plan.md",
            "round.json",
            "mc_job.py",
        ]

    libs = ["native.py", "model.py", "propagator.py"]

    if ed:
        libs += ["ed.py", "operators.py"]
    elif label == "walk":
        names += ["walk.py"]

    need((LIB/"__init__.py").read_bytes() == b"", "package initializer")

    paths = [MC/name for name in names] + [LIB/name for name in libs]
    need(all(not p.is_symlink() for p in paths), "source symlink")

    hashes = {p.name: digest(p.read_bytes()) for p in paths}
    pin = digest(
        "\n".join(k+":"+hashes[k] for k in sorted(hashes)).encode()
    )

    log["snapshot"] = hashes.copy()
    log["source_pin"] = pin
    need(pin == PINS[kind], "reviewed source pin")

    raw = (MC/"plan.json").read_bytes()
    need(raw == (canon(PLAN)+"\n").encode(), "generated plan")
    hashes["plan.json"] = digest(raw)

    if not ed:
        same(read(MC/"round.json"), CFG, "round configuration")

    return hashes


def isolation(ed):
    if ed:
        forbidden = (
            "sample",
            "states",
            "analyse",
            "walk",
            "fields",
            "mc_job",
        )
    else:
        forbidden = (
            "reference",
            "dqcp_v2.ed",
            "dqcp_v2.operators",
        )

    need(
        not set(forbidden).intersection(sys.modules),
        "cross-method import",
    )

    for name in (
        "reference",
        "states",
        "sample",
        "fields",
        "analyse",
        "walk",
        "dqcp_v2.model",
        "dqcp_v2.propagator",
        "dqcp_v2.native",
        "dqcp_v2.ed",
        "dqcp_v2.operators",
    ):
        if name in sys.modules:
            parent = LIB if "." in name else MC
            expected = parent/(name.split(".")[-1]+".py")
            need(
                Path(sys.modules[name].__file__).resolve() == expected,
                "module origin "+name,
            )


def inventory(label, source):
    if label == "ed":
        names = ["reference.json"]
    else:
        dt = DT[label]
        if label == "walk":
            raw = "walk_n5.npz"
        elif dt:
            raw = "fields_n5_%d.npz" % round(dt*10000)
        else:
            raw = "vmc_n5_0.npz"

        names = [
            raw,
            "walk.json" if label == "walk" else "estimates.json",
            "complete.json",
            "inputs.json",
        ]

    need(
        {p.name for p in source.iterdir()} == set(names),
        "unexpected or missing archive member",
    )

    files = {}
    for name in names:
        path = source/name
        need(
            path.is_file()
            and not path.is_symlink()
            and path.stat().st_size < 16*1024**2,
            ("input file", name),
        )
        files[name] = digest(path.read_bytes())

    return files


def run(label, source, out):
    """Audit exactly one authenticated, unsealed private data directory."""
    if out.is_symlink() or any(out.iterdir()):
        raise RuntimeError("private empty output required")

    start = time.process_time()
    report = dict(
        schema="prior/1",
        stage="provenance",
        status="INCOMPLETE",
        integrity="UNVERIFIED",
        implementation="UNVERIFIED",
        auditor=digest(Path(__file__).read_bytes()),
        checks=[],
    )

    try:
        need(label in (*DT, "ed"), "label")
        report["label"] = label

        need(
            not source.is_symlink()
            and source.is_dir()
            and not source.resolve().is_relative_to(out.resolve())
            and not out.resolve().is_relative_to(source.resolve()),
            "directory separation",
        )

        isolation(label == "ed")
        hashes = snapshot(label, report)
        files = inventory(label, source)
        authenticate(label, files, report)

        report["inputs"] = files
        report["checks"].append("inventory and reviewed snapshot")

        if label == "ed":
            audit_ed(read(source/"reference.json"), report)
        else:
            audit_mc(label, source, hashes, files, report)

        report["stage"] = "recheck"
        isolation(label == "ed")

        same(inventory(label, source), files, "input mutation")
        same(snapshot(label, {}), hashes, "source mutation")

        report.update(
            status="VERIFIED_WITHIN_SCOPE",
            integrity="PASS",
            implementation="PASS",
            stage="done",
        )

    except BaseException as exc:
        if isinstance(exc, Invariant):
            report["status"] = "CHECK_FAILED"
            if report["stage"] in (
                "provenance",
                "raw",
                "streams",
                "recheck",
            ):
                report["integrity"] = "FAIL"
            elif report["stage"] == "replay":
                report["integrity"] = "REPLAY_MISMATCH"
            else:
                report["implementation"] = "FAILED_INVARIANT"
        else:
            report["status"] = "INCOMPLETE"

        # This file is private and must be sealed even on failure.
        report["private_failure"] = traceback.format_exc()

    report["cpu_s"] = time.process_time()-start

    with (out/"audit.json").open("x", encoding="utf8") as stream:
        stream.write(canon(report)+"\n")

    if report["status"] != "VERIFIED_WITHIN_SCOPE":
        raise RuntimeError("private audit did not complete") from None


# ----------------------------------------------------------------------
# Independent statistical reconstruction
# ----------------------------------------------------------------------


def jack(x):
    x = np.asarray(x, dtype=np.longdouble)
    need(x.shape == (129,), "jackknife replica count")
    delete = x[1:]

    return dict(
        value=float(x[0]),
        se=float(np.sqrt(127)*delete.std()),
        jack_bias=float(127*(delete.mean()-x[0])),
    )


def leave(x):
    """Explicit deletion avoids reusing the production subtraction path."""
    y = x.astype(np.longdouble)
    return np.stack(
        [y.mean(0)] +
        [np.delete(y, i, axis=0).mean(0) for i in range(128)]
    )


def slopes(data, diag):
    samples = leave(data)
    rows = []
    left = 0.
    prev = np.ones((129, 3), dtype=np.longdouble)
    flags = [[], [], []]

    for i, right in enumerate(F["theta"]):
        points = {}
        now = samples[:, i, :, 0]
        issues = []

        for j, name in enumerate(NAMES[:3]):
            a = now[:, j]
            b = samples[:, i, j, 2]
            mass = data[:, i, j, 2].astype(np.longdouble)

            need(np.all(b > 0), ("modulus denominator", i, name))
            effective = float(mass.sum()**2/(mass@mass))
            maximum = float(mass.max()/mass.sum())
            imag = float(np.max(abs(data[:, i, j, 1])/mass))

            amplitude = jack(a)
            sign = jack(a/b)

            fail = []
            if a.min() <= 0:
                fail.append("NONPOSITIVE")
            if any(
                v["value"] < F["min_snr"]*v["se"]
                for v in (amplitude, sign)
            ):
                fail.append("LOW_SIGNAL")
            if (effective < F["min_ess_fraction"]*len(data)
                    or maximum > F["max_share"]):
                fail.append("CONCENTRATION")
            if imag > 1e-8:
                fail.append("IMAGINARY")

            issues.append(fail)
            points[name] = dict(
                sign=sign,
                amplitude=amplitude,
                effective_groups=effective,
                max_share=maximum,
                negative_fraction=float(samples[0, i, j, 3]),
                max_relative_imag=imag,
                flags=fail,
            )

        gaps = {}
        for j, name in enumerate(NAMES[1:3], 1):
            problems = sorted(set(
                flags[0]+flags[j]+issues[0]+issues[j]
            ))
            if problems:
                gaps[name] = dict(flags=problems)
            else:
                # Paired delete-group ratios at both endpoints.
                old_log = np.log(prev[:, j])-np.log(prev[:, 0])
                new_log = np.log(now[:, j])-np.log(now[:, 0])
                gaps[name] = jack((old_log-new_log)/(right-left))

        rows.append(dict(
            left=left, right=right, points=points, gaps=gaps,
        ))
        prev, flags, left = now, issues, right

    return dict(
        slopes=rows,
        max_metric_error=float(diag[:, :, 2].max()),
    )


# The trusted dispatcher obtains this inventory directly from authenticated
# archive bytes, before extraction, and passes only its digest to the worker.
RECEIPTS = {
    "vmc": "cc77ed92ff898e7213eb771432447a1a8c0bb96c5a3e21ed9e8cd7b070e67524",
    "walk": "04b68623794ac41be1a29db138707a1ad97c9501e6134f71d5a6f99570652633",
    "af04": "03466539e530048588f36446903f9a627828fbf3b091d35f431d437eddff1f9d",
    "af02": "53cf0820037ea9f011289902854d60ac30c62d63583049f85c49844dbd94bddc",
    "ed": "89ada3913cd19f81b814bc23a20d7f6319b93cf41d47c73cc62ddb5a0c32a953",
}


def authenticate(label, files, log):
    binding = dict(label=label, receipt=RECEIPTS[label], files=files)
    expected = digest((canon(binding)+"\n").encode())
    need(
        os.environ.get("SO3_N5_INVENTORY_SHA256") == expected,
        "authenticated archive inventory",
    )
    need(os.environ.get("SLURM_CPUS_PER_TASK") == "1", "CPU allocation")
    for name in (
        "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        need(os.environ.get(name) == "1", name)

    need(not (MC/"plan.json").is_symlink(), "plan symlink")
    need(not (LIB/"__init__.py").is_symlink(), "initializer symlink")
    need(
        np.finfo(np.longdouble).eps < np.finfo(float).eps,
        "extended precision unavailable",
    )
    log["receipt"] = RECEIPTS[label]
    log["inventory_pin"] = expected
    log["checks"].append("authenticated archive membership")


def arrays(path, af):
    shapes = {
        "data": (128, 4, 3, 5) if af else (128, 4, 5, 5),
        "diag": (128, 4, 3) if af else (128, 0),
    }

    result = {}
    with ZipFile(path) as archive:
        members = archive.infolist()
        same(
            sorted(item.filename for item in members),
            ["data.npy", "diag.npy"],
            "NPZ membership",
        )
        for item in members:
            name = item.filename[:-4]
            size = math.prod(shapes[name])*8
            need(
                size < item.file_size <= size+8192
                and not item.is_dir()
                and not (item.flag_bits & 1),
                ("NPY member", name),
            )
            with archive.open(item) as stream:
                value = np.load(stream, allow_pickle=False)
                need(stream.read(1) == b"", ("NPY trailer", name))
            need(
                type(value) is np.ndarray
                and value.dtype == np.dtype("<f8")
                and value.shape == shapes[name]
                and np.isfinite(value).all(),
                ("raw array", name),
            )
            result[name] = value

    return result["data"], result["diag"]


def raw_invariants(data, diag, af):
    if af:
        real, imag, mass, neg, peak = np.moveaxis(data, -1, 0)
        scale, families, error = np.moveaxis(diag, -1, 0)

        need(np.all(mass > 0), "positive modulus")
        need(
            np.all(np.hypot(real, imag) <= mass*(1+2e-12))
            and np.all(mass <= peak*(1+2e-12))
            and np.all(peak <= 256*mass*(1+2e-12)),
            "walker modulus bounds",
        )
        need(
            np.all((neg >= 0) & (neg <= 1))
            and np.all(256*neg == np.rint(256*neg)),
            "negative walker counts",
        )
        need(
            np.all(scale > 0)
            and np.all((families >= 1) & (families <= 256))
            and np.all(families == np.rint(families))
            and np.all(np.diff(families, axis=1) <= 0)
            and np.all((error >= 0) & (error <= 1e-8)),
            "SMC genealogy and metric",
        )
    else:
        transposed = data.swapaxes(-1, -2)
        size = np.max(abs(data), axis=(-1, -2))
        need(
            np.all(np.diagonal(data, axis1=-2, axis2=-1) >= 0),
            "Gram diagonal",
        )
        need(
            np.all(np.max(abs(data-transposed), axis=(-1, -2))
                   <= 2e-12*size),
            "Gram symmetry",
        )
        minimum = np.linalg.eigvalsh((data+transposed)*.5)[..., 0]
        need(np.all(minimum >= -2e-11*size), "Gram positivity")


def contributions(data):
    result = {}
    for j, name in enumerate(NAMES):
        result[name] = []
        for k in range(5):
            x = data[:, j, k, k].astype(np.longdouble)
            total = x.sum()
            if total == 0:
                result[name].append(None)
            else:
                result[name].append(dict(
                    ess=float(total**2/(x@x)),
                    max_share=float(x.max()/total),
                ))
    return result


def pencil(gram, d):
    """Independent Gram reconstruction and generalized Ritz problem."""
    g = (gram+gram.T)/2
    norms = np.sqrt(np.diag(g)[:d])
    need(np.all(norms > 0), "missing independent Gram column")
    scale = np.outer(norms, norms)
    m = g[:d, :d]/scale
    cross = g[:d, 1:d+1]
    h = (cross+cross.T)/(2*scale)

    lam, axes = la.eigh(np.asarray(m, float), driver="evr")
    keep = lam > V["rank_cut"]*lam[-1]
    need(np.any(keep), "empty retained metric")
    u = axes[:, keep].astype(np.longdouble)

    # Keep the original metric in the reduced pencil.
    a = u.T@h@u
    b = u.T@m@u
    e, rot = la.eigh(
        np.asarray((a+a.T)/2, float),
        np.asarray((b+b.T)/2, float),
        driver="gvd",
    )

    c = (u@rot.astype(np.longdouble))/norms[:, None]
    e = e.astype(np.longdouble)
    m0 = g[:d, :d]
    m1 = g[:d, 1:d+1]
    m2 = g[1:d+1, 1:d+1]

    # Evaluate the three terms of the squared residual independently.
    v0 = np.sum(c*(m0@c), axis=0)
    v1 = np.sum(c*(m1@c), axis=0)
    v2 = np.sum(c*(m2@c), axis=0)
    r2 = v2-2*e*v1+e**2*v0

    cond = float(lam[-1]/lam[keep][0])
    eps = np.finfo(float).eps
    roundoff = 128*eps*cond
    bound = 9*(2e-12+roundoff*(1+float(np.max(abs(e)))))
    rbound = 2e-12+8*roundoff*(
        1+float(np.max(abs(v2)+2*abs(e*v1)+abs(e**2*v0)))
    )

    close(v0, np.ones(len(e)), "Ritz normalization",
          2e-12+8*roundoff, 0.)
    need(np.all(r2 >= -rbound), "independent squared residual")

    return dict(
        energies=9*(e+2),
        residual2=r2,
        metric=lam,
        error=bound,
        residual_error=rbound,
    )


def check_stats(actual, series, errors, path):
    expected = jack(series)
    need(set(actual) == set(expected), (path, "statistics fields"))
    bounds = np.asarray(errors, dtype=np.longdouble)

    # The delete-group standard deviation is Lipschitz in its inputs.
    tolerances = dict(
        value=bounds[0],
        se=np.sqrt(127*np.mean(bounds[1:]**2)),
        jack_bias=127*(bounds[0]+bounds[1:].mean()),
    )
    for key in expected:
        close(
            actual[key], expected[key], (path, key),
            float(tolerances[key])+2e-11, 2e-10,
        )


def check_ritz(data, result):
    same(
        sorted(result), ["contributions", "depths"],
        "VMC schema",
    )
    compare(result["contributions"], contributions(data), "contributions")
    need(len(result["depths"]) == 4, "depth count")
    means = leave(data)

    for d, row in enumerate(result["depths"], 1):
        same(row["depth"], d, "depth registration")
        same(sorted(row["diagnostics"]), sorted(NAMES), "channel set")
        spectra = {}
        errors = {}

        for j, name in enumerate(NAMES):
            solves = [pencil(x[j], d) for x in means]
            ranks = sorted({len(x["energies"]) for x in solves})
            first = solves[0]
            diag = row["diagnostics"][name]
            where = (d, name)

            same(diag["ranks"], ranks, (where, "all replica ranks"))
            close(
                diag["metric"], first["metric"],
                (where, "metric spectrum"), 2e-12, 2e-12,
            )
            close(
                diag["energies"], first["energies"],
                (where, "Ritz roots"), first["error"], 2e-12,
            )

            residual = np.asarray(diag["residual"])
            need(np.all(residual >= 0), (where, "residual sign"))
            close(
                (residual/9)**2, first["residual2"],
                (where, "squared residual"),
                first["residual_error"], 2e-10,
            )

            if len(ranks) == 1:
                spectra[name] = np.stack([x["energies"] for x in solves])
                errors[name] = np.array([x["error"] for x in solves])

        expected = {}
        if "vac" in spectra:
            base = spectra["vac"][:, 0]
            berror = errors["vac"]
            expected["E0"] = (base, berror)

            for key in ("J", "phi", "T", "S"):
                channel, index = ("vac", 1) if key == "S" else (key, 0)
                if (channel in spectra
                        and spectra[channel].shape[1] > index):
                    expected[key] = (
                        spectra[channel][:, index]-base,
                        errors[channel]+berror,
                    )

        same(
            sorted(row["estimates"]), sorted(expected),
            (d, "reportable roots"),
        )
        same(
            row["unreportable"],
            sorted(set(("E0", "J", "phi", "T", "S"))-set(expected)),
            (d, "missing or unstable roots"),
        )

        for key, (series, bound) in expected.items():
            check_stats(row["estimates"][key], series, bound, (d, key))


def identical(a, b):
    return (
        a.dtype == b.dtype and a.shape == b.shape
        and a.tobytes(order="C") == b.tobytes(order="C")
    )


def replay(label, data, diag, entry, log):
    import sample
    import states
    import fields

    dt = DT[label]
    cfg = F if dt else V
    seed = CFG["walk"]["seed"] if label == "walk" else cfg["seed"]
    states.CACHE = sample.CACHE = CFG["cache"]

    expected = dict(
        n=5, dt=dt, replay=True,
        method="fields" if dt else label,
        channels=list(NAMES[:3] if dt else NAMES),
        file=entry["file"], sha256=entry["sha256"],
    )

    if label != "walk":
        seconds = entry.get("seconds")
        need(
            type(seconds) is float and math.isfinite(seconds)
            and seconds >= 0 and round(seconds, 4) == seconds,
            "sampling duration metadata",
        )
        expected["seconds"] = seconds

    if dt:
        prop = fields.QuadratureStrang2(5, 1, dt, backend="numba")
        need(
            prop.backend == "numba"
            and prop.field_dist == "gaussian"
            and prop.n_fields == 2*5*9*4,
            "AF configuration",
        )
        close(prop.couplings, COUPLINGS, "couplings", 0., 0.)

        def draw(i):
            rng = sample.stream(seed, 5, round(dt*10000), i)
            return fields.group(prop, F["theta"], F["walkers"], rng)

    else:
        model = states.Local(5, 1, cache=CFG["cache"])
        need(
            model.row.cache_info().maxsize == 8192
            and model.shell.cache_info().maxsize == 8192
            and model.power.cache_info().maxsize == 49152,
            "local cache capacities",
        )
        expected["row_cache_capacity"] = CFG["cache"]

        if label == "walk":
            import walk
            walk.PLAN = sample.PLAN
            walk.CACHE = CFG["cache"]
            walk.ROOT = seed
            walk.RUNS = CFG["walk"]["runs"]
            proposal = walk.Proposal(5, CFG["walk"]["steps"])
            need(
                proposal.neighbors.cache_info().maxsize == 8192
                and proposal.q.cache_info().maxsize == 8192
                and proposal.prob.cache_info().maxsize == 49152
                and walk.stream is sample.stream,
                "walk configuration",
            )
            expected["seed"] = seed

            def draw(i):
                return walk.group(model, proposal, V, i), np.empty(0)

        else:
            size, unrank = states.sampler(5)
            expected["sector_size"] = size

            def draw(i):
                return sample.vmc_group(
                    model, size, unrank, V, i
                ), np.empty(0)

    log["stage"] = "streams"
    stream_ids = set()
    for i in range(128):
        key = (seed, 5, round(dt*10000), i) if dt else (seed, 5, i)
        original = sample.stream(*key).bit_generator
        independent = np.random.PCG64DXSM(list(key))
        same(original.state, independent.state, ("PCG stream", i))
        stream_ids.add(digest(canon(original.state).encode()))

    need(len(stream_ids) == 128, "distinct initial stream states")
    log["checks"].append("PCG64DXSM keys and distinct initial states")

    log["stage"] = "replay"
    bad = []
    first = None
    for i in range(128):
        a, b = draw(i)
        need(
            np.isfinite(a).all() and np.isfinite(b).all(),
            ("nonfinite replay", i),
        )
        if i == 0:
            first = a.copy(), b.copy()
        if not (identical(a, data[i]) and identical(b, diag[i])):
            bad.append(i)

    if label == "vmc":
        expected["row_misses"] = model.row.cache_info().misses

    a, b = draw(0)
    need(
        identical(a, first[0]) and identical(b, first[1]),
        "in-process group zero replay",
    )

    if label == "walk":
        expected["row_misses"] = model.row.cache_info().misses

    log["archived_bitwise_groups"] = 128-len(bad)
    log["replayed_groups"] = 128
    need(not bad, ("archived raw replay", bad))
    same(entry, expected, "complete run metadata")
    log["checks"].append("all raw groups, diagnostics and group zero")


def audit_mc(label, source, hashes, files, log):
    import sample
    import states
    import fields
    import analyse

    isolation(False)
    af = bool(DT[label])
    log["stage"] = "raw"

    same(sample.PLAN, PLAN, "sample plan")
    same(analyse.PLAN, PLAN, "analysis plan")
    same(states.CHANNELS, NAMES, "Gram channels")
    same(fields.NAMES, NAMES[:3], "field channels")

    # sample.SOURCES is a deliberately narrower historical inventory.
    names = (
        "states.py", "fields.py", "sample.py", "analyse.py",
        "plan.json", "plan.md", "propagator.py", "model.py",
    )
    expected_sources = {name: hashes[name] for name in names}
    same(
        [p.name for p in sample.SOURCES],
        list(names),
        "historical source list",
    )
    for p in sample.SOURCES:
        root = LIB if p.name in ("model.py", "propagator.py") else MC
        need(p.resolve() == root/p.name, "historical source location")

    same(
        read(source/"inputs.json"),
        dict(label=label, config=CFG, sources=expected_sources),
        "input configuration and source digests",
    )

    meta = read(source/"complete.json")
    need(
        type(meta) is dict
        and set(meta) == {"plan", "sources", "runs"}
        and type(meta["runs"]) is list and len(meta["runs"]) == 1,
        "completion schema",
    )
    same(meta["plan"], PLAN, "archived plan")
    same(meta["sources"], expected_sources, "archived source digests")

    raw, = [name for name in files if name.endswith(".npz")]
    entry = meta["runs"][0]
    need(
        type(entry) is dict and entry.get("file") == raw
        and entry.get("sha256") == files[raw],
        "raw file digest binding",
    )

    data, diag = arrays(source/raw, af)
    raw_invariants(data, diag, af)
    data.setflags(write=False)
    diag.setflags(write=False)
    log["checks"].append("metadata, raw schema and physical invariants")

    replay(label, data, diag, entry, log)
    isolation(False)

    report_name = "walk.json" if label == "walk" else "estimates.json"
    result = read(source/report_name)
    log["stage"] = "analysis regression"

    if af:
        original = dict(
            slopes=analyse.slopes(data, fields.NAMES),
            max_metric_error=float(diag[:, :, 2].max()),
        )
        same(result, original, "archived AF analysis replay")
    else:
        original = analyse.vmc(data, 5, states.CHANNELS)
        for row in original:
            row["unreportable"] = sorted(
                set(("E0", "J", "phi", "T", "S"))
                - set(row["estimates"])
            )
        same(result["depths"], original, "archived Ritz analysis replay")

    log["checks"].append("original estimator regression")
    log["stage"] = "independent statistics"

    if af:
        independent = slopes(data, diag)
        compare(result, independent, "independent AF statistics")
        log["checks"].append(
            "endpoint diagnostics, flags, paired slopes and jackknife"
        )
    else:
        check_ritz(data, result)
        log["checks"].append(
            "generalized Ritz pencils, residuals, rank stability, "
            "paired jackknife, omissions and contribution shares"
        )

    isolation(False)


# ----------------------------------------------------------------------
# ED-only construction. No imports from sample, states or analyse.
# ----------------------------------------------------------------------

COUPLINGS = (.75, -.25, -.25, .25)


def occupied(x):
    return [i for i in range(20) if x & (1 << i)]


def catalogue():
    """Direct fixed-particle enumeration with both charges and M fixed."""
    masks = []
    for indices in combinations(range(20), 10):
        if (sum(i % 4 < 2 for i in indices) == 5
                and sum(i % 2 == 0 for i in indices) == 5
                and sum(i//4 for i in indices) == 20):
            masks.append(sum(1 << i for i in indices))
    return tuple(sorted(masks))


def act(x, operations):
    """Apply creation/annihilation instructions in action order."""
    sign = 1
    for i, create in operations:
        bit = 1 << i
        if bool(x & bit) == create:
            return None, 0
        if bin(x & (bit-1)).count("1") & 1:
            sign = -sign
        x ^= bit
    return x, sign


@lru_cache(None)
def sphere_rule():
    nodes, weights = roots_jacobi(4, 1, 1)
    return nodes, weights/weights.sum()


@lru_cache(None)
def amplitude(x):
    """Uniform S4 integral using Jacobi quadrature and a beta moment."""
    words = [(x >> (4*j)) & 15 for j in range(5)]
    if any(w not in (9, 6, 3, 12, 5, 10) for w in words):
        return 0.

    p, q, r, s = (words.count(w) for w in (9, 6, 3, 5))
    if r != words.count(12) or s != words.count(10):
        return 0.

    z, w = sphere_rule()
    radial = 1/((r+s+1)*math.comb(r+s, r))
    polynomial = (1+z)**p*(1-z)**q*(1-z*z)**(r+s)
    return float((-1)**r*radial*(w@polynomial)/32)


@lru_cache(None)
def pair_table():
    """Binomial contact tensor, normalized separately on each diagonal."""
    table = [[] for _ in range(9)]
    for t in range(9):
        orbital = [
            (a, t-a, math.comb(4, a)*math.comb(4, t-a))
            for a in range(5) if 0 <= t-a < 5
        ]
        normalizer = sum(c for a, b, c in orbital)
        for a, b, c in orbital:
            for f, g in combinations(range(4), 2):
                table[t].append((
                    4*a+f, 4*b+g, (f, g), math.sqrt(c/normalizer),
                ))
    return table


def local(x):
    """Independent unshifted H column and four unnormalized seed entries."""
    row = {}
    stress = 0.
    paired = ((0, 3), (1, 2))

    for t, terms in enumerate(pair_table()):
        factor = (3*(t-4)**2-20)/40

        for i, j, f, a in terms:
            special = f in paired

            # P dagger P and, for the tensor seed, P P dagger.
            for reverse in ((False, True) if special else (False,)):
                first = (
                    ((j, True), (i, True)) if reverse
                    else ((i, False), (j, False))
                )
                middle, sign = act(x, first)
                if not sign:
                    continue

                for k, l, h, b in terms:
                    both = special and h in paired
                    if f != h and not both:
                        continue

                    second = (
                        ((k, False), (l, False)) if reverse
                        else ((l, True), (k, True))
                    )
                    y, sign2 = act(middle, second)
                    if not sign2:
                        continue

                    weight = a*b*sign*sign2
                    if not reverse:
                        coefficient = 2*int(f == h)-int(both)
                        row[y] = row.get(y, 0.)+coefficient*weight
                    if both:
                        stress += factor*weight*amplitude(y)

    shell = amplitude(x)
    occ = occupied(x)
    current = sum(
        (i//4-2)*(1 if i % 4 < 2 else -1)
        for i in occ
    )
    vector = sum(1 if i % 4 in (0, 3) else -1 for i in occ)

    return row, (shell, shell*current, shell*vector, stress)


class SpinGenerators:
    """Unnormalized Hermitian Pauli products preserving the pair form."""

    def __iter__(self):
        eye = np.eye(2, dtype=complex)
        x = np.array([[0, 1], [1, 0]], complex)
        y = np.array([[0, -1j], [1j, 0]], complex)
        z = np.diag([1., -1.]).astype(complex)
        omega = np.kron(1j*y, x)

        selected = []
        for a in (eye, x, y, z):
            for b in (eye, x, y, z):
                g = np.kron(a, b)
                if np.all(g@omega+omega@g.T == 0):
                    selected.append(g)

        need(len(selected) == 10, "symplectic generator count")
        for g in selected:
            yield g


GEN = SpinGenerators()


def grid():
    """Independent polar rule. Fix the coherent vector's first phase."""
    nodes, weights = roots_legendre(5)
    j = np.arange(5)
    binomial = np.array([math.comb(4, int(k)) for k in j])

    for z, weight in zip(nodes, weights):
        t = (1+z)/2
        magnitudes = np.sqrt(binomial*t**(4-j)*(1-t)**j)
        for k in range(9):
            q = magnitudes*np.exp(2j*np.pi*k*j/9)
            close(np.vdot(q, q), 1., "coherent norm", 2e-14, 0.)
            yield q, math.sqrt(weight/2)



def lift(basis, matrix):
    """Retain charge-changing images until taking the norm square."""
    rows = []
    columns = []
    coefficients = []
    index = {}

    for i, j in zip(*np.nonzero(matrix)):
        for column, x in enumerate(basis):
            y, sign = act(
                x,
                [(int(j), False), (int(i), True)],
            )

            if sign:
                rows.append(index.setdefault(y, len(index)))
                columns.append(column)
                coefficients.append(sign*matrix[i, j])

    operator = sp.csr_matrix(
        (coefficients, (rows, columns)),
        shape=(len(index), len(basis)),
    )

    return operator.conjugate().T@operator


def operators(basis):
    rows = []
    columns = []
    values = []
    images = []
    signs = []
    seeds = []

    index = {x: i for i, x in enumerate(basis)}

    for j, x in enumerate(basis):
        row, seed = local(x)
        seeds.append(seed)

        for y, value in row.items():
            rows.append(index[y])
            columns.append(j)
            values.append(value)

        # The barred orbital and flavor transform sends i to 19-i.
        # Ascending occupied indices remove holes in descending order.
        holes = [19-i for i in occupied(x)]

        images.append(
            index[(1 << 20)-1-sum(1 << i for i in holes)]
        )

        signs.append(
            (-1)**sum(
                19-i+i//4+(i % 4)//2
                for i in occupied(x)
            )
        )

    shape = (len(basis),)*2

    h = sp.csr_matrix(
        (values, (rows, columns)),
        shape=shape,
    )

    parity = sp.csr_matrix(
        (signs, (images, np.arange(len(basis)))),
        shape=shape,
    )

    plus = np.diag(np.sqrt([4, 6, 6, 4]), -1)
    angular = lift(basis, np.kron(plus, np.eye(4)))

    casimir = sum(
        lift(basis, np.kron(np.eye(5), t))
        for t in GEN
    )/8

    need(
        sp.linalg.norm(casimir.imag) < 1e-10,
        "Casimir imaginary component",
    )

    vectors = np.asarray(seeds).T
    norms = np.linalg.norm(vectors, axis=1)

    need((norms > 0).all(), "independent ED seed norm")

    normalized = dict(zip(
        NAMES,
        vectors/norms[:, None],
    ))

    return h, angular, casimir.real, parity, normalized


def wedge(matrix, indices):
    """Fifth exterior power obtained from explicit minors."""
    return np.linalg.det(
        matrix[
            indices[:, None, :, None],
            indices[None, :, None, :],
        ]
    )


def embed(basis, vectors):
    """Embed the neutral M=0 states into two full spin Fock spaces."""
    ix = np.array(list(combinations(range(10), 5)))
    lookup = {tuple(row): i for i, row in enumerate(ix)}

    x = np.zeros((4, len(ix), len(ix)), complex)

    a = []
    b = []
    signs = []

    for column, mask in enumerate(basis):
        occ = occupied(mask)

        up, down = [
            [i for i in occ if i % 4//2 == spin]
            for spin in (0, 1)
        ]

        u, d = [
            lookup[tuple(2*(i//4)+i % 2 for i in modes)]
            for modes in (up, down)
        ]

        sign = (-1)**sum(i > j for i in up for j in down)

        x[:, u, d] = [
            sign*vectors[key][column] for key in NAMES
        ]

        a.append(u)
        b.append(d)
        signs.append(sign)

    close(
        np.linalg.norm(x, axis=(1, 2)),
        np.ones(4),
        "Fock embedding",
    )

    plus = np.diag(np.sqrt([4, 6, 6, 4]), -1)

    # The M=0 projection of a finite rotation must equal
    # P_ell(cos beta) times the original state.
    for beta in (.617, 1.231):
        rotation = wedge(
            np.kron(
                la.expm(beta*(plus-plus.T)/2),
                np.eye(2),
            ),
            ix,
        )

        projected = (
            (rotation@x@rotation.T)[:, a, b]
            * np.array(signs)
        )

        for v, key in zip(projected, NAMES):
            coefficient = scipy.special.eval_legendre(
                LABELS[key][0],
                np.cos(beta),
            )

            need(
                np.linalg.norm(v-coefficient*vectors[key]) <= 1e-10,
                ("finite rotation", key),
            )

    return ix, x[:3]


def finite(ix, start, dt):
    """Analytic Gaussian transfer in a coherent orbital frame.

    Each coherent orbital is rotated to orbital zero with a Householder
    reflection. Charge and Z factors are diagonal. The squared X and Y
    factors exchange the two singly occupied valleys. This avoids the
    production fourth-degree polynomial in lifted density matrices.
    """
    mask = (ix == 0).any(axis=1).astype(int)
    second = (ix == 1).any(axis=1).astype(int)

    z = mask-second
    charge = mask+second-1

    both = np.outer(abs(z), abs(z))
    singles = np.add.outer(abs(z), abs(z))-2*both

    lookup = {tuple(row): i for i, row in enumerate(ix)}

    swap = np.array([
        lookup[tuple(sorted(
            1-v if v < 2 else v
            for v in row
        ))]
        for row in ix
    ])

    frames = []

    for q, rho in grid():
        w = q.copy()
        w[0] += 1

        rotation = (
            np.eye(5)
            - 2*np.outer(w, w.conj())/np.vdot(w, w)
        )

        u = wedge(np.kron(rotation, np.eye(2)), ix)

        close(
            u@u,
            np.eye(len(ix)),
            "exterior Householder involution",
            2e-11,
            2e-11,
        )

        a = -.5*dt*rho**2*np.array(COUPLINGS)

        d0 = np.exp(a[0]*np.add.outer(charge, charge)**2)
        dz = np.exp(a[3]*np.add.outer(z, z)**2)

        f = np.expm1(4*a[1])/2

        diagonal = (
            1
            + np.expm1(a[1])*singles
            + f*both
        )

        flips = [
            both*f,
            -np.outer(z, z)*f,
        ]

        frames.append((u, d0, dz, diagonal, flips))

    ends = [round(t/(2*dt)) for t in F["theta"]]

    close(
        np.array(ends)*2*dt,
        F["theta"],
        "finite time grid",
    )

    x = start.copy()
    paths = [np.ones(3)]

    for step in range(1, ends[-1]+1):
        for reverse in (False, True):
            ordered = reversed(frames) if reverse else frames

            for u, d0, dz, diagonal, flips in ordered:
                y = u@x@u.T

                y *= dz if reverse else d0

                for factor in (flips[::-1] if reverse else flips):
                    y = (
                        diagonal*y
                        + factor*y[:, swap][:, :, swap]
                    )

                y *= d0 if reverse else dz
                x = u@y@u.T

        need(np.isfinite(x).all(), "finite transfer overflow")

        if step in ends:
            paths.append(
                np.linalg.norm(x, axis=(1, 2))**2
            )

    return dict(zip(
        NAMES[:3],
        np.stack(paths).T.tolist(),
    ))


def audit_ed(obj, log):
    import reference
    from dqcp_v2 import ed

    isolation(True)

    same(reference.LABELS, LABELS, "reference labels")
    same(list(obj), ["5"], "ED job")

    result = obj["5"]

    same(
        sorted(result),
        ["blocks", "finite", "gaps", "paths"],
        "ED top-level schema",
    )

    for name in ("paths", "blocks"):
        same(
            sorted(result[name]),
            sorted(NAMES),
            "ED sector set",
        )

    log["stage"] = "independent Hamiltonian, labels and rotations"

    basis = catalogue()

    h, angular, casimir, parity, vectors = operators(basis)

    original_basis, original_h = ed.hamiltonian(5, 1)
    need(basis == original_basis, "ED basis coverage")

    pairs = [
        (h, original_h),
        (angular, ed.angular_momentum_squared(basis, 5)),
        (casimir, ed.so5_casimir(basis, 5)),
        (parity, ed.particle_hole_parity(basis, basis, 5)),
    ]

    for independent, original in pairs:
        need(
            sp.linalg.norm(independent-original) < 1e-10
            and sp.linalg.norm(independent-independent.T) < 1e-10,
            "independent operator reconstruction",
        )

    need(
        sp.linalg.norm(
            parity@parity-sp.eye(len(basis))
        ) < 1e-10,
        "particle-hole involution",
    )

    ix, start = embed(basis, vectors)

    replayed, replay_basis, original_seeds = reference.exact(5, PLAN)
    need(replay_basis == basis, "replayed ED basis")

    for key in NAMES:
        archived = result["blocks"][key]
        regenerated = replayed["blocks"][key]

        need(
            type(archived["error"]) is float
            and 0 <= archived["error"] < 1e-9,
            ("archived ED residual threshold", key),
        )
        close(
            archived["error"], regenerated["error"],
            ("original ED residual replay", key),
            2e-12, 2e-6,
        )

        for field in (
            "block", "lowest", "lowest_weight",
            "lowest_multiplicity", "levels", "ritz",
        ):
            compare(
                archived[field], regenerated[field],
                "ED replay."+key+"."+field, 2e-11,
            )

    compare(result["paths"], replayed["paths"], "ED path replay", 2e-11)
    compare(result["gaps"], replayed["gaps"], "ED gap replay", 2e-11)
    log["checks"].append("original ED solver and residual replay")
    del replayed

    p0 = round(vectors["vac"]@(parity@vectors["vac"]))

    need(abs(p0) == 1, "vacuum parity")

    log["checks"].append(
        "independent basis, Hamiltonian, SO(5), parity and two rotations"
    )

    log["stage"] = "sector resolution"

    # Separate the joint symmetry sectors with an independent
    # incommensurate linear combination. Verify the individual
    # operators again on every selected subspace.
    mixed_operator = (
        angular
        + np.sqrt(2)*casimir
        + np.sqrt(3)*parity
    )

    values, axes = la.eigh(
        mixed_operator.toarray(),
        driver="evd",
    )

    times = np.array([0.]+F["theta"])
    levels = {}

    for key, (ell, c2, physical_parity) in LABELS.items():
        v = vectors[key]

        need(
            np.linalg.norm(
                v-np.sign(v@original_seeds[key])*original_seeds[key]
            ) < 1e-10,
            ("independent seed", key),
        )

        targets = (
            ell*(ell+1),
            c2,
            p0*(-1)**ell*physical_parity,
        )

        target = np.dot(
            [1, np.sqrt(2), np.sqrt(3)],
            targets,
        )

        subspace = axes[:, abs(values-target) < 1e-9]

        need(
            subspace.shape[1] > 0,
            ("empty target sector", key),
        )

        for matrix, quantum_number in zip(
            (angular, casimir, parity),
            targets,
        ):
            need(
                la.norm(matrix@v-quantum_number*v) < 1e-10
                and la.norm(
                    matrix@subspace-quantum_number*subspace
                ) < 1e-8,
                ("sector quantum numbers", key),
            )

        energies, rotation = la.eigh(
            subspace.T@(h@subspace)
        )

        modes = subspace@rotation

        need(
            la.norm(h@modes-modes*energies) < 1e-8,
            ("sector residual", key),
        )

        weights = np.square(modes.T@v)

        close(
            weights.sum(),
            1.,
            "independent spectral normalization",
            1e-10,
            0.,
        )

        block = result["blocks"][key]

        need(
            type(block["error"]) is float
            and 0 <= block["error"] < 1e-9,
            ("recorded ED residual", key),
        )

        actual = np.array(block["weights"])

        need(
            actual.shape == energies.shape
            and actual.dtype == np.float64
            and np.all(actual >= 0)
            and np.all(np.diff(block["levels"]) >= 0),
            ("spectral weights and ordering", key),
        )

        boundaries = (
            np.flatnonzero(np.diff(energies) >= 1e-9)+1
        )

        clusters = np.split(
            np.arange(len(energies)),
            boundaries,
        )

        for group in clusters:
            close(
                actual[group].sum(),
                weights[group].sum(),
                ("degenerate spectral weight", key),
                1e-8,
                1e-8,
            )

        close(
            actual.sum(),
            1.,
            "stored spectral normalization",
            1e-10,
            0.,
        )

        low = energies-energies[0] < 1e-9

        columns = [v]
        ritz_values = []

        for _ in range(4):
            matrix = np.column_stack(columns)
            matrix /= np.linalg.norm(matrix, axis=0)

            lam, axes0 = la.eigh(matrix.T@matrix)

            retained = matrix@axes0[:, lam > 1e-9*lam[-1]]
            q = la.qr(retained, mode="economic")[0]

            ritz_values.append(
                la.eigvalsh(q.T@(h@q)).tolist()
            )

            columns.append(h@columns[-1]/9-2*columns[-1])

        compare(
            block,
            dict(
                levels=energies.tolist(),
                weights=actual.tolist(),
                error=block["error"],
                lowest=float(energies[0]),
                lowest_weight=float(weights[low].sum()),
                lowest_multiplicity=int(low.sum()),
                block=len(energies),
                ritz=ritz_values,
            ),
            key,
            1e-8,
        )

        independent_path = (
            np.exp(np.outer(times, 18-energies))@weights
        )

        close(
            result["paths"][key],
            independent_path,
            ("independent continuous path", key),
        )

        recorded_path = (
            np.exp(
                np.outer(
                    times,
                    18-np.array(block["levels"]),
                )
            )@actual
        )

        close(
            result["paths"][key],
            recorded_path,
            ("stored spectral path", key),
        )

        levels[key] = energies

    base = levels["vac"][0]

    close(
        la.eigvalsh(
            h.toarray(),
            subset_by_index=[0, 0],
        )[0],
        base,
        "global neutral-sector minimum",
    )

    gaps = {
        key: float(levels[key][0]-base)
        for key in NAMES[1:]
    }

    need(len(levels["vac"]) >= 2, "second scalar root")
    gaps["S"] = float(levels["vac"][1]-base)

    compare(result["gaps"], gaps)

    log["checks"].append(
        "sector spectra, degenerate weights, Ritz roots, paths and gaps"
    )

    log["stage"] = "finite steps"

    same(
        sorted(result["finite"]),
        ["0.02", "0.04"],
        "finite-step registration",
    )

    for dt in F["steps"]:
        independent = finite(ix, start, dt)

        compare(
            result["finite"][str(dt)],
            independent,
            "finite-step transfer",
            2e-8,
        )

        log["checks"].append(
            "independent coherent-frame transfer "+str(dt)
        )

    isolation(True)
