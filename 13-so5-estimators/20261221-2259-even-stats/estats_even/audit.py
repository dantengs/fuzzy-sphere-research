"""Blind, supplementary diagnostics. No prediction or reference is an input.

The only matrix sources are trace, blocks, combined and thirds of one MC archive.
The observations in a chain are correlated. Every delete-one is a whole chain.
Indices of rows, chains, measurements and separations start at zero.
"""
import hashlib
import json
import os
from pathlib import Path
import sys

import numpy as np
import scipy

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / f) for f in ("pairanalysis", "routeE", "estats/v1")]
import expanded as E
from diagnostics import (CHAINS, THIRDS, SHIFTS, FIELDS, quantities, jackknife,
                         paired, influences, concentration, weights, share)

MEANS = ("one", "late", "two", "j", "energy")
ARRAYS = MEANS + ("disc", "conn")
BLOCKS = ("weight", "singlet_one", "singlet_two", "spin", "energy")
SOURCES = {5: "score/fresh01/aggregate", 8: "evenmc/mc/aggregate"}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def save(path, obj):
    with path.open("x") as f:
        json.dump(obj, f, allow_nan=False, default=lambda x: x.tolist(), sort_keys=True)


def check(x, y, name):
    if (x.shape != y.shape or not np.isfinite(x).all() or not np.isfinite(y).all()
            or not np.allclose(x, y, rtol=5e-11, atol=5e-11)):
        raise ValueError("inconsistent_" + name)


def check_rows(trace, sl, rows, block):
    """Reweight all entries, without inferring a late value by reflection."""
    w = trace["weight"][:, sl]
    if w.shape[0] != CHAINS or not np.isfinite(w).all() or np.any((w <= 0) | (w > 1)):
        raise ValueError("invalid_weights")
    totals = w.sum(axis=1)
    keep = np.vstack([np.ones(CHAINS), 1 - np.eye(CHAINS)])
    den = keep @ totals
    if not np.isfinite(den).all() or np.any(den <= 0):
        raise ValueError("invalid_denominator")
    # singlet_one uses ordered unique cuts 89..111. spin[...,3] is current_J.
    if block is not None:
        check(totals, block["weight"], "block_weight")
        by_key = dict(one=block["singlet_one"][:, 11::-1], late=block["singlet_one"][:, 11:],
                      two=block["singlet_two"], j=block["spin"][:, :, 3],
                      energy=block["energy"][:, 0])
    for name in MEANS:
        numer = np.einsum("rt,rt...->r...", w, trace[name][:, sl])
        if block is not None:
            check(numer, by_key[name], "block_" + name)
        ref = np.einsum("ir,r...->i...", keep / den[:, None], numer)
        check(rows[name], ref, name)
    disc = rows["late"][..., :, None] * rows["one"][..., None, :]
    check(rows["disc"], disc, "disc")
    check(rows["conn"], rows["two"] - disc, "conn")
    return den


def angles(vectors):
    """atan2 of exterior norm and absolute dot product, invariant to sign/scale."""
    v = vectors[0]
    radians = []
    for u in vectors[1:]:
        if any(a is None or not np.isfinite(a).all() or not np.linalg.norm(a)
               for a in (u, v)):
            radians.append(None)
            continue
        m = np.outer(v, u)
        if m.shape[0] != m.shape[1]:
            raise ValueError("mixed_dimensions")
        wedge = (m - m.T)[np.triu_indices(len(v), 1)]
        radians.append(np.arctan2(np.linalg.norm(wedge), abs(np.dot(u, v))))
    complete = len(radians) == CHAINS and None not in radians
    return dict(missing=radians.count(None), max_rad=max(radians) if complete else None,
                median_rad=np.median(radians) if complete else None), radians


def fixed_direction(rows, v, reestimated):
    """Hold only the full-sample direction fixed. Never replace a failed refit."""
    if v is None:
        return {}, {}
    v = np.asarray(v)
    # Reproject the matrices from every replicate, including invalid pencils.
    m = np.array([r["S"]["moments"] for r in rows])
    proj = v @ m @ v
    table = {f"M{i}": proj[:, i].tolist() for i in range(4)}
    for key, d in SHIFTS.items():
        table["S_" + key] = [float(-np.log(p[d]/p[0]) / (.08*d)) if 0 < p[d] < p[0]
                             else None for p in proj]
    summary, evidence = {}, {}
    for key, values in table.items():
        diag, record = jackknife(values)
        se = record["se"]
        other = reestimated[key]["se"]
        diag["refit_over_fixed_se"] = other/se if other is not None and se else None
        summary[key] = diag
        evidence[key] = dict(record, values=values)
    return summary, evidence


def analyze_group(n, values, w, den):
    c, j = values["conn"].real, values["j"].real
    result = E.extract_mc(n, c[0], j[0], c[1:], j[1:])
    rows = [result] + result["deletions"]
    if [(r["index"], r["source_row"]) for r in rows[1:]] != [(i, i+1) for i in range(CHAINS)]:
        raise ValueError("unaligned_deletions")
    v = [r["S"]["anchor"]["direction"] for r in rows]
    angular, radians = angles(v)
    table = [quantities(row) for row in rows]
    theta = {key: [t[key] for t in table] for key in table[0]}
    quality = {f: dict(full_reason_count=len(result[f]["reasons"]),
                       invalid_deletions=len(result[f]["mc"]["invalid_loo"]),
                       relative_se=result[f]["mc"]["relative_se"]) for f in FIELDS}
    stats, details = {}, {}
    for key, series in theta.items():
        stats[key], details[key] = jackknife(series)
    fixed, fixed_detail = fixed_direction(rows, v[0], details)
    return (dict(quality=quality, weights=weights(w), angle=angular, deletion=stats, fixed=fixed),
            dict(extraction=result, theta=theta, jackknife=details, angle_rad=radians,
                 denominators=den, fixed=fixed_detail))


def peak(h):
    if h is None or not np.isfinite(h).all() or not np.any(h):
        return None
    i, t = np.unravel_index(np.argmax(abs(h)), h.shape)
    return dict(chain=int(i), measurement=int(t), peak_measurement_h2=share(h),
                peak_chain_h2=share(h.sum(axis=1)))


def pair_peaks(trace, full):
    """All ordered connected real and imaginary entries; no v needed."""
    result = {}
    w = trace["weight"][..., None]
    size = trace["one"].shape[-1]
    for a in range(size):
        for b in range(size):
            l, r = full["late"][0, :, a], full["one"][0, :, b]
            h = w * (trace["two"][..., a,b] - full["two"][0, :, a,b]
                     - (trace["late"][..., a]-l)*r - l*(trace["one"][..., b]-r))
            result[f"{2*a},{2*b}"] = {
                part: [peak(z[..., i]) for i in range(12)]
                for part, z in (("Re", h.real), ("Im", h.imag))}
    return result


def analyze(n, trace, blocks, groups, length):
    shape = (CHAINS, 3*length)
    size = (n + 1)//2
    dims = dict(one=(12,size), late=(12,size), two=(12,size,size), j=(12,), energy=(), weight=())
    for key, axes in dims.items():
        target = np.dtype("f8" if key == "weight" else "c16")
        if trace[key].shape != shape + axes or trace[key].dtype != target:
            raise ValueError("trace_layout_" + key)
    brief, sealed = {}, {}
    for result in (brief, sealed):
        result.update(groups={}, influence={})
    for i, key in enumerate(("all",) + THIRDS):
        sl = slice((i-1)*length, i*length) if i else slice(None)
        block = {k: a[:, i-1] for k,a in blocks.items()} if i else None
        den = check_rows(trace, sl, groups[key], block)
        brief["groups"][key], sealed["groups"][key] = analyze_group(n, groups[key],
                                                                    trace["weight"][:, sl], den)
    for lo, hi in (("B1","B2"), ("B2","B3"), ("B1","B3")):
        key = f"paired_{hi}_{lo}"
        brief[key], sealed[key] = paired(*(sealed["groups"][g]["theta"] for g in (lo,hi)))
    s = sealed["groups"]["all"]["extraction"]["S"]
    series = influences(trace, groups["all"], s)
    sealed["peak"] = {k: peak(h) for k,h in series.items()}
    sealed["pair_peaks"] = pair_peaks(trace, groups["all"])
    for key, h in series.items():
        brief["influence"][key], sealed["influence"][key] = concentration(h)
    return brief, sealed, {k:h for k,h in series.items() if h is not None}


def read(path, keys):
    with np.load(path, allow_pickle=False) as f:
        return {key: f[key] for key in keys}


def run(n, out):
    plan = json.loads((ROOT / "even_plan.json").read_text())
    for module in ("pairanalysis/expanded.py", "routeE/moments.py", "p08/blind2/extract.py"):
        if digest(ROOT/module) != plan["artifacts"][module]:
            raise RuntimeError("estimator_identity")
    src = ROOT / SOURCES[n]
    files = {key:src/(key+".npz") for key in ("trace","blocks","combined","thirds")}
    files["meta"] = src/"meta.json"
    if any(p.resolve() != p for p in files.values()):
        raise ValueError("input_path")
    inputs = {k:digest(f) for k,f in files.items()}
    meta = json.loads(files["meta"].read_text())
    identities = [r["source"] for r in meta["resources"]]
    if (meta["chains"] != CHAINS or meta["measurements"] != CHAINS*288
            or [r["chain_id"] for r in identities] != list(range(CHAINS))
            or any(len({r[k] for r in identities}) != CHAINS for k in ("run_id","input_sha256"))):
        raise ValueError("chain_identity")
    if n == 8 and any(r[k] != plan["n8_mc"][k] for r in identities for k in ("root_seed","task_id")):
        raise ValueError("stream_identity")
    trace = read(files["trace"], MEANS+("weight",))
    blocks = read(files["blocks"], BLOCKS)
    groups = {"all":read(files["combined"], ARRAYS)}
    with np.load(files["thirds"], allow_pickle=False) as f:
        for key in THIRDS:
            groups[key] = {k:f[key+"_"+k] for k in ARRAYS}
    brief, sealed, series = analyze(n, trace, blocks, groups, 96)
    if {k:digest(f) for k,f in files.items()} != inputs:
        raise ValueError("input_changed")
    evidence = out/"sealed"
    evidence.mkdir()
    save(evidence/"evidence.json", sealed)
    np.savez(evidence/"influences.npz", **series)
    save(out/"blind.json", brief)
    save(out/"receipt.json", dict(n=n, inputs=inputs, lock=digest(HERE/"LOCK.sha256"),
         numpy=np.__version__, scipy=scipy.__version__, python=sys.version, groups=list(groups),
         chains=CHAINS, measurements_per_chain=288, all_trace_rows_checked=True,
         host=os.environ["SLURMD_NODENAME"], job=os.environ["SLURM_JOB_ID"]))
    return brief, series


if __name__ == "__main__":
    if sys.argv[1] != "released8" or os.environ.get("STATS_RELEASE") != "released8":
        raise SystemExit("separate release required")
    run(8, Path(sys.argv[2]))
