"""Portable cumulative correlators and exact subtraction of recorded accumulators.

No normalized means are differenced. Integer dyadic arithmetic first subtracts
the recorded binary64 numerators and weights, including their shared chain
exponents; only the final ratio is rounded. This cannot recover rounding already
lost inside the sampler. Public chain weights are rounded to the existing
binary64 extended-exponent API after subtraction.
"""
from __future__ import annotations

import base64
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path
import zlib

import numpy as np

from so5_sphere_qmc._xfloat import xf_from_dyadic


FORMAT = "delta-s-correlator-raw-v1"
GROUPS = (("c2_", "keys_2pt", "means_2pt"),
          ("c1t2_", "keys_1pt", "means_1pt_t2"),
          ("c1t1_", "keys_1pt", "means_1pt_t1"),
          ("c1bt_", "keys_1pt_by_time", "means_1pt_by_time"))
_PROGRESS = {"done_sweeps", "done_warmup", "hist_bin_size", "pending_count",
             "checkpoint_timing_mode", "acc_worker_wall_s", "acc_worker_cpu_s"}


def _json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _digest(value):
    return hashlib.sha256(_json(value)).hexdigest()


def _encode(array, integer=False):
    a = np.asarray(array)
    if integer and a.dtype.kind not in "iu":
        raise ValueError("exponents must be integers")
    a = np.ascontiguousarray(a, dtype="<i8" if integer else "<f8")
    raw = a.tobytes()
    return {"dtype": a.dtype.str, "shape": list(a.shape),
            "sha256": hashlib.sha256(raw).hexdigest(),
            "base64zlib": base64.b64encode(zlib.compress(raw)).decode("ascii")}


def _decode(item):
    if item["dtype"] not in ("<f8", "<i8"):
        raise ValueError("unsupported array dtype")
    shape = item["shape"]
    if not isinstance(shape, list) or any(type(n) is not int or n < 0 for n in shape):
        raise ValueError("invalid array shape")
    try:
        raw = zlib.decompress(base64.b64decode(item["base64zlib"], validate=True))
    except Exception as exc:
        raise ValueError("invalid compressed array") from exc
    if hashlib.sha256(raw).hexdigest() != item["sha256"]:
        raise ValueError("array SHA256 mismatch")
    if len(raw) != int(np.prod(shape, dtype=object)) * 8:
        raise ValueError("array byte length mismatch")
    return np.frombuffer(raw, dtype=item["dtype"]).reshape(shape).copy()


def _identity(meta, across_chunks=False):
    ignored = _PROGRESS | ({"chunk_id", "seed_entropy", "chains"} if across_chunks else set())
    return {k: v for k, v in meta.items() if k not in ignored}


def _corr_identity(meta):
    return {k: v for k, v in meta.items() if k != "count"}


def _validate_chunk(chunk):
    meta, corr, arrays = chunk["meta"], chunk["corr_meta"], chunk["arrays"]
    for key in ("chunk_id", "seed_entropy", "chains", "done_sweeps", "measure_every"):
        if type(meta.get(key)) is not int or meta[key] < (1 if key in ("chains", "measure_every") else 0):
            raise ValueError("invalid checkpoint identity/progress: " + key)
    chains = meta["chains"]
    if type(corr.get("count")) is not int or corr["count"] <= 0:
        raise ValueError("correlator count must be positive")
    if corr["count"] != (meta["done_sweeps"] + meta["measure_every"] - 1) // meta["measure_every"]:
        raise ValueError("inconsistent correlator count and sweeps")
    for key in ("n", "slices", "n_anchors", "min_buffer", "anchor_grid_step"):
        if key in meta and corr.get(key) != meta[key]:
            raise ValueError("correlator metadata mismatch: " + key)
    # The sampler records the requested Theta in checkpoint metadata, while
    # both correlator backends reconstruct L*(Theta/L). Preserve both formats:
    # accept only these two exact binary64 values, never a generic isclose.
    theta = meta.get("theta")
    length = meta.get("slices")
    corr_theta = corr.get("theta")
    if (isinstance(theta, bool) or not isinstance(theta, (int, float))
            or not math.isfinite(theta) or theta <= 0
            or type(length) is not int or length <= 0
            or isinstance(corr_theta, bool) or not isinstance(corr_theta, (int, float))
            or not math.isfinite(corr_theta)):
        raise ValueError("invalid correlator theta/slices")
    dt = float(theta / length)
    roundtrip = float(length * dt)
    if corr.get("dt") != dt:
        raise ValueError("correlator metadata mismatch: dt")
    if (corr_theta not in (theta, roundtrip)
            or abs(corr_theta-theta) > math.ulp(float(theta))):
        raise ValueError("correlator metadata mismatch: theta")
    if "correlator_tau_steps" in meta and meta["correlator_tau_steps"] != corr["tau_steps"]:
        raise ValueError("correlator tau_steps mismatch")
    w, e = arrays["acc_corr_w_sum"], arrays["acc_corr_w_exp"]
    if (w.shape != (chains,) or e.shape != (chains,) or e.dtype.kind not in "iu"
            or not np.isfinite(w).all() or np.any(w <= 0)
            or np.any(np.abs(e.astype(object)) > 100000)):
        raise ValueError("invalid or nonpositive cumulative chain weights")
    expected = {"acc_corr_w_sum", "acc_corr_w_exp"}
    for prefix, key, _ in GROUPS:
        names = corr[key]
        if not isinstance(names, list) or len(names) != len(set(names)):
            raise ValueError("invalid correlator channel keys")
        for name in names:
            array_key = prefix + name
            expected.add(array_key)
            a = arrays[array_key]
            time_count = len(corr["unique_times"] if prefix == "c1bt_" else corr["taus"])
            if a.ndim < 2 or a.shape[:2] != (chains, time_count) or not np.isfinite(a).all():
                raise ValueError("invalid correlator accumulator: " + array_key)
    if set(arrays) != expected or not corr["keys_2pt"]:
        raise ValueError("correlator accumulator key mismatch")
    if set(corr["keys_1pt"]) != set(corr["keys_1pt_by_time"]):
        raise ValueError("per-time endpoint means are required for every one-point channel")


def _unpack(pack):
    if pack.get("format") != FORMAT or pack.get("sha256") != _digest({k: v for k, v in pack.items() if k != "sha256"}):
        raise ValueError("raw pack format or metadata SHA256 mismatch")
    chunks = []
    for item in pack["chunks"]:
        chunk = {"meta": item["meta"], "corr_meta": item["corr_meta"],
                 "arrays": {k: _decode(v) for k, v in item["arrays"].items()}}
        _validate_chunk(chunk)
        chunks.append(chunk)
    if not chunks:
        raise ValueError("empty cumulative pack")
    chunks.sort(key=lambda c: c["meta"]["chunk_id"])
    ids = [c["meta"]["chunk_id"] for c in chunks]
    if len(set(ids)) != len(ids):
        raise ValueError("duplicate chunk identity")
    for chunk in chunks[1:]:
        if (_identity(chunk["meta"], True) != _identity(chunks[0]["meta"], True)
                or chunk["corr_meta"] != chunks[0]["corr_meta"]
                or chunk["meta"]["done_sweeps"] != chunks[0]["meta"]["done_sweeps"]):
            raise ValueError("incompatible or unsynchronized checkpoint chunks")
    return chunks


def export_checkpoint_correlators(checkpoint_dir):
    """Read only chunk_*.npz files; return a self-contained, JSON-safe raw pack."""
    paths = sorted(Path(checkpoint_dir).glob("chunk_*.npz"))
    if not paths:
        raise ValueError("no chunk checkpoints found")
    chunks = []
    for path in paths:
        with np.load(path, allow_pickle=False) as data:
            meta = json.loads(str(data["meta_json"].item()))
            corr = json.loads(str(data["corr_meta_json"].item()))
            names = ["acc_corr_w_sum", "acc_corr_w_exp"]
            for prefix, key, _ in GROUPS:
                names.extend(prefix + name for name in corr[key])
            arrays = {name: np.array(data[name], copy=True) for name in names}
        _validate_chunk({"meta": meta, "corr_meta": corr, "arrays": arrays})
        chunks.append({"meta": meta, "corr_meta": corr,
                       "arrays": {k: _encode(v, k == "acc_corr_w_exp") for k, v in arrays.items()}})
    pack = {"format": FORMAT, "chunks": chunks,
            "exactness": "exact differences of recorded float accumulators; prior rounding is irreversible"}
    pack["sha256"] = _digest(pack)
    _unpack(pack)
    return pack


def _dyadic(value, exponent):
    numerator, denominator = float(value).as_integer_ratio()
    return numerator, int(exponent) - (denominator.bit_length() - 1)


def _difference(later, later_exp, earlier=0., earlier_exp=0):
    a, ea = _dyadic(later, later_exp)
    b, eb = _dyadic(earlier, earlier_exp)
    if not a:
        return -b, eb
    if not b:
        return a, ea
    exponent = min(ea, eb)
    return (a << (ea - exponent)) - (b << (eb - exponent)), exponent


def _ratio(numerator, denominator):
    a, ea = numerator
    b, eb = denominator
    shift = ea - eb
    if shift >= 0:
        a <<= shift
    else:
        b <<= -shift
    result = float(Fraction(a, b))
    if not np.isfinite(result):
        raise ValueError("nonfinite normalized increment")
    return result


def subtract_cumulative(later, earlier=None):
    """Return summarize_plan_correlators input for the positive interval.

    Chain order is sorted chunk ID followed by local chain index; ``chain_ids``
    additionally includes each chunk's seed to prevent independent-run mixing.
    """
    late = _unpack(later)
    early = _unpack(earlier) if earlier is not None else None
    if early is not None and [c["meta"]["chunk_id"] for c in late] != [c["meta"]["chunk_id"] for c in early]:
        raise ValueError("cumulative chain identities differ")
    output = _corr_identity(late[0]["corr_meta"])
    output = {k: v for k, v in output.items() if not k.startswith("keys_")}
    output.update({group: {} for _, _, group in GROUPS})
    output["chain_ids"] = []
    output["raw_provenance"] = {
        "later_sha256": later["sha256"],
        "earlier_sha256": earlier["sha256"] if earlier is not None else None,
        "exactness": later.get("exactness"),
        "chunks": [],
    }
    wm, we = [], []
    counts = []
    for ci, chunk in enumerate(late):
        prior = early[ci] if early is not None else None
        meta, corr, arrays = chunk["meta"], chunk["corr_meta"], chunk["arrays"]
        if prior is not None:
            if (_identity(meta) != _identity(prior["meta"])
                    or _corr_identity(corr) != _corr_identity(prior["corr_meta"])):
                raise ValueError("cumulative metadata identity mismatch")
            if meta["done_sweeps"] <= prior["meta"]["done_sweeps"]:
                raise ValueError("sweep increment must be positive")
        count = corr["count"] - (prior["corr_meta"]["count"] if prior is not None else 0)
        if count <= 0:
            raise ValueError("measurement increment must be positive")
        counts.append(count)
        output["raw_provenance"]["chunks"].append({
            "chunk_id": meta["chunk_id"], "seed_entropy": meta["seed_entropy"],
            "chains": meta["chains"],
            "start_sweep": prior["meta"]["done_sweeps"] + 1 if prior is not None else 1,
            "end_sweep": meta["done_sweeps"], "measurement_count": count,
        })
        before = prior["arrays"] if prior is not None else None
        for c in range(meta["chains"]):
            e = int(arrays["acc_corr_w_exp"][c])
            e0 = int(before["acc_corr_w_exp"][c]) if before is not None else 0
            weight = _difference(arrays["acc_corr_w_sum"][c], e,
                                 before["acc_corr_w_sum"][c] if before is not None else 0., e0)
            if weight[0] <= 0:
                raise ValueError("chain weight increment must be positive")
            m, exp = xf_from_dyadic(*weight)
            wm.append(m)
            we.append(exp)
            output["chain_ids"].append([meta["chunk_id"], meta["seed_entropy"], c])
            for prefix, keys, group in GROUPS:
                for name in corr[keys]:
                    key = prefix + name
                    values = arrays[key][c]
                    old = before[key][c] if before is not None else np.zeros_like(values)
                    if values.shape != old.shape:
                        raise ValueError("cumulative accumulator shape mismatch")
                    normalized = np.array([_ratio(_difference(v, e, v0, e0), weight)
                                           for v, v0 in zip(values.flat, old.flat)]).reshape(values.shape)
                    output[group].setdefault(name, []).append(normalized)
    if len(set(counts)) != 1:
        raise ValueError("inconsistent chunk measurement increments")
    for _, _, group in GROUPS:
        output[group] = {k: np.asarray(v) for k, v in output[group].items()}
    output["count"] = counts[0]
    output["chain_weights_xf"] = (np.asarray(wm), np.asarray(we, dtype=np.int64))
    return output
