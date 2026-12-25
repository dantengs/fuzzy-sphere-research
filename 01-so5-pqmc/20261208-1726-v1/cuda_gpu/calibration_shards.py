"""Persist per-chain GPU sufficient statistics and pool independent Philox shards."""
import json
import os
from pathlib import Path
import tempfile

import numpy as np

from cluster import run_cpp_high_rank_spectrum as hr
from cpp_cpu.wrapper import summarize_plan_correlators
from so5_sphere_qmc.afqmc import _measurement_summary
from so5_sphere_qmc.angular import summarize_angular, summarize_multipoles


MEANS = ("means_2pt", "means_1pt_t2", "means_1pt_t1", "means_1pt_by_time")
SAMPLES = ("samples", "weights", "angular_samples", "multipole_samples")
CHAINS = ("accepts", "tuned_step_by_chain")


def _json_value(x):
    if isinstance(x, np.generic):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    raise TypeError(type(x).__name__)


def store_raw(path, raw, sampling_id, plan_id):
    """Use a non-executable archive so every numeric axis retains its native dtype."""
    corr = raw["correlator_data"]
    if corr["operator_plan_fingerprint"] != plan_id:
        raise ValueError("native operator plan fingerprint mismatch")
    arrays = {key: raw[key] for key in SAMPLES + CHAINS}
    arrays["mantissa"], arrays["exponent"] = corr["chain_weights_xf"]
    metadata = {key: value for key, value in corr.items()
                if key not in (*MEANS, "chain_weights_xf", "chain_weights")}
    for group in MEANS:
        arrays.update({group + "/" + name: value for name, value in corr[group].items()})
    header = dict(schema=1, sampling=sampling_id, corr=metadata)
    arrays["header"] = np.array(json.dumps(header, default=_json_value, allow_nan=False))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
            tmp = Path(f.name)
            np.savez_compressed(f, **arrays)
            f.flush()
            os.fsync(f.fileno())
        try:
            os.link(tmp, path)
        except FileExistsError:
            if hr.file_digest(tmp) != hr.file_digest(path):
                raise ValueError("existing GPU shard has different raw data: " + str(path))
    finally:
        if tmp:
            tmp.unlink(missing_ok=True)


def load_raw(path, sampling_id, plan_id, chains, sweeps):
    with np.load(path, allow_pickle=False) as archive:
        header = json.loads(str(archive["header"].item()))
        corr = header["corr"]
        if (header["schema"] != 1 or header["sampling"] != sampling_id
                or corr["operator_plan_fingerprint"] != plan_id):
            raise ValueError("raw GPU shard provenance mismatch")
        data = {key: archive[key] for key in SAMPLES + CHAINS}
        for key in SAMPLES:
            if data[key].shape[:2] != (sweeps, chains):
                raise ValueError("invalid raw GPU sweep/chain axes: " + key)
        for key in CHAINS:
            if data[key].shape != (chains,):
                raise ValueError("invalid raw GPU chain axis: " + key)
        mant, exp = archive["mantissa"], archive["exponent"]
        if (exp.dtype != np.int64 or exp.shape != (chains,) or mant.shape != (chains,)
                or not np.all(((mant >= .5) & (mant < 1)) | ((mant == 0) & (exp == 0)))):
            raise ValueError("invalid raw GPU chain weights")
        corr["step_map"] = {int(k): v for k, v in corr["step_map"].items()}
        corr["chain_weights_xf"] = mant, exp
        for group in MEANS:
            corr[group] = {k[len(group)+1:]: archive[k] for k in archive.files
                           if k.startswith(group + "/")}
            if any(v.shape[0] != chains for v in corr[group].values()):
                raise ValueError("invalid correlator chain axis: " + group)
    return data, corr


def pool(shards, cfg, specs):
    """Concatenate original chains, then perform the common weighted jackknife once."""
    data = {key: np.concatenate([row[0][key] for row in shards], axis=1)
            for key in SAMPLES}
    for key in CHAINS:
        data[key] = np.concatenate([row[0][key] for row in shards])
    base = shards[0][1]
    metadata = {k: v for k, v in base.items() if k not in (*MEANS, "chain_weights_xf")}
    for _, corr in shards[1:]:
        if metadata != {k: v for k, v in corr.items() if k not in (*MEANS, "chain_weights_xf")}:
            raise ValueError("GPU shard correlator geometry or operator metadata mismatch")
        if any(corr[group].keys() != base[group].keys() for group in MEANS):
            raise ValueError("GPU shard correlator channel mismatch")
    pooled = dict(metadata)
    for group in MEANS:
        pooled[group] = {name: np.concatenate([corr[group][name] for _, corr in shards])
                         for name in base[group]}
    mant, exp = (np.concatenate([corr["chain_weights_xf"][i] for _, corr in shards])
                 for i in range(2))
    pooled["chain_weights_xf"] = mant, exp
    with np.errstate(under="ignore", over="ignore"):
        pooled["chain_weights"] = np.ldexp(mant, exp)
    result = {key: cfg[key] for key in ("n", "g", "theta", "slices", "dt", "warmup",
              "sweeps", "chains", "seed", "method", "step", "bridge_weight", "bridge_theta0",
              "anchor_grid_step", "min_buffer", "n_anchors", "backend", "operator_plan_fingerprint")}
    weights = data["weights"]
    result.update(_measurement_summary(data["samples"], weights=weights))
    if cfg["angular"]:
        result.update(summarize_angular(data["angular_samples"], weights=weights))
    if cfg["multipoles"]:
        result["multipoles"] = summarize_multipoles(data["multipole_samples"], weights=weights)
    result["correlators"] = summarize_plan_correlators(
        pooled, specs, deterministic_weights=cfg["bridge_weight"] == 0)
    acceptance = data["accepts"] / (cfg["sweeps"] * cfg["slices"])
    result.update(acceptance=float(acceptance.mean()), acceptance_by_chain=acceptance.tolist(),
                  tuned_step=float(data["tuned_step_by_chain"].mean()),
                  tuned_step_by_chain=data["tuned_step_by_chain"].tolist())
    return result


def shard_path(cfg, out, index, count):
    return Path(out) / "shards" / f'{cfg["task_id"]}_s{index}of{count}.json'


def archive_path(path, sampling_id):
    return path.with_name(f"{path.stem}.{sampling_id}.npz")


def publish_result(dest, result):
    """Publish once even if two coordinators race the initial existence check."""
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="\n",
                                         dir=dest.parent, delete=False) as f:
            tmp = Path(f.name)
            json.dump(result, f, indent=2, ensure_ascii=False, allow_nan=False)
            f.write("\n")
            f.flush()
            os.fsync(f.fileno())
        try:
            os.link(tmp, dest)
        except FileExistsError:
            provenance = result["provenance"]
            return hr.load_validated(dest, provenance["fingerprint"], provenance["sampling"])
        return result
    finally:
        if tmp:
            tmp.unlink(missing_ok=True)


def merge_task(cfg, specs, payload, out, count):
    expected = hr.fingerprint(cfg, payload)
    sampling = hr.sampling_plan(cfg, "merged", count)
    dest = Path(out) / (cfg["task_id"] + ".json")
    if dest.exists():
        return hr.load_validated(dest, expected, sampling)
    sources, raw = [], []
    for index in range(count):
        path = shard_path(cfg, out, index, count)
        sampled = hr.sampling_plan(cfg, "shard", count, index)
        prov = hr.load_validated(path, expected, sampled)["provenance"]
        archive = archive_path(path, prov["sampling_fingerprint"])
        digest = hr.file_digest(archive)
        if digest != prov.get("raw_sha256"):
            raise ValueError("GPU raw shard digest mismatch: " + str(archive))
        raw.append(load_raw(archive, prov["sampling_fingerprint"],
                            cfg["operator_plan_fingerprint"], sampled["chains"][0], cfg["sweeps"]))
        sources.append(dict(path=str(archive), sha256=digest, index=index, seed=sampled["seeds"][0],
                            chains=sampled["chains"][0], sampling_fingerprint=prov["sampling_fingerprint"]))
    result = pool(raw, cfg, specs)
    result.update(status="completed", task_id=cfg["task_id"], provenance=dict(
        fingerprint=expected, task=cfg, operators=payload, engine="cuda_gpu", schema=1,
        operator_plan_fingerprint=cfg["operator_plan_fingerprint"], sampling=sampling,
        sampling_fingerprint=hr.sampling_fingerprint(cfg, payload, sampling),
        raw_shards=sources, raw_shards_fingerprint=hr.fingerprint(sources, [])))
    return publish_result(dest, result)
