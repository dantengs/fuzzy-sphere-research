"""Extract fixed fields for the N=8 collective bridge regression.

python -m tests.replay RUN OLD_GUARDED OUT

The reference masks and step sizes determine the path. This is a deterministic
reconstruction, without a Metropolis decision or propagation of unselected paths.
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np

from frontend import archive
from frontend.rng import words
from reference.dqcp_v2 import propagator, sampler
from reference.dqcp_v2.native import transport
from reference.dqcp_v2.native.runtime import get_library
from .legacy import discrepancy, inputs


def reconstruct(cfg, static, new, trace, extra, checkpoint):
    n, length = cfg["n"], cfg["slices"]
    width = 2 * n * (2*n-1) * 4  # both visits and all channels at g = 1
    if checkpoint["chain_ids"].tolist() != [0, 1] or cfg["chain_id"] != 0:
        raise ValueError("expected N8_r0 chain 0")
    mask = np.unpackbits(trace["accepted_bits"][:, 0], axis=-1, count=length)
    jumped = extra["collective_accept"][:, 0]
    step, collective = extra["slice_steps"][:, 0], trace["collective_step"][:, 0]
    for key, original in (("accepted", mask), ("collective_accept", jumped),
                          ("slice_steps", step), ("collective_step", collective)):
        if not np.array_equal(new[key], original):
            raise ValueError(f"trajectory changed at {key}")
    target, weight = trace["target"][:, 0], extra["reweight"][:, 0]
    different = (new["target"] != target) | (new["reweight"] != weight)
    select = different & jumped
    sweeps = np.flatnonzero(select).astype("<i4")
    if not len(sweeps):
        raise ValueError("no differing accepted collective proposals to replay")
    fields = np.empty((len(sweeps), length, width), dtype="<f8")
    rng = sampler.chain_rng(cfg["root_seed"], cfg["task_id"], 0)
    np.testing.assert_array_equal(words(rng.bit_generator.state), static["rng_state"])
    x = rng.standard_normal((length, width))
    noise = np.empty_like(x)
    inv = 1./np.sqrt(float(length))
    # The stored steps are post-adaptation. Sweep i uses the value from i-1.
    steps = np.r_[cfg["step"], step]
    jumps = np.r_[cfg["collective_step"], collective]
    row = 0
    for i in range(len(mask)):
        for j in range(length):
            rng.standard_normal(out=noise[j])
            rng.random()
        s = steps[i]
        prop = np.sqrt(1.-s*s)*x + s*noise
        np.copyto(x, prop, where=mask[i, :, None].astype(bool))
        eta = rng.standard_normal(width)
        rng.random()
        if jumped[i]:
            c = jumps[i]
            z = np.sum(x, axis=0)*inv
            new_z = np.sqrt(1.-c*c)*z + c*eta
            x += (new_z-z)*inv
        if not np.array_equal(words(rng.bit_generator.state), new["rng_words"][i]):
            raise ValueError(f"PCG64 mismatch at sweep {i}")
        if select[i]:
            fields[row] = x
            row += 1
    for tag, final in (("legacy", checkpoint["final_fields"][0]), ("new", new["fields"])):
        if final.shape != x.shape or final.dtype != x.dtype or final.tobytes() != x.tobytes():
            raise ValueError(f"{tag} final field does not match reconstructed bytes")
    return dict(sweeps=sweeps, fields=fields, target=target[sweeps], weight=weight[sweeps])


def evaluate(cfg, static, fields):
    """Evaluate only the selected post-collective configurations with v2."""
    n = cfg["n"]
    p = propagator.QuadratureStrang2(n, cfg["g"], cfg["dt"], backend="cpp")
    bridges = sampler.unitary_bridges(n, cfg["bridge_theta0"], geometry=cfg["bridge_geometry"])
    for key, value in (("u_hat", p.u_hat), ("rho", p.rho), ("bridges", bridges)):
        np.testing.assert_array_equal(value, static[key], err_msg=key)
    # Keep the legacy two-column reduction layout. The second column repeats
    # the very same path. No proposal or state from chain 1 is needed.
    trial = np.broadcast_to(sampler.trial_frames(n)[0], (2, 2*n, n)).copy()
    logs = np.empty((len(fields), 3), dtype="<f8")
    target = np.empty(len(fields), dtype="<f8")
    weight = np.empty_like(target)
    for i, x in enumerate(fields):
        layers = np.repeat(p.layer(x)[:, None], 2, axis=1)
        b = sampler.bridge_log_weights(layers, trial, bridge_weight=cfg["bridge_weight"],
                theta0=cfg["bridge_theta0"], geometry=cfg["bridge_geometry"],
                max_condition=cfg["max_condition"], bridge_qr="shared", _history=transport.history)
        logs[i] = b["log_components"][:, 0]  # before adding log(bridge_weight/2)
        target[i] = b["log_target"][0]
        weight[i] = b["reweight"][0]
    return logs, dict(target=target, weight=weight), archive.digest(p.native_library)


def extract(run, old, out):
    payload, report = out/"replay.bin", out/"replay.json"
    if payload.exists() or report.exists():
        raise FileExistsError("replay output already exists")
    info, execution, hashes, receipt, new = inputs(run, old)
    cfg = json.loads((run/"input.json").read_text())["config"]
    static = archive.read(run/"input.bin")
    if execution["events"]["reference_replays"] or info["midpoint_fallback_calls"]:
        raise ValueError("the archived path contains a different bridge QR order")
    with np.load(old/"trace.npz", allow_pickle=False) as t, \
            np.load(old/"extra.npz", allow_pickle=False) as e, \
            np.load(old/"checkpoint.npz", allow_pickle=False) as c:
        data = reconstruct(cfg, static, new, t, e, c)
    data["log_components"], recovered, layer_hash = evaluate(cfg, static, data["fields"])
    idx = data["sweeps"]
    checks = {k: discrepancy(k, recovered[k], data[k]) for k in recovered}
    comparison = {k: discrepancy(k, new[src][idx], data[k])
                  for k, src in (("target", "target"), ("weight", "reweight"))}
    if static.keys() & data.keys():
        raise ValueError("replay keys overlap the immutable input")
    # Store the historical targets verbatim, never substitute the recomputation.
    archive.atomic(payload, archive.pack({**static, **data}))
    passed = all(row["exact"] for row in checks.values())
    meta = dict(kind="reconstructed-collective-fields/1", passed=passed, config=cfg,
                selected=len(idx), sweeps=idx.tolist(), sweep_origin=0,
                legacy_job=info["job"], legacy_sha256=hashes, source=receipt,
                exact_rng_sweeps=info["total_sweeps"], final_fields_bitwise=True,
                old_recomputed=checks, new_vs_old=comparison, log_components="bare,U1,U2 before delta",
                sha256=archive.digest(payload), job=os.getenv("SLURM_JOB_ID"), numpy=np.__version__,
                replay_source_sha256=archive.digest(__file__), layer_sha256=layer_hash,
                compute_sha256=get_library().sha256)
    archive.write_json(report, meta)
    print(json.dumps(meta, sort_keys=True), flush=True)
    return passed


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("run", "old", "out"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    raise SystemExit(0 if extract(**vars(args)) else 1)
