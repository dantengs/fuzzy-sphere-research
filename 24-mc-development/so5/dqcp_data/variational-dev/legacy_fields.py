"""Audit all six historical guarded chains, without propagation or resampling.

Run python -m validation.legacy_fields /path/to/releasecheck. Each JSON line
describes one verified batch. Old traces pin the joint RNG state after every
sweep but only the final and two extremal fields per chain. Reconstructed
measurement digests are new diagnostics, not independent evidence.
"""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path

import numpy as np


# Pinned in (timing.json, execution.json) order. These manifests bind the
# checkpoint, trace and extra arrays from the original Stage-1 g=1 driver.
MANIFESTS = {
    "N8_r0": ("407f83b61e94d1691faca9b89fedbee51d57c2bf5a642fe7c048b8122f01fd90",
              "f904ba8578dbaae41ab143504e331820c42e26241921a65a373f4c79f9e4e472"),
    "N8_r1": ("0616c897c1acd86511082056b2ec399c105d0c434c796821b29145beb40da57d",
              "dbe244d9806eb5ec8b7d41bd3d301970ce424acfda6376e0ae03d5822002be0f"),
    "N12_r0": ("1e14f43985cc804c3f90c0164dd68a7ee7e56eebb30b355632380b6760d9d9cb",
               "b36eb4babfcc14c0364558ebc038ddad90d32a8c8a49d8bc1eb71d186a6e258a"),
    "N12_r1": ("be7888c4914e9d2d8cd15dc7a007614efed6f015f1679fb89b2003060321ef2d",
               "68f2f2c7f23dc47d5eb2e84d139484c28c420c1e205560f5908df9a13a0b2a1b"),
}


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def exact(key, a, b):
    if a.shape != b.shape or a.dtype != b.dtype or a.tobytes() != b.tobytes():
        raise ValueError(f"{key} differs from the archive")


def generator(info, cid):
    key = f"dqcp-v2-pcn-v1\0{info['seed']}\0{info['task_id']}\0{cid}".encode()
    seed = np.frombuffer(sha256(key).digest(), "<u4").tolist()
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed)))


def replay(info, c, t, e):
    n, length = info["n"], info["slices"]
    width = 2*n*(2*n-1)*4
    streams = [generator(info, cid) for cid in info["chain_ids"]]
    count = len(streams)
    x = np.stack([rng.standard_normal((length, width)) for rng in streams])
    noise = np.empty_like(x[0])
    inv = 1./np.sqrt(float(length))
    mask = np.unpackbits(t["accepted_bits"], axis=-1, count=length).astype(bool)
    jumps, steps, collective = e["collective_accept"], e["slice_steps"], t["collective_step"]
    states = e["rng_sha256"]
    step, jump = np.full(count, .30), np.full(count, .25)
    anchors = {}
    for tag in ("worst_max_condition", "worst_max_cut_logdet_spread"):
        for j, sweep in enumerate(c[tag+"_sweeps"]):
            anchors.setdefault(sweep+info["warmup"], []).append((tag, j))
    hashes = [sha256() for _ in streams]
    for i in range(info["total_sweeps"]):
        for j, rng in enumerate(streams):
            for row in noise:
                rng.standard_normal(out=row)
                rng.random()
            s = step[j]
            proposal = np.sqrt(1.-s*s)*x[j] + s*noise
            np.copyto(x[j], proposal, where=mask[i,j,:,None])
            eta = rng.standard_normal(width)
            rng.random()
            if jumps[i,j]:
                z = np.sum(x[j], axis=0)*inv
                u = jump[j]
                x[j] += ((np.sqrt(1.-u*u)*z + u*eta)-z)*inv
        payload = json.dumps([r.bit_generator.state for r in streams], sort_keys=True).encode()
        if sha256(payload).digest() != states[i].tobytes():
            raise ValueError(f"joint RNG state changed at sweep {i+1}")
        # Both histories are post-adaptation. Independently reconstruct each
        # gain update before using the step sizes for the next proposal.
        if i < info["warmup"]:
            gain = (i+10)**(-.6)
            logits = np.log(step/(1-step)) + gain*(mask[i].mean(axis=1)-.45)
            step = 1/(1+np.exp(-logits))
            logits = np.log(jump/(1-jump)) + gain*(jumps[i].astype(float)-.40)
            jump = np.clip(1/(1+np.exp(-logits)), .03, .92)
        exact(f"local step {i+1}", step, steps[i])
        exact(f"collective step {i+1}", jump, collective[i])
        if i >= info["warmup"] and (i+1-info["warmup"]) % info["measure_every"] == 0:
            for j, h in enumerate(hashes):
                h.update(x[j])
            for tag, j in anchors.pop(i+1, []):
                exact(tag, x[j], c[tag+"_fields"][j])
    if anchors:
        raise ValueError("missing archived field anchors")
    exact("final step", step, c["final_step"])
    exact("final field", x, c["final_fields"])
    return [dict(chain_id=cid, final_sha256=sha256(x[j]).hexdigest(),
                 reconstructed_measurements_sha256=hashes[j].hexdigest(),
                 local_accepted=int(mask[:,j].sum()), collective_accepted=int(jumps[:,j].sum()))
            for j,cid in enumerate(info["chain_ids"])]


def blocks(info, c, t, e):
    every, start, size = info["measure_every"], info["warmup"], info["block_length"]
    count = len(info["chain_ids"])
    mask = np.unpackbits(t["accepted_bits"], axis=-1, count=info["slices"])
    rates = mask[start:].mean(axis=-1).reshape(-1,every,count).mean(axis=1)
    exact("interval acceptance", rates.T, c["series_accept"])
    weight = e["reweight"][start+every-1::every]
    exact("measurement weight", weight.T, c["series_weight"])
    if not (np.isfinite(weight).all() and (weight > 0).all()):
        raise ValueError("invalid bridge weights")

    # The old checkpoint wrote the same singlet means to both one-point
    # slots. S_L and spin one-point functions have no per-sample trace.
    arrays = dict(weight_numerator=np.ones_like(weight),
                  channel_energy=c["series_energy"].T, channel_m2=c["series_m2"].T,
                  one_numerator=t["singlet_one_point"], two_numerator=t["singlet_two_point"])
    arrays["late_one_numerator"] = arrays["one_numerator"]
    errors = {}
    for key in t.files:
        if key.startswith("pair_"):
            x = t[key]
            m = e["M_"+key[5:]].mean(axis=-1)
            scaled = abs(x-m)/np.maximum(1., np.maximum(abs(x),abs(m)))
            if not (scaled <= 1e-9).all():
                raise ValueError(f"inconsistent multiplet {key}")
            errors[key] = float(scaled.max())
            arrays["channel_"+key[5:]] = x
    for k in range(3):
        prefix = f"B{k+1}_"
        if not np.all(c[prefix+"count"] == size):
            raise ValueError("wrong measurement count")
        for name, x in arrays.items():
            total = np.zeros_like(x[0])
            for i in range(k*size, (k+1)*size):
                total += weight[i].reshape((count,)+(1,)*(total.ndim-1))*x[i]
            exact(prefix+name, total, c[prefix+name])
    return dict(sums_per_block=sorted(arrays), max_scaled_multiplet_error=errors)


def audit(root, name):
    folder = root/name/"guarded"
    paths = (folder/"timing.json", folder/"execution.json")
    if tuple(map(digest,paths)) != MANIFESTS[name]:
        raise ValueError("wrong legacy release metadata")
    info, execution = (json.loads(p.read_bytes()) for p in paths)
    for key in ("checkpoint", "trace", "extra"):
        source = execution if key == "extra" else info
        if digest(folder/(key+".npz")) != source[key+"_sha256"]:
            raise ValueError(f"damaged legacy {key}")
    with np.load(folder/"checkpoint.npz", allow_pickle=False) as c, \
            np.load(folder/"trace.npz", allow_pickle=False) as t, \
            np.load(folder/"extra.npz", allow_pickle=False) as e:
        if c["chain_ids"].tolist() != info["chain_ids"]:
            raise ValueError("chain IDs or order changed")
        checks = blocks(info,c,t,e)
        chains = replay(info,c,t,e)
    return dict(batch=name, manifests=MANIFESTS[name], original_job=info["job"],
                job=os.getenv("SLURM_JOB_ID"), script=digest(Path(__file__)),
                numpy=np.__version__, sweeps=info["total_sweeps"],
                measurements=info["measurements"], chains=chains, **checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("releasecheck", type=Path)
    args = parser.parse_args()
    for batch in MANIFESTS:
        print(json.dumps(audit(args.releasecheck,batch), allow_nan=False), flush=True)
