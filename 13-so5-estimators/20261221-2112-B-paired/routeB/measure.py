"""Reconstruct one registered field per chain, with no measurement traces as inputs."""
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import time

import numpy as np
from frontend import archive
from probe import evaluate, sums
from geometry import weights
from validation import path

ROOT = Path.cwd()
HERE = ROOT / "routeB"
PLAN = json.loads((HERE / "plan.json").read_text())
CHECK = PLAN["checks"]
PARENT = json.loads((ROOT / "p03/plan.json").read_text())
REGISTERED = json.loads((ROOT / "pq01/inputs.json").read_text())
HISTORY = {"accepted", "collective_accept", "slice_steps", "collective_step", "rng_words", "field_sha256"}


def require(ok, why):
    if not ok:
        raise RuntimeError(why)


def geometry(i):
    c = dict(PARENT["mc"], chain_id=i, trace=2 if i in PARENT["trace2_chains"] else 1)
    require(c == REGISTERED[str(i)]["cfg"], "unregistered config")
    require((c["n"], c["g"], c["slices"], c["dt"], c["bridge_weight"], c["bridge_theta0"],
             c["bridge_geometry"]) == (5, 1, 200, .04, .25, .9, "orbital_rotating"), "geometry")
    require(c["pairs"] == [[100-j, 100+j] for j in range(12)] and c["relatives"] == [0,2,4], "insertions")
    require(c["warmup"] == 1024 and c["measure_every"] == 2 and c["block_length"] == 96, "sweeps")
    return c


def read_masks(file):
    # Do not deserialize any stored estimator. Trace segments are never opened.
    data = {}
    with file.open("rb") as f:
        require(f.readline() == archive.MAGIC, "state format")
        for line in iter(f.readline, b"END\n"):
            key, tag, rank, *dims = line.decode("ascii").split()
            shape = tuple(map(int, dims))
            require(tag in archive.TYPES and len(shape) == int(rank) and min(shape) > 0, "state descriptor")
            dt = np.dtype("<" + tag)
            n = int(np.prod(shape))
            if key in HISTORY:
                require(key not in data, "duplicate state key")
                data[key] = np.fromfile(f, dtype=dt, count=n).reshape(shape)
            else:
                f.seek(n * dt.itemsize, 1)
        require(set(data) == HISTORY and not f.read(1), "missing trajectory fields")
    return data


def field(i, dest):
    cfg = geometry(i)
    folder = ROOT / "pq01/chains" / str(i)
    reg = REGISTERED[str(i)]
    require(archive.digest(folder/"input.bin") == reg["input_sha256"], "input hash")
    require(json.loads((folder/"input.json").read_text())["config"] == cfg, "input metadata")
    cp = folder / "checkpoints"
    number = (cp / "latest").read_text().strip()
    require(number.isdigit(), "checkpoint pointer")
    cp = cp / number
    require(archive.digest(cp/"manifest.json") == (cp/"COMPLETE").read_text().strip(), "manifest")
    receipt = json.loads((cp/"manifest.json").read_text())
    require(receipt["input_sha256"] == reg["input_sha256"] and receipt["run_id"] == reg["run_id"]
            and receipt["measurements"] == 288 and receipt["sweep"] == 1600
            and receipt["mode"] == "full/-1/-1" and receipt["generation"] == int(number), "source")
    require(archive.digest(cp/"state.bin") == receipt["sha256"], "checkpoint hash")
    hist = read_masks(cp/"state.bin")
    t = PLAN["measurement_zero_based"]
    with tempfile.TemporaryDirectory(dir=dest) as d:
        h = Path(d)/"history"
        archive.atomic(h, archive.pack(dict(hist, indices=np.array([t], "<i4"))))
        buf = subprocess.check_output([ROOT/"audit_fields", folder/"input.bin", h, "--stdout", "-"])
    sha = hashlib.sha256(buf)
    require(sha.digest() == hist["field_sha256"][t].tobytes(), "field digest")
    return folder, np.frombuffer(buf, "<f8").reshape(1, 200, 360), sha.hexdigest(), receipt["sha256"]


def cpu():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime + r.ru_stime


def scaled(x, y):
    return float(np.max(abs(x-y) / np.maximum(1., np.maximum(abs(x), abs(y)))))


def view(raw):
    s = raw["singlet_one"][0]
    return dict(one=s[:,11::-1], late=s[:,11:], two=raw["singlet_two"][0],
                j=raw["spin"][0,:,:,3], energy=raw["energy"][0])


def reduce_orientations(raw):
    target, log0 = raw["target"][0], raw["log0"][0]
    q = np.exp(target - np.logaddexp.reduce(target))
    r = np.exp(log0 - target)
    require(np.all((r > 0) & (r <= 1+1e-12)) and abs(q.sum()-1) < 1e-11, "weight normalization")
    p = np.exp(log0 - np.logaddexp.reduce(target))
    require(abs(p.sum()-q@r) < 1e-11 and 0 < p.sum() <= 1+1e-12, "conditional denominator")
    out = {"den": p.sum()}
    # Use probabilities over W for the conditional expectation of r X,
    # and cross-check against physical normalization times the conditional weight.
    ref = sums(raw)
    ref = view({k:v[:,None] for k,v in ref.items()})
    err = 0.
    for k, a in view(raw).items():
        out[k] = np.tensordot(q*r, a, axes=1)
        err = max(err, scaled(out[k], out["den"] * ref[k][0]))
    require(err < CHECK["conditional_error"], "conditional identity")
    return out, err


def measure(i, dest, blas):
    start = time.perf_counter()
    folder, x, sha, state_hash = field(i, dest)
    reg = REGISTERED[str(i)]
    meta = dict(chain=i, record=PLAN["measurement_zero_based"], field=sha, checkpoint=state_hash,
                run_id=reg["run_id"], job=os.environ["SLURM_JOB_ID"], host=os.uname().nodename,
                replay_wall_s=time.perf_counter()-start)
    def run(label, source, shifts, stride):
        before = cpu()
        vals, dt = evaluate(ROOT/"orbit1", folder, blas, source, shifts, stride)
        meta[label+"_cpu_s"] = cpu() - before
        meta[label+"_wall_s"] = dt
        return vals
    # Alternate ordering to avoid assigning the first loader cost to one method.
    if i % 2 == 0:
        point = run("point", x, 1, 1)
    orbit = run("orbit", x, 200, 6)
    if i % 2:
        point = run("point", x, 1, 1)
    errors = dict(point=max(scaled(orbit[k][:,:1], point[k]) for k in ("singlet_one","singlet_two","spin","energy")),
                  point_logs=max(float(np.max(abs(orbit[k][:,:1]-point[k]))) for k in ("log0","target")))
    if i <= PLAN["pilot_ids"][1]:
        alt = run("unblocked", np.roll(x,-17,axis=1), 200, 1)
        errors["stride6"] = max(scaled(orbit[k], np.roll(alt[k],17,axis=1))
                                for k in ("singlet_one","singlet_two","spin","energy"))
        total, phys = weights(path.layers(5, 1., .04, x[0]))
        errors["qr_logs"] = max(float(np.max(abs(orbit[k][0]-v))) for k,v in zip(("target","log0"),(total,phys)))
        errors["stride_logs"] = max(float(np.max(abs(orbit[k]-np.roll(alt[k],17,axis=1)))) for k in ("target","log0"))
    for name, e in errors.items():
        require(e < CHECK["log_weight_abs" if name.endswith("logs") else "scaled_error"], name)
    bundle = {}
    for key, raw in (("point",point),("orbit",orbit)):
        values, err = reduce_orientations(raw)
        errors[key+"_normalization"] = err
        bundle.update({key+"_"+k:v for k,v in values.items()})
    # Per-shift measurements are retained for the independent audit, never resampled as independent.
    bundle.update({"shift_"+k:v for k,v in view(orbit).items()})
    bundle.update(logW=orbit["target"][0], log0=orbit["log0"][0])
    meta.update(errors=errors, promoted=int(np.sum(orbit["dd"])), highest_condition=float(orbit["condition"].max()),
                worker_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                child_rss_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
                elapsed_s=time.perf_counter()-start)
    with (dest/f"c{i:02d}.npz").open("xb") as f:
        np.savez(f, **bundle)
    with (dest/f"c{i:02d}.json").open("x") as f:
        json.dump(meta, f, allow_nan=False)


if __name__ == "__main__":
    require(archive.digest(ROOT/"p03/plan.json") == PLAN["parent_plan_sha256"] and
            archive.digest(ROOT/"pq01/inputs.json") == PLAN["inputs_sha256"], "registration")
    require(len(REGISTERED) == 64, "chain count")
    i = int(sys.argv[1])
    require(0 <= i < 64, "chain id")
    measure(i, Path(sys.argv[2]), sys.argv[3])
