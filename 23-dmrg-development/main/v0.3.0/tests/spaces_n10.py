"""Open N10-01 only. No optimizing sweeps, ED inputs, or bond expansion."""
import gzip
import json
import os
import resource
import sys
import tempfile
from importlib.metadata import version
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.linalg import svdvals

from fsdmrg import checkpoint, verify_reduced as qr
from fsdmrg.run import atomic_json, op_builders
from residual_spaces import bases, center, recut, decompose, RANK_TOLS
from schmidt_j import analyze as j_spectra

TRIAL = Path("/work/example/dqcp_dmrg/v0.3.0/N10-01")
RELEASE = "824e293ce47292420f566a3522311a208a57a60f49717eecc49bd6c12be38f14"
FREEZE = "4281b69cdb41ddfb5b6291da440f0186ef19c393b1da1687d23c57046e0c2019"
RECEIPTS = "d652a6bfc063351c915fcd1d51cc0878c4d670750dbf487bc49c633ebd98787e"
EPS = (1e-5, 1e-6, 1e-8, 1e-10, 5e-13)
ROLES = ("pair", "current", "pair_resume", "current_resume")


def inputs(role, scratch):
    if role not in ROLES or version("block2") != "0.5.4":
        raise ValueError("unexpected source or backend")
    digest = checkpoint._digest
    receipt = TRIAL/"receipts.sha256"
    if digest(receipt) != RECEIPTS or digest(TRIAL/"reveal/comparison.json") != RELEASE:
        raise ValueError("missing release")
    root = TRIAL/role
    gen = root/"checkpoints/generation_00000005"
    paths = [root/"result.json", gen/"manifest.json", gen/"COMPLETE",
             TRIAL/("verify_"+role)/"result.json"]
    hashes = {}
    for p in paths:
        rel = p.relative_to(TRIAL)
        sha = rel.parts[0]+".sha256"
        if (digest(TRIAL/sha)+"  "+sha not in receipt.read_text().splitlines()
                or digest(p)+"  "+str(rel) not in (TRIAL/sha).read_text().splitlines()):
            raise ValueError("unbound input")
        hashes[str(rel)] = digest(p)
    src = json.loads(paths[0].read_text())
    verification = json.loads(paths[-1].read_text())
    identity = {k:src[k] for k in ("version", "freeze_id", "target", "config", "sector", "seed")}
    cfg = src["config"]
    current = role.startswith("current")
    if (cfg["N"] != 10 or cfg["dims"] != [1000, 2000, 4000, 6000] or cfg["g"] != .9437
            or cfg["threshold"] != 1e-18 or cfg["penalties"] != {"C2":8., "L2":8.}
            or src["target"] != role.removesuffix("_resume") or src["resumed"] != role.endswith("_resume")
            or verification["prediction_sha256"] != digest(paths[0])
            or verification["role"] != role or src["freeze_id"] != FREEZE
            or verification["freeze_id"] != FREEZE
            or checkpoint._generations(root/"checkpoints")[0] != gen):
        raise ValueError("wrong open run")
    d, kets = checkpoint.final_states(root, identity, src["records"], scratch)
    target = (20, 2, 0, 2) if current else (20, 0, 0, 0)
    states = [qr._state(d, k, f"QR{i}", target) for i,k in enumerate(kets)]
    return d, target, states, src, verification["checks"], hashes


def summarize(spec, magnetic=False):
    weights = np.concatenate(list(spec.values()))
    p = np.sort(weights)[::-1]
    if not abs(p.sum()-1.) <= 1e-10:
        raise ValueError("unnormalized spectrum")
    per_state = np.concatenate([v if magnetic else v/((q[1]+1)*(q[2]+1))
                                for q,v in spec.items()])
    mask = weights > 0
    return dict(entropy_nats=float(-np.dot(weights[mask], np.log(per_state[mask]))),
                purity=float(np.dot(weights, per_state)),
                rank=int(np.count_nonzero(p>1e-26)), top=p[:8].tolist(),
                kept={str(e):int(np.count_nonzero(np.cumsum(p[::-1]) > e)) for e in EPS})


def save_spectrum(out, name, c, spec, summary):
    # Exclude only algebraic/numerical zeros well below every measured tail.
    compact = {q:np.array(p[p>1e-28], dtype=float) for q,p in spec.items() if np.any(p>1e-28)}
    summary.setdefault(name, {})[c] = summarize(compact, name=="J_highest")
    with gzip.open(out/f"{name}-{c}.json.gz", "xt", compresslevel=2) as f:
        json.dump([[list(q), v.tolist()] for q,v in compact.items()], f, allow_nan=False)


def measure(role, key, work, out):
    start = monotonic()
    d, target, states, src, checks, hashes = inputs(role, work/"scratch")
    nr = len(states)
    record = src["records"][-1]
    cfg = src["config"]
    if key not in ("H", "aux", "state") or (nr==1 and key=="aux"):
        raise ValueError("unexpected diagnostic")
    build = op_builders(10, cfg["g"])
    build["aux"] = lambda: build["H"]()+build["L2"]().scaled(8.)+build["C2"]().scaled(8.)
    mpo = qr._raw_mpo(d, key, build[key]) if key != "state" else None
    print("restored", role, key, flush=True)
    data, maps, mean, norms = center(states, mpo, np.array(record["coeff"]), target=target)
    if key != "state":
        for i,r in enumerate(checks):
            goal = r["energy"] + (8*(r["L2"]+r["C2"]) if key=="aux" else 0)
            if abs(mean[i]-goal)>1e-10 or (key=="H" and abs(norms[i]-r["H_residual"])>1e-10):
                raise ValueError("frozen full-state check mismatch")
    print("joined", mean.tolist(), norms.tolist(), monotonic()-start, flush=True)
    cuts = recut(data, maps)
    spaces = {}
    specs = {}
    for k, (u,s) in bases(cuts):
        c,q,side = k
        take = s > min(RANK_TOLS)
        spaces[k] = (u[:,take].copy(), s[take].copy())
        specs.setdefault((c,side), {})[q] = s[take]**2/nr
    report = dict(role=role, key=key, inputs=hashes, M=record["M"], used=record["used"],
                  job=os.environ["SLURM_JOB_ID"], host=os.environ["SLURMD_NODENAME"],
                  code=checkpoint._digest(Path("inputs.sha256")), mean=mean.tolist(),
                  residual=norms.tolist(), spectra={}, support=[])
    print("bases", monotonic()-start, flush=True)
    if key != "aux":
        for c in sorted(cuts):
            for side, label in enumerate(("left", "right")):
                name = ("mix_" if nr==2 else "J_path_")+label
                save_spectrum(out, name, c, specs[c,side], report["spectra"])
            if nr == 2:
                # Both sides are projected onto their joint populated space.
                # Compare the retained norm of each root before SVD.
                single = [{}, {}]
                for q,x in cuts[c].items():
                    u, v = (spaces[c,q,i][0] for i in (0,1))
                    if not u.size or not v.size:
                        continue
                    for i,m in enumerate(u.T @ x[:2] @ v):
                        single[i][q] = svdvals(m)**2
                for name, spec in zip(("vacuum","S"),single):
                    save_spectrum(out, name, c, spec, report["spectra"])
        if nr==1:
            for c,(left,right,highest) in j_spectra(states[0],target).items():
                delta = 0.
                for q in set(left) | set(specs[c,0]):
                    a,b = left.get(q, np.zeros(0)), specs[c,0].get(q,np.zeros(0))
                    n = max(len(a),len(b))
                    delta += np.abs(np.pad(a,(0,n-len(a)))-np.pad(b,(0,n-len(b)))).sum()
                if delta > 1e-10:
                    raise ValueError(f"J path/recoupling mismatch {c} {delta}")
                report.setdefault("J_recoupling_L1", {})[c] = float(delta)
                save_spectrum(out, "J_physical_right", c, right, report["spectra"])
                save_spectrum(out, "J_highest", c, highest, report["spectra"])
    if key != "state":
        for tol in RANK_TOLS:
            s = decompose(cuts, maps, norms, spaces, tol)
            if nr==1:
                s["worst_J"] = s.pop("worst_S")
            report["support"].append(s)
            print("projected", tol, s["state_leak"], s["closure"], monotonic()-start, flush=True)
    report["seconds"] = monotonic()-start
    report["peak_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    atomic_json(str(out/"report.json"), report)
    print("complete", role, key, report["seconds"], report["peak_kib"], flush=True)


if __name__ == "__main__":
    role, key = sys.argv[1:]
    out = Path(f"obs-{os.environ['SLURM_JOB_ID']}-{role}-{key}")
    out.mkdir()
    with tempfile.TemporaryDirectory(dir="/tmp",prefix=out.name+"-") as scratch:
        measure(role, key, Path(scratch), out)
