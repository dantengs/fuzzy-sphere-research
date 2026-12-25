"""Read-only response at archived open points. Never launch a sweep or restart."""
import hashlib
import json
import os
from pathlib import Path
import resource
import shutil
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

from fsdmrg import ab, checkpoint, ed, model, verify_state
from fsdmrg.targets import TARGETS_AB

BASE = Path(__file__).resolve().parent.parent
PAIR = BASE/"perf04-01"
AB = BASE/"n10-jt-01"
G = {6: .957361, 10: .9437}
KEYS = ("pair", "current", "stress")


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def spin_mean(sites, coupling, penalty=0., *, grow=None):
    """Contract the two roots on the existing Spin(5) frames with no truncation."""
    from spin_dmrg import channels, environment as env, fastenv
    n = len(sites)
    h = channels.Model(n, coupling, penalty)
    grow = fastenv.grow if grow is None else grow
    block = env.Block()
    for i, site in enumerate(sites):
        widths = {q: mat.shape[1] for (_, _, q, _), mat in site.items()}
        paths, dims = env.layout(block.dims, i, n, widths)
        frames = {q: np.zeros((dims[q], width)) for q, width in widths.items()}
        for (p, occ, q, part), mat in site.items():
            rows = paths[q][p, occ, part]
            require(mat.shape == frames[q][rows].shape, "incompatible frame")
            frames[q][rows] = mat
        block = grow(block, h, i, False, paths, dims, frames=frames)
    q = (2*n, 0, 0, 0)
    idx = env.slots(block.names[0,0], q[1:3], q[1:3])
    z = block.mat[q,q]
    overlap, ham = z[idx[channels.I,0]], z[idx[channels.H,0]]
    require(np.max(abs(overlap-np.eye(2))) < 1e-9 and np.max(abs(ham-ham.T)) < 1e-9,
            "non-orthogonal or non-Hermitian physical contraction")
    return np.diag(ham)/np.diag(overlap) + h.shift


def spin_pair(n, generation, temp):
    from spin_dmrg import checkpoint as cp, sweep, verify
    job = 44154 if n == 6 else 44155
    log = PAIR/f"job-{job}.out"
    lines = log.read_text().splitlines()

    def record(key):
        line, = [x for x in lines if x.startswith(key+" ")]
        return json.loads(line[len(key)+1:])

    spec = record("trial")
    cfg = spec["config"]
    require(cfg["N"] == n and cfg["g"] == G[n] and spec["job"] == str(job)
            and spec["mode"] == "cold" and spec["initial_generation"] == 0
            and cfg["source"] == digest(BASE/"p0-dev/a11/v0.4.0/inputs.sha256")
            and record("replay_passed") == {"N": n, "mode": "cold"}, "wrong cold job")
    root = PAIR/"v4"/f"run-{job}"
    hist, (rev, frames, x) = cp.restore(root, spec, generation)
    require(len(hist) == generation, "wrong generation")
    sites = sweep.end_sites(n, frames, x, not rev)
    start = perf_counter()
    energy = spin_mean(sites, G[n])
    action_s = perf_counter()-start
    start = perf_counter()
    density = spin_mean(sites, 0.)
    slope = (energy-density)/G[n]
    response_s = perf_counter()-start
    # The a11 snapshot predates the pure angular operator. Extract the same
    # penalty on fixed frames using two existing density-operator contractions.
    penalty = spin_mean(sites, 0., cfg["penalty"])-density
    old = np.array(hist[-1]["aux"])-penalty
    reference = "saved auxiliary energy minus (Hd+8L2) plus Hd"
    if generation == (8 if n == 6 else 6):
        rows = record("physics")["checks"]
        require(np.max(abs(energy-np.array([row["energy"] for row in rows]))) < 1e-8
                and np.max(abs(penalty-cfg["penalty"]*np.array([row["L2"] for row in rows]))) < 1e-8,
                "archived energy or angular penalty mismatch")
    check = None
    if n == 6:
        states = verify.paths(sites)
        d = ab.make_driver(n, 0, 0, 0, scratch=temp, n_threads=2)
        op = verify.audit._raw_mpo(d, "P", lambda: model.pair_interaction(n))
        u, v = verify.audit._columns(states, (2*n,0,0,0), op, skip_wide=True)
        check = -np.diag(u.T @ v)/np.diag(u.T @ u)
    return dict(job=str(job), fingerprint=digest(root/f"generation_{generation:08d}"/"manifest.json"),
                energy=energy, old=old, reference=reference, slope=slope, check=check,
                angular=penalty/cfg["penalty"],
                action_s=action_s, response_s=response_s)


def ab_single(n, name, generation, temp, *, archive=AB, coupling=None, manifest=None):
    g = G[n] if coupling is None else coupling
    source = archive/"inputs.sha256" if manifest is None else manifest
    root = archive/f"N{n}-{name}"
    data = json.loads((root/"result.json").read_text())
    ident = data["identity"]
    cfg, spec = ident["config"], TARGETS_AB[name]
    sector = [spec[k] for k in ("twos_a", "twos_b", "two_lz")]
    require(ident == json.loads((root/"checked.json").read_text())["identity"]
            and ident["target"] == name and ident["sector"] == sector and ident["run"] == "open_jt"
            and ident["source"] == digest(source) and cfg["N"] == n and cfg["g"] == g
            and cfg["threads"] == int(os.environ["SLURM_CPUS_PER_TASK"]), "wrong AB job")
    src = root/"checkpoints"/f"generation_{generation:08d}"
    shadow = Path(temp)/"snapshot"
    shutil.copytree(src, shadow/src.name)
    work = Path(temp)/"scratch"
    work.mkdir()
    d = ab.make_driver(n, *sector, scratch=str(work), n_threads=cfg["threads"],
                       n_mkl_threads=1, stack_mem=cfg["stack_gib"] << 30)
    ket, progress = checkpoint.restore(d, shadow, ident, 1)
    require(progress["records"] == data["records"][:generation], "prefix mismatch")
    row = progress["records"][-1]
    state, _ = d.adjust_mps(ket, dot=1)
    norm = float(d.expectation(state, d.get_identity_mpo(), state))
    require(abs(norm-1.) < 1e-9, "AB norm error")

    def measure(operator, label):
        op = ab.build_mpo(d, operator, name=label)
        return float(d.expectation(state, op, state))/norm

    start = perf_counter()
    energy = measure(model.hamiltonian(n, g), "H")
    action_s = perf_counter()-start
    start = perf_counter()
    slope = -measure(model.pair_interaction(n), "P")
    response_s = perf_counter()-start
    check = None
    if n == 6:
        a, b, lz = sector
        basis = ed.sector_states(n, (2*n, lz, a, b))
        vec = verify_state._expand(d, state, "FC", basis, (2*n, *sector))
        p = ed.matrix(model.pair_interaction(n), basis)
        check = [-float(vec @ (p @ vec))/float(vec @ vec)]
    return dict(job=row["job"], M=row["M"], fingerprint=digest(src/"manifest.json"),
                energy=[energy], old=row["energies"], reference="physical energy in saved records",
                slope=[slope], check=check, action_s=action_s, response_s=response_s)


def main(n, task):
    name = KEYS[task % 3]
    sizes = {6: ((8,3,3),), 10: ((6,5,5),(4,3,3))}
    gen = sizes[n][task//3][task%3]
    if n == 10:
        for i in range(3):
            test = json.loads(Path(f"response-6-{i}.json").read_text())
            require(test["N"] == 6 and test["name"] == KEYS[i] and test["check"] is not None
                    and test["check_error"] < 1e-8 and test["energy_error"] < 1e-8
                    and test["source"] == digest(Path("observe.sha256")), "small test missing")
    t0 = perf_counter()
    with TemporaryDirectory(prefix="dqcp-response-") as temp:
        result = spin_pair(n, gen, temp) if name == "pair" else ab_single(n, name, gen, temp)
    out = {k:(v.tolist() if isinstance(v, np.ndarray) else v) for k,v in result.items()}
    out.update(N=n, g=G[n], name=name, generation=gen, source=digest(Path("observe.sha256")),
               peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, total_s=perf_counter()-t0,
               energy_error=float(np.max(abs(np.subtract(out["energy"], out["old"])))),
               check_error=None if n != 6 else float(np.max(abs(np.subtract(out["check"], out["slope"])))))
    print("FIXED", json.dumps(out, allow_nan=False), flush=True)
    require(out["energy_error"] < 1e-8 and (n != 6 or out["check_error"] < 1e-8), "failed cross-check")
    with Path(f"response-{n}-{task}.json").open("x") as dst:
        json.dump(out, dst, indent=2, allow_nan=False)


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))
