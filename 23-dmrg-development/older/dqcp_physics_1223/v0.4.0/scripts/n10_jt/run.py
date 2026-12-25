"""Open J/T energy run. Reuse v0.3.0 single-root sweeps for both AB sectors.

paired.solve only dispatches pair/current. Its single-root measurement does
not inspect the sector when final=False. All sector checks run separately.
"""
import hashlib
import json
import os
import resource
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

from fsdmrg import ab, checkpoint, ed, paired, verify_reduced as qr, verify_state as fock
from fsdmrg.run import atomic_json, op_builders
from fsdmrg.targets import TARGETS_AB


def require(test, what):
    if not test:
        raise ValueError(what)


def write(name, data):
    json.dumps(data, allow_nan=False)
    atomic_json(str(folder / name), data)


def solve(d, resume):
    ops = {k: builders[k]() for k in ("H", "L2", "C2")}
    if penalty:
        ops["aux"] = ops["H"] + ops["C2"].scaled(penalty)
    # Optional single-root experiment. The immutable run identity also covers restarts.
    # H, L2, C2 are still measured individually and keep the same physical meaning.
    angular = identity.get("L2_penalty", 0.)
    if angular:
        require(np.isfinite(angular) and angular > 0 and n in (6, 7), "invalid L2 trial")
        ops["aux"] = ops.get("aux", ops["H"]) + ops["L2"].scaled(angular)
    mpo, gates = {}, {}
    for k, op in ops.items():
        mpo[k], gates[k] = ab.build_mpo(d, op, name=k, return_report=True)
    aux = mpo.pop("aux", mpo["H"])
    mpo["G"] = d.get_identity_mpo()
    if resume:
        ket, progress = checkpoint.restore(d, cp, identity, 1)
        require(ket is not None, "no checkpoint")
        records = progress["records"]
    else:
        require(not cp.exists(), "refusing to overwrite checkpoints")
        ket = d.get_random_mps(tag="KET", bond_dim=cfg["dims"][0], nroots=1,
                               full_fci=cfg["full_fci"], dot=2)
        records = []
    for i, (m, noises, final) in enumerate(paired.sweep_plan(cfg)):
        if i < len(records):
            continue
        d.bw.b.Random.rand_seed(seed + 100*i + 10)
        start = time.monotonic()
        solver = paired.sweep(d, ket, aux, cfg, m, noises)
        elapsed = time.monotonic() - start
        energies = [list(row) for row in solver.energies]
        require(len(energies) == len(noises) and all(len(e) == 1 for e in energies),
                "incomplete single-root sweeps")
        rec = paired.measure(d, ket, mpo, n, g, current=True, penalties={}, final=False)
        rec.update(M=m, used=int(ket.info.get_max_bond_dimension()), noises=noises,
                   aux_sweeps=energies, discarded=list(solver.discarded_weights),
                   dmrg_s=elapsed, measure_s=time.monotonic()-start-elapsed,
                   rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   job=os.environ["SLURM_JOB_ID"], final=final)
        require(rec["gram_error"] < 1e-8, "normalization failure")
        d._dmrg = None
        del solver
        records.append(rec)
        checkpoint.save(d, ket, cp, identity, {"records": records})
        print("STAGE", name, m, rec["energies"], rec["L2"], rec["C2"], elapsed, flush=True)
    write("result.json", dict(identity=identity, records=records, gates=gates))


def small_check(d, ket, coeff, measured):
    # Compare the entire state action in the independent occupation basis.
    a, b, lz = sector
    basis = ed.sector_states(n, (2*n, lz, a, b))
    vec = fock._expand(d, ket, "FOCK", basis, target) * coeff
    vec /= np.linalg.norm(vec)
    m = {k: ed.matrix(builders[k](), basis) for k in ("H", "L2", "C2")}
    vals, ref = ed.lowest(m["H"] + penalty * m["C2"], 1)
    audit = dict(dimension=len(basis), aux_lowest=float(vals[0]),
                 abs_overlap=abs(float(ref[:, 0] @ vec)))
    for key, op in m.items():
        y = op @ vec
        mean = float(vec @ y)
        err = float(np.linalg.norm(y - mean*vec))
        ground = float(ref[:, 0] @ (op @ ref[:, 0]))
        audit[key] = dict(mean=mean, residual=err, ed=ground)
    write("small.json", audit)
    for key in m:
        r = audit[key]
        require(abs(r["mean"] - measured[key]) < 1e-8 and
                abs(r["residual"] - measured[key+"_residual"]) < 1e-8,
                "Fock/QR disagreement " + key)
        require(abs(r["ed"] - r["mean"]) < 1e-8 and r["residual"] < 1e-6,
                "small-sector eigensystem mismatch " + key)
    require(abs(measured["L2"] - expected_l2) < 1e-7 and
            abs(measured["C2"] - spec["target_C2"]) < 1e-7, "wrong small sector")


def verify(d):
    source = json.loads((folder / "result.json").read_text())
    ket, progress = checkpoint.restore(d, cp, identity, 1)
    require(source["identity"] == identity and progress["records"] == source["records"]
            and progress["records"][-1]["final"], "wrong checkpoint")
    rec = source["records"][-1]
    coeff = rec["coeff"][0][0]
    states = [qr._state(d, ket, "QR0", target)]
    measured = {}
    for key in ("H", "L2", "C2"):
        start = time.monotonic()
        op = qr._raw_mpo(d, key, builders[key])
        x, y = qr._columns(states, target, op, skip_wide=True)
        norm = float(np.linalg.norm(x) * abs(coeff))
        require(abs(norm - 1.) < 1e-8, "non-normal QR state")
        x *= coeff / norm
        y *= coeff / norm
        mean = float(np.sum(x*y))
        measured[key] = mean
        measured[key+"_residual"] = float(np.linalg.norm(y - x*mean))
        measured[key+"_seconds"] = time.monotonic() - start
        measured[key+"_norm"] = norm
        del x, y, op
        require(abs(mean - rec["energies" if key == "H" else key][0]) < 1e-8,
                "checkpoint QR disagrees with expectation " + key)
        print("CHECK", key, mean, measured[key+"_residual"], flush=True)
    measured.update(target_L2=expected_l2, target_C2=spec["target_C2"])
    if n == 6:
        small_check(d, ket, coeff, measured)
    measured["rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    write("checked.json", dict(identity=identity, measured=measured,
                               job=os.environ["SLURM_JOB_ID"]))


if __name__ == "__main__":
    size, name, mode = sys.argv[1:]
    require(size in ("6", "10") and name in ("current", "stress") and
            mode in ("solve", "resume", "verify"), "unexpected arguments")
    cfg = json.loads(Path(f"blind_N{size}.json").read_text())
    # Only reuse the public numerical schedule. These are fresh open energy runs.
    cfg.pop("verification", None)
    cfg["seed"] += 100 + (1 if name == "current" else 2)
    seed, n, g = cfg["seed"], cfg["N"], cfg["g"]
    require(n == int(size) and cfg["threads"] == int(os.environ["SLURM_CPUS_PER_TASK"]),
            "wrong size or CPU count")
    spec = TARGETS_AB[name]
    sector = [spec[k] for k in ("twos_a", "twos_b", "two_lz")]
    target = (2*n, *sector)
    expected_l2 = spec["target_L"] * (spec["target_L"] + 1)
    penalty = cfg.pop("penalties")["C2"] if name == "stress" else 0.
    cfg.pop("penalties", None)
    manifest = hashlib.sha256(Path("inputs.sha256").read_bytes()).hexdigest()
    identity = dict(run="open_jt", source=manifest, target=name, config=cfg,
                    sector=sector, C2_penalty=penalty)
    folder = Path(f"N{size}-{name}")
    cp = folder / "checkpoints"
    if n == 10:
        for other in ("current", "stress"):
            gate = json.loads(Path(f"N6-{other}/checked.json").read_text())
            require(gate["identity"]["source"] == manifest and
                    gate["identity"]["target"] == other, "missing N6 validation")
    if mode == "solve":
        folder.mkdir(exist_ok=False)
        write("input.json", identity)
    builders = op_builders(n, g)
    with tempfile.TemporaryDirectory(prefix="jt-") as scratch:
        d = ab.make_driver(n, *sector, scratch=scratch, n_threads=cfg["threads"],
                           stack_mem=cfg["stack_gib"] << 30, n_mkl_threads=1)
        d.bw.b.Random.rand_seed(seed)
        if mode == "verify":
            verify(d)
        else:
            solve(d, mode == "resume")
