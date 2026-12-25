"""Read one immutable checkpoint. Independently reconstruct the physical H before taking its slope."""
import os
from pathlib import Path
import resource
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np

from cases import PILOT, MANIFEST, digest, gate, pair_spec, read, require, write
from observe import ab_single, spin_mean


def spin(point, cfg, gen, temp):
    from pair import restore
    from spin_dmrg import verify
    from fsdmrg import ab, model
    spec = pair_spec(point, cfg)
    path = Path(point)/"pair"
    n = spec["N"]
    hist, sites = restore(path, spec, gen)
    start = perf_counter()
    energy = spin_mean(sites, cfg["g"])
    t1 = perf_counter()
    density = spin_mean(sites, 0.)
    slope = (energy-density)/cfg["g"]
    t2 = perf_counter()
    penalty = spin_mean(sites, 0., spec["penalty"])-density
    l2 = penalty/spec["penalty"]
    aux = hist[-1]["aux"]
    require(np.max(abs(energy+penalty-aux)) < 1e-8, "inconsistent auxiliary reconstruction")
    check = None
    if n == 6:
        # Independent two-SU(2) path representation, with a separately constructed pairing MPO.
        states = verify.paths(sites)
        driver = ab.make_driver(n, 0, 0, 0, scratch=temp, n_threads=spec["threads"])
        op = verify.audit._raw_mpo(driver, "P", lambda: model.pair_interaction(n))
        u, v = verify.audit._columns(states, (2*n,0,0,0), op, skip_wide=True)
        check = (-np.diag(u.T @ v)/np.diag(u.T @ u)).tolist()
    return dict(energy=energy.tolist(), slope=slope.tolist(), check=check, old=list(aux-penalty),
                angular=l2.tolist(), action_s=t1-start, response_s=t2-t1,
                job=hist[-1]["job"], fingerprint=digest(path/f"checkpoints/generation_{gen:08d}/manifest.json"))


def main(point, role, gen):
    start = perf_counter()
    cfg = gate(point)
    n = cfg["N"]
    pair = role == "pair"
    root = Path(".") if point == PILOT and not pair else Path(point)
    path = root/("pair" if pair else f"N{n}-{role}")
    data = read(path/"result.json")
    checked = read(path/"checked.json")
    ident = checked["identity"]
    require(ident == data["identity"] == read(path/"input.json"), "invalid solution")
    if pair:
        require(ident == pair_spec(point, cfg), "wrong pair config")
    else:
        expected = cfg.copy()
        expected.pop("penalties")
        expected.pop("verification", None)
        expected["seed"] += 101 if role == "current" else 102
        row = checked["measured"]
        require(ident["config"] == expected and
                all(abs(row[k]-row["target_"+k]) < .01 for k in ("C2","L2")), "incorrect AB level")
    final = len(data["records"])
    require(final == (pair_spec(point, cfg)["sweeps"] if pair else len(cfg["dims"])+1)
            and 0 < gen <= final, "wrong number of stages")
    with TemporaryDirectory(prefix="n10-mean-") as tmp:
        r = spin(point, cfg, gen, tmp) if pair else ab_single(
            n, role, gen, tmp, archive=root, coupling=cfg["g"], manifest=MANIFEST)
    if gen == final:
        ref = [q["energy"] for q in checked["checks"]] if pair else [row["H"]]
        require(np.max(abs(np.subtract(ref, r["energy"]))) < 1e-8, "independent H mismatch")
        if pair:
            require(np.max(abs(np.subtract([q["L2"] for q in checked["checks"]],
                                           r["angular"]))) < 1e-8, "angular mismatch")
    error = float(np.max(abs(np.subtract(r["old"], r["energy"]))))
    test = None if n == 10 else float(np.max(abs(np.subtract(r["check"], r["slope"]))))
    require(error < 1e-8 and (n == 10 or test < 1e-8), "response mismatch")
    r.update(point=point, N=n, role=role, g=cfg["g"], generation=gen, source=digest(MANIFEST),
             passed=True, energy_error=error, slope_check=test, target_job=checked["job"],
             peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, elapsed=perf_counter()-start,
             measured_job=os.environ["SLURM_JOB_ID"])
    name = role if gen == final else f"{role}-{gen}"
    write(Path(point)/(name+".json"), r)
    print("RESPONSE", r, flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]))
