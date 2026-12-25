"""N=6 only. Reuse the AB solver, cold starts and independent small checks."""
import hashlib
import json
import os
import sys
import tempfile
from functools import partial
from pathlib import Path
from types import SimpleNamespace

from fsdmrg import ab, paired
from n10_jt import run as jt
from small_convergence.sample import CASES, ROLES

ENDS = {"left": 0.84, "right": 0.88}


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def point(side):
    if side in ENDS:
        return ENDS[side]
    check(side == "confirm", "unknown side")
    g = json.loads(Path("proposals.json").read_text())["roots"]["hermite"]
    check(ENDS["left"] < g < ENDS["right"], "invalid coupling")
    return g


def identity(side, name):
    spec = jt.TARGETS_AB[name]
    _, dims, threads, stack = CASES[6]
    seed = 2856000 + 100 * ("left", "right", "confirm").index(side) + ROLES.index(name)
    config = dict(N=6, g=point(side), seed=seed, threads=threads, stack_gib=stack,
                  keep_one=True, full_fci=True, lowmem_noise=True, threshold=1e-18,
                  subspace=16, dims=[m for m in dims for _ in range(2)], sweeps=4,
                  noises=[1e-5, 1e-6], later_noise=1e-7)
    return dict(run="coupling_n6", source=hashlib.sha256(Path("inputs.sha256").read_bytes()).hexdigest(),
                point=side, per_block=2, config=config, target=name,
                sector=[spec[k] for k in ("twos_a", "twos_b", "two_lz")],
                C2_penalty=8. if name == "stress" else 0.)


def checked(side, name):
    ident = identity(side, name)
    raw = json.loads((Path(side)/name/"checked.json").read_text())
    check(raw["identity"] == ident, "incompatible endpoint")
    m = raw["measured"]
    check(max(m[k+"_residual"] for k in ("H", "L2", "C2")) < 1e-6
          and abs(m["L2"]-m["target_L2"]) < 1e-7 and abs(m["C2"]-m["target_C2"]) < 1e-7,
          "endpoint failed")
    return m["H"]


def driver(ident, scratch):
    cfg = ident["config"]
    check(int(os.environ["SLURM_CPUS_PER_TASK"]) == cfg["threads"], "unexpected threads")
    return ab.make_driver(6, *ident["sector"], scratch=scratch, n_threads=cfg["threads"],
                          stack_mem=cfg["stack_gib"] << 30, n_mkl_threads=1)


def run(side, index, mode):
    if side != "left":
        for role in ROLES:
            checked("left" if side == "right" else "right", role)
    name = ROLES[index]
    ident = identity(side, name)
    jt.cfg, jt.identity, jt.spec = ident["config"], ident, jt.TARGETS_AB[name]
    jt.n, jt.g, jt.name, jt.seed = 6, jt.cfg["g"], name, jt.cfg["seed"]
    jt.sector, jt.target = ident["sector"], (12, *ident["sector"])
    ell = jt.spec["target_L"]
    jt.expected_l2, jt.penalty = ell*(ell+1), ident["C2_penalty"]
    jt.paired = SimpleNamespace(sweep=partial(paired.sweep, per_block=2),
                                sweep_plan=paired.sweep_plan, measure=paired.measure)
    jt.folder = Path(side)/name
    jt.cp, jt.builders = jt.folder/"checkpoints", jt.op_builders(6, jt.g)
    with tempfile.TemporaryDirectory(prefix="coupling-n6-") as scratch:
        d = driver(ident, scratch)
        d.bw.b.Random.rand_seed(jt.seed)
        if mode == "solve":
            jt.folder.mkdir(parents=True, exist_ok=False)
            jt.write("input.json", ident)
            jt.solve(d, resume=False)
        else:
            check(mode == "verify", "unknown mode")
            jt.verify(d)
            checked(side, name)


if __name__ == "__main__":
    run(sys.argv[1], int(sys.argv[2]), sys.argv[3])
