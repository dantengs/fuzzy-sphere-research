"""Generate deterministic, deliberately unfinished N=8 states for QR diagnostics."""
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import run as jt


def build(role, mode):
    jt.require(role in ("current", "stress") and mode in ("solve", "verify"), "wrong args")
    jt.require(int(os.environ["SLURM_CPUS_PER_TASK"]) == 8, "wrong threads")
    for name in ("current", "stress"):
        data = json.loads(Path(f"N6-{name}/checked.json").read_bytes())
        jt.require(data["identity"]["target"] == name and data["identity"]["config"]["N"] == 6
                   and all(data["measured"][k+"_residual"] < 1.e-6 for k in ("H", "L2", "C2")),
                   "missing baseline")
    n = 8
    seed = 5122300 + (1 if role == "current" else 2)
    cfg = dict(N=n, seed=seed, g=0.8903705662882018, keep_one=True, full_fci=True,
               lowmem_noise=True, threads=8, stack_gib=4, threshold=1.e-18,
               dims=[256, 768, 2048], sweeps=4, noises=[1.e-5, 1.e-6],
               later_noise=1.e-7, subspace=16)
    jt.name, jt.n, jt.seed, jt.g, jt.cfg = role, n, seed, cfg["g"], cfg
    jt.spec = jt.TARGETS_AB[role]
    jt.sector = [jt.spec[k] for k in ("twos_a", "twos_b", "two_lz")]
    jt.target = (2*n, *jt.sector)
    jt.penalty = 8. if role == "stress" else 0.
    jt.expected_l2 = jt.spec["target_L"]*(jt.spec["target_L"]+1)
    jt.builders = jt.op_builders(n, jt.g)
    jt.folder = Path(f"N8-{role}")
    jt.cp = jt.folder/"checkpoints"
    jt.identity = dict(run="verify_jt_8", config=cfg, target=role, sector=jt.sector,
                       C2_penalty=jt.penalty,
                       source=sha256(Path("fixture.sha256").read_bytes()).hexdigest())
    if mode == "solve":
        jt.folder.mkdir(exist_ok=False)
        jt.write("input.json", jt.identity)
    else:
        jt.require(not (jt.folder/"checked.json").exists(), "refusing to overwrite baseline")
    with TemporaryDirectory(prefix="jt-fixture-") as tmp:
        d = jt.ab.make_driver(n, *jt.sector, scratch=tmp, n_threads=cfg["threads"],
                              n_mkl_threads=1, stack_mem=cfg["stack_gib"] << 30)
        d.bw.b.Random.rand_seed(seed)
        if mode == "solve":
            jt.solve(d, False)
        else:
            jt.verify(d)


if __name__ == "__main__":
    build(*sys.argv[1:])
