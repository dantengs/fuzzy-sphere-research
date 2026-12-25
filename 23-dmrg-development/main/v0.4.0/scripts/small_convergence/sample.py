"""Open small-N calibration. One cold start per process, no reference energies."""
from functools import partial
from types import SimpleNamespace
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile

from n10_jt import run as jt

# Matched coupling points, independent of the N=6 development check at g=.957361.
# N, g, M, threads, stack GiB. The two starts are prescribed, not selectable.
CASES = {
    6: (0.8614354464649371, [32, 64, 128, 192, 288, 432, 648, 972], 2, 1),
    7: (0.8715829719358338, [96, 192, 384, 576, 864, 1296, 1944, 2916], 4, 3),
    8: (0.8903705662882018, [256, 512, 1024, 1536, 2304, 3456, 5184, 7776], 8, 8),
}
ROLES = ("vacuum", "current", "stress")


def run(n, task, mode):
    if n not in CASES or task not in range(6) or mode not in ("solve", "verify"):
        raise ValueError("range restricted to the six prescribed jobs per small size")
    name, start = ROLES[task % 3], task // 3
    g, dims, threads, stack = CASES[n]
    if threads != int(os.environ["SLURM_CPUS_PER_TASK"]):
        raise ValueError("wrong core count")
    manifest = hashlib.sha256(Path("inputs.sha256").read_bytes()).hexdigest()
    if n > 6:
        for role in ROLES:
            for rep in (0, 1):
                ck = json.loads(Path(f"N{n-1}-{role}-{rep}/checked.json").read_text())
                if not (ck["identity"]["source"] == manifest and ck["identity"]["target"] == role
                        and ck["identity"]["start"] == rep and ck["identity"]["config"]["N"] == n-1):
                    raise ValueError("previous-size identity mismatch")
                m = ck["measured"]
                if (abs(m["L2"]-m["target_L2"]) > 1e-7 or abs(m["C2"]-m["target_C2"]) > 1e-7
                        or max(m[k+"_residual"] for k in ("H", "C2", "L2")) > 1e-6):
                    raise ValueError("previous-size end-state check did not pass")
    # Two four-sweep records per M. After the first record, add small noise
    # on sweep one of each record to allow absent sectors to re-enter.
    # The last two sweeps of every record and the extra final pair are noiseless.
    seed = 2840000 + 1000*n + 100*start + task % 3
    config = dict(N=n, g=g, seed=seed, threads=threads, stack_gib=stack,
                  keep_one=True, full_fci=True, lowmem_noise=True, threshold=1e-18,
                  subspace=16, dims=[m for m in dims for _ in range(2)], sweeps=4,
                  noises=[1e-5, 1e-6], later_noise=1e-7)
    # Bind the same single-root adapter as N10, in an isolated process.
    # Only the measurement schedule, sector, and output location vary.
    spec = jt.TARGETS_AB[name]
    sector = [spec[k] for k in ("twos_a", "twos_b", "two_lz")]
    jt.cfg, jt.n, jt.g, jt.name, jt.seed = config, n, g, name, seed
    jt.spec, jt.sector, jt.target = spec, sector, (2*n, *sector)
    jt.expected_l2 = spec["target_L"] * (spec["target_L"]+1)
    jt.penalty = 8. if name == "stress" else 0.
    # Pass the existing block2 KeepOne*2 switch to the job adapter only.
    # Leave the source module and the N10 job scripts unchanged.
    jt.paired = SimpleNamespace(sweep=partial(jt.paired.sweep, per_block=2),
                                sweep_plan=jt.paired.sweep_plan, measure=jt.paired.measure)
    jt.identity = dict(run="small_convergence_03", per_block=2,
                       source=manifest, start=start, target=name,
                       sector=sector, config=config, C2_penalty=jt.penalty)
    jt.folder = Path(f"N{n}-{name}-{start}")
    jt.cp = jt.folder / "checkpoints"
    jt.builders = jt.op_builders(n, g)
    if mode == "solve":
        jt.folder.mkdir(exist_ok=False)
        jt.write("input.json", jt.identity)
    with tempfile.TemporaryDirectory(prefix="small-dmrg-") as scratch:
        d = jt.ab.make_driver(n, *sector, scratch=scratch, n_threads=threads,
                              stack_mem=stack << 30, n_mkl_threads=1)
        d.bw.b.Random.rand_seed(seed)
        if mode == "solve":
            jt.solve(d, resume=False)
        else:
            jt.verify(d)


if __name__ == "__main__":
    run(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3])
