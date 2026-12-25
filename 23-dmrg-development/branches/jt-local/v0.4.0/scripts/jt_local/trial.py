"""One process per small-N AB parent or fixed-parent trial. No automatic validation."""
import json
import os
from pathlib import Path
import resource
import sys
import tempfile
from time import perf_counter, process_time

import gate

gate.need(Path("v0.3.0/fsdmrg/ed.py").is_file(), "run from the staged source root")
calls = gate.install_guards()
from fsdmrg import ab, checkpoint, model, paired
from fsdmrg.run import op_builders
from fsdmrg.targets import TARGETS_AB

need = gate.need
CASES = {6: (.8614354464649371, [256], 1200, 4, 1),
         8: (.8903705662882018, [512, 1536], 2304, 8, 3)}
THRDS = {"strict": [1.e-14, 1.e-14], "early": [1.e-10, 1.e-14]}


class Schedule:
    """Forward to paired.sweep's driver and override exactly one keyword."""
    def __init__(self, driver, variant):
        self.driver = driver
        self.variant = variant
        self.used = False

    def __getattr__(self, name):
        return getattr(self.driver, name)

    def dmrg(self, *args, **kw):
        need(not self.used and kw["n_sweeps"] == -1 and kw["noises"] == [0., 0.]
             and kw["thrds"] == THRDS["strict"], "unexpected paired.sweep call")
        self.used = True
        kw["thrds"] = THRDS[self.variant].copy()
        return self.driver.dmrg(*args, **kw)


def measure(d, ket, mpo, tag):
    t = perf_counter()
    state, _ = d.adjust_mps(d.copy_mps(ket, tag=tag), dot=1)
    norm = float(d.expectation(state, d.get_identity_mpo(), state))
    need(abs(norm - 1.) <= 1.e-8, "bad norm")
    obs = {k: float(d.expectation(state, op, state))/norm for k, op in mpo.items()}
    obs["slope"] = -obs.pop("P")
    return dict(obs, norm=norm, seconds=perf_counter()-t)


def run(n, role, variant, scratch):
    start = perf_counter()
    g, dims, cap, nt, gib = CASES[n]
    job = os.environ["SLURM_JOB_ID"]
    need(nt == int(os.environ["SLURM_CPUS_PER_TASK"]) == len(os.environ["DQCP_PINNED"].split(",")),
         "wrong CPU count")
    folder = Path("runs")/job
    parent = folder/role
    spec = TARGETS_AB[role]
    sector = [spec[k] for k in ("twos_a", "twos_b", "two_lz")]
    penalty = 8. if role == "stress" else 0.
    seed = 120600 + 10*n + int(role == "stress")
    cfg = dict(keep_one=True, full_fci=False, lowmem_noise=True, threshold=1.e-14, subspace=16)
    ident = dict(run="jt-local", source=gate.filehash("inputs.sha256"), N=n, g=g, target=role,
                 sector=sector, C2_penalty=penalty, seed=seed, threads=nt, dims=dims, config=cfg)
    d = ab.make_driver(n, *sector, scratch=scratch, n_threads=nt, n_mkl_threads=1, stack_mem=gib<<30)
    d.bw.b.Random.rand_seed(seed)
    ops = {k: build() for k, build in op_builders(n, g).items() if k in ("H", "L2", "C2")}
    ops["P"] = model.pair_interaction(n)
    mpo = {k: ab.build_mpo(d, op, name=k) for k, op in ops.items()}
    aux = (ab.build_mpo(d, ops["H"]+ops["C2"].scaled(penalty), name="AUX")
           if penalty else mpo["H"])
    result = dict(identity=ident, job=job, variant=variant, setup_s=perf_counter()-start, calls=calls)

    def batch(idx, m, noise, mode=None):
        d.bw.b.Random.rand_seed(seed + 100*idx + 10)
        driver = Schedule(d, mode) if mode else d
        print("ROUND_START", mode, m, flush=True)
        t, cpu = perf_counter(), process_time()
        solver = paired.sweep(driver, ket, aux, cfg, m, noise)
        wall_s, cpu_s = perf_counter()-t, process_time()-cpu
        print("ROUND_STOP", mode, flush=True)
        need(mode is None or driver.used, "threshold override missing")
        row = dict(M=m, actual=int(ket.info.get_max_bond_dimension()), noise=noise,
                   thrds=THRDS[mode or "strict"], ritz=[list(v) for v in solver.energies],
                   dw=list(solver.discarded_weights), sweep_s=wall_s, sweep_cpu_s=cpu_s,
                   peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        need(len(row["dw"]) == len(row["ritz"]) == 2 and all(len(x) == 1 for x in row["ritz"]),
             "incomplete single-root round")
        d._dmrg = None
        return row

    manifest = parent/"generation_00000001"/"manifest.json"
    if variant == "parent":
        need(not parent.exists(), "parent exists")
        ket = d.get_random_mps(tag="KET", bond_dim=dims[0], nroots=1, full_fci=False, dot=2)
        rows = [batch(i, m, [1.e-5, 1.e-6] if not i else [1.e-7, 0.]) for i, m in enumerate(dims)]
        result.update(rounds=rows, observed=measure(d, ket, mpo, "PRE"))
        checkpoint.save(d, ket, parent, ident, {"rows": rows})
    else:
        digest = gate.filehash(manifest)
        t = perf_counter()
        ket, progress = checkpoint.restore(d, parent, ident, 1)
        need(ket is not None and len(progress["rows"]) == len(dims), "bad parent")
        result.update(restore_s=perf_counter()-t, before=measure(d, ket, mpo, "PRE"),
                      initial=checkpoint._state(d, ket))
        row = batch(len(dims), cap, [0., 0.], variant)
        result.update(rounds=[row], observed=measure(d, ket, mpo, "POST"), final=checkpoint._state(d, ket))
        need(result["initial"] == result["final"] and digest == gate.filehash(manifest),
             "boundary or parent changed")
    result["parent"] = gate.filehash(manifest)
    need(calls["forbidden"] == 0, "forbidden solver")
    with (folder/f"{role}-{variant}.json").open("x") as out:
        json.dump(result, out, allow_nan=False, indent=2)
    print("DONE", role, variant, result["observed"], calls, flush=True)


if __name__ == "__main__":
    size, role, mode = sys.argv[1:]
    need(role in ("current", "stress") and mode in ("parent", *THRDS), "unregistered job")
    with tempfile.TemporaryDirectory(prefix="jt-") as tmp:
        run(int(size), role, mode, tmp)
