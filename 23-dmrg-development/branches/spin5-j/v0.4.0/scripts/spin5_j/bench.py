"""Single J benchmark in separate cold solve and QR processes. No ED path."""
from collections import Counter
from functools import partial
from hashlib import sha256
from importlib.metadata import version
from itertools import groupby
import json
import os
from pathlib import Path
import resource
import sys
from tempfile import TemporaryDirectory
from time import perf_counter, process_time

# The pre-existing fusion.local uses only the elementary one-orbital
# _create and _annihilate signs. Disable sector construction and all ED.
from fsdmrg import ed


def forbidden(*args, **kwargs):
    raise RuntimeError("ED operations are disabled in this experiment")


for name in ("sector_states", "_entries", "matrix", "apply_columns", "lowest", "classify"):
    setattr(ed, name, forbidden)

import numpy as np
from fsdmrg import ab, checkpoint as abcp, model, paired, verify_reduced
from spin_dmrg import charged_verify, checkpoint as spin_cp, jt_verify, stream_verify, sweep
from verify_join import native_form


BOUNDARY = (0, 2, 0, -2)
SECTOR = (2, 0, 2)
G = {6: .957361, 8: .8903705662882018, 10: .9437}
OUT = Path(os.environ["RUN_ROOT"])
CP = OUT/"checkpoints"


def save(name, data):
    with (OUT/name).open("x") as f:
        json.dump(data, f, allow_nan=False, indent=2)


def peak():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


def driver(c, tmp):
    return ab.make_driver(c["N"], *SECTOR, scratch=tmp, n_threads=c["threads"],
                          n_mkl_threads=1, stack_mem={6:2, 8:8, 10:40}[c["N"]]<<30)


def solve(c, tmp):
    t0, cpu0 = perf_counter(), process_time()
    n, g, caps = c["N"], c["g"], c["caps"]
    is_spin = c["method"] == "spin"
    if is_spin:
        obj = sweep.Sweeps(n, g, c["threads"], c["seed"], caps[0], c["extra"],
                           space=c["space"], tol=c["tol"], single=BOUNDARY)
    else:
        d = driver(c, tmp)
        d.bw.b.Random.rand_seed(c["seed"])
        H = ab.build_mpo(d, model.hamiltonian(n, g), name="H")
        ket = d.get_random_mps(tag="KET", bond_dim=caps[0], nroots=1, full_fci=True, dot=2)
        cfg = dict(keep_one=True, threshold=c["tol"]**2, lowmem_noise=True, subspace=c["space"])
    setup = perf_counter()-t0
    history = []
    # In production block2 keeps the environment across a constant-M stage.
    # Never charge the comparator a warmup per sweep when M does not change.
    stages = ([(m, 1) for m in caps] if is_spin else
              [(m, len(list(group))) for m, group in groupby(caps)])
    if not is_spin and stages[-1][1]>=3:
        cap, count = stages.pop()
        stages.extend([(cap,count-2), (cap,2)])
    first = 0
    for cap, count in stages:
        t, cpu = perf_counter(), process_time()
        if is_spin:
            # The first sweep starts from a random frame. On later sweeps,
            # extra>0 preserves the incoming support and adds residual
            # directions only at the middle bond, as in the T benchmark.
            cuts = (None if not c["extra"] else [n//2] if first else [])
            row = obj.sweep(cap, expanded_cuts=cuts)
            actual = [r["k"] for r in row["records"] if r["expansion"]]
            if actual!=(cuts or []):
                raise RuntimeError("unexpected residual expansion")
            if any(rec["method"] not in ("block2-olsen", "scalar") for rec in row["records"]):
                raise RuntimeError("expected a single-root iterative sweep")
        else:
            d.bw.b.Random.rand_seed(c["seed"]+100*first+10)
            noise = [(1.e-5, 1.e-6)[j] if j<2 else 0. for j in range(first,first+count)]
            right = ket.center==0
            engine = paired.sweep(d, ket, H, cfg, cap, noise)
            energies = [list(row) for row in engine.energies]
            if len(energies)!=count:
                raise RuntimeError("incomplete AB sweep")
            row = dict(cap=cap, direction="right" if right else "left", noise=noise,
                       aux=energies[-1], energies=energies, discarded=list(engine.discarded_weights),
                       used=int(ket.info.get_max_bond_dimension()))
            d._dmrg = None
            del engine
            if first+count in (len(caps)-2,len(caps)):
                # The minimum local energy reported by block2 can be lower
                # than the physical expectation after final truncation.
                state, _ = d.adjust_mps(d.copy_mps(ket,tag=f"PHYS{first}"), dot=1)
                norm = float(d.expectation(state, d.get_identity_mpo(), state))
                if not abs(norm-1.)<1.e-8:
                    raise ArithmeticError("non-normal AB end-sweep state")
                row["physical"] = float(d.expectation(state,H,state))/norm
                del state
        if is_spin:
            row["physical"] = row["aux"][0]
        first += count
        row.update(wall=perf_counter()-t, cpu=process_time()-cpu, peak_kib=peak(),
                   sweeps=count, last_sweep=first)
        history.append(row)
        print("SWEEP", first, row["direction"], cap, row["aux"], row["wall"], row["peak_kib"])
    elapsed, cpu = perf_counter()-t0, process_time()-cpu0
    data = dict(identity=c, setup_s=setup, solve_s=elapsed, cpu_s=cpu,
                peak_kib=peak(), history=history)
    if is_spin:
        if not obj.rev:
            raise RuntimeError("physical readout requires a right-ending sweep")
        spin_cp.save(CP, c, history, obj.state())
    else:
        abcp.save(d, ket, CP, c, {"history": history})
    data.update(with_checkpoint_s=perf_counter()-t0, with_checkpoint_kib=peak())
    save("solve.json", data)
    print("SOLVED", elapsed, cpu, data["peak_kib"])


def verify(c, tmp, *, source=OUT, replay=False):
    t, cpu = perf_counter(), process_time()
    old = json.loads((source/"solve.json").read_text())
    if old["identity"]!=c or c["N"] not in G or c["g"]!=G[c["N"]]:
        raise RuntimeError("wrong run")
    cp = source/"checkpoints"
    d = driver(c, tmp)
    if c["method"]=="spin":
        hist, (rev, frames, x) = spin_cp.restore(cp, c)
        if not rev or hist!=old["history"]:
            raise RuntimeError("wrong Spin(5) state")
        states, target = charged_verify.state(c["N"], frames, x, BOUNDARY)
    else:
        ket, progress = abcp.restore(d, cp, c, 1)
        if progress["history"]!=old["history"]:
            raise RuntimeError("wrong AB state")
        target = (2*c["N"], *SECTOR)
        states = [verify_reduced._state(d, ket, "CHECK", target)]
    if target!=(2*c["N"], *SECTOR):
        raise RuntimeError("wrong physical AB component")
    stats = Counter()
    form = native_form(stream_verify._form, stats, True, None)
    columns = partial(jt_verify.columns,append=partial(jt_verify.packed_append,form=form))
    result = charged_verify.check(d, states, target, c["g"],columns=columns)
    result.update(energy_change=result["H"]-old["history"][-1]["aux"][0],
                  verify_s=perf_counter()-t, cpu_s=process_time()-cpu, peak_kib=peak())
    print("INDEPENDENT",json.dumps(result,allow_nan=False))
    # H=Hden-g Hpair, so the fixed-state slope is minus the pair expectation.
    slope_t = perf_counter()
    op = verify_reduced._raw_mpo(d, "P", lambda:model.pair_interaction(c["N"]))
    x, y = columns(states,target,op)
    norm = float(np.sum(x*x))
    if not abs(norm-1.)<1.e-8:
        raise ArithmeticError("non-normal response")
    result.update(slope=-float(np.sum(x*y))/norm, slope_s=perf_counter()-slope_t,
                  total_s=perf_counter()-t, total_cpu=process_time()-cpu, total_kib=peak())
    latest = old["history"][-1].get("physical")
    if latest is not None and not abs(result["H"]-latest)<1.e-7:
        raise ArithmeticError("physical expectation disagrees with QR")
    if replay:
        reference = json.loads((source/"check.json").read_text())
        result["replay_error"] = max(abs(result[k]-reference["measured"][k])
            for k in ("H","L2","C2","H_residual","L2_residual","C2_residual"))
        if not result["replay_error"]<1.e-8:
            raise ArithmeticError("replay changed measurements")
    save("check.json", dict(identity=c, measured=result, stats=stats,
                            measured_by=os.environ["SLURM_JOB_ID"],
                            verifier=sha256(Path(os.environ["J_SOURCE"]).read_bytes()).hexdigest()))
    print("VERIFIED", json.dumps(result, allow_nan=False))
    if c["method"]=="spin" and not (abs(result["energy_change"])<1.e-7
            and abs(result["C2"]-3)<1.e-8 and result["C2_residual"]<1.e-7):
        raise ArithmeticError("charged path changed energy or internal sector")


def main(mode, method, n, seed, extra, schedule):
    n = int(n)
    caps = [int(x) for x in schedule.split(",")]
    threads = int(os.environ["SLURM_CPUS_PER_TASK"])
    mask = list(map(int, os.environ["DQCP_PINNED"].split(",")))
    if (method not in ("spin", "ab") or mode not in ("solve", "verify")
            or n not in G or len(caps)%2!=1 or min(caps)<1 or len(caps)<3
            or int(extra)<0 or (method=="ab" and int(extra)) or len(set(mask))!=threads):
        raise ValueError("invalid single-root benchmark")
    config = dict(job=os.environ["SLURM_JOB_ID"], threads=threads, pinned=mask,
                  source=sha256(Path(os.environ["J_SOURCE"]).read_bytes()).hexdigest(),
                  method=method, N=n, g=G[n], caps=caps, seed=int(seed), extra=int(extra),
                  space=24, tol=1.e-9, nroots=1, sector=list(SECTOR), boundary=list(BOUNDARY),
                  versions={p:version(p) for p in ("numpy", "scipy", "block2")})
    print("RUN", mode, json.dumps(config), "NO_ED")
    with TemporaryDirectory(prefix="dmrg-") as tmp:
        (solve if mode=="solve" else verify)(config, tmp)


if __name__=="__main__":
    if sys.argv[1]=="replay":
        source_id = int(sys.argv[2])
        if source_id not in (44626,44627,44629,44630,44636,44637,44643,44644,44647,44648):
            raise ValueError("unrecognized J benchmark")
        source = OUT.parent/str(source_id)
        c = json.loads((source/"solve.json").read_text())["identity"]
        if c["job"]!=str(source_id) or c["threads"]!=int(os.environ["SLURM_CPUS_PER_TASK"]):
            raise ValueError("wrong historical state")
        with TemporaryDirectory(prefix="replay-") as tmp:
            verify(c,tmp,source=source,replay=True)
    else:
        main(*sys.argv[1:])
