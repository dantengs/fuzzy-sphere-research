"""Distributed N=4 control. Partition the auxiliary operator, then replay in serial."""
import os
import re
import resource
from pathlib import Path
import socket
import sys
import time

import numpy as np

from fsdmrg import ab, checkpoint, model, paired
from fsdmrg.run import op_builders, atomic_json
from fsdmrg.targets import TARGETS_AB
from perf_run import check, physical_cores, read


def partition(d, comm, op):
    """Keep all spin components and adjoints on the same rank."""
    rule = d.bw.bs.ParallelRuleSimple(d.bw.b.ParallelSimpleTypes.I, d.mpi)

    def own(terms):
        return {k: v for k, v in terms.items()
                if rule.index_prefactor(*sorted(ab.split(x)[0] for x in k)) == 1}

    part = model.Op(op.const if comm.rank == 0 else 0., own(op.one), own(op.two))
    # Exhaustive audit for the small open control only.
    parts = comm.allgather(part)
    counts = [len(p.one)+len(p.two) for p in parts]
    if (min(counts) == 0 or sum(counts) != len(op.one)+len(op.two)
            or ab.op_difference(sum(parts, model.Op()), op) != 0):
        raise ValueError("invalid Hamiltonian partition")
    print("partition", counts, flush=True)
    return part


def scan(root, ident, cfg, current):
    from mpi4py import MPI
    comm = MPI.COMM_WORLD
    cores = physical_cores(cfg["threads"])
    hosts = comm.allgather(socket.gethostname())
    if (comm.size != int(os.environ["SLURM_NTASKS"]) or
            len(set(hosts)) != int(os.environ["SLURM_JOB_NUM_NODES"])):
        raise ValueError("MPI layout differs from Slurm")
    d = ab.make_driver(4, *ident["sector"], scratch=str(root/"shared"), mpi=True,
                       n_threads=cfg["threads"], stack_mem=cfg["stack_gib"] << 30)
    if (d.mpi.rank, d.mpi.size) != (comm.rank, comm.size):
        raise ValueError("communicators disagree")
    seed = cfg["seed"]+int(current)
    d.bw.b.Random.rand_seed(seed)
    builders = op_builders(4, cfg["g"])
    aux = builders["H"]()
    if not current:
        for key, value in cfg["penalties"].items():
            aux = aux + builders[key]().scaled(value)
    mpo = ab.build_mpo(d, partition(d, comm, aux), name="distributed")
    ket = d.get_random_mps(tag="KET", bond_dim=cfg["dims"][0], nroots=1 if current else 2,
                           full_fci=cfg["full_fci"], dot=2)
    if not current and list(ket.weights) != [0.5, 0.5]:
        raise ValueError("wrong weights")
    elapsed = []
    for i, (m, noise, final) in enumerate(paired.sweep_plan(cfg)):
        d.bw.b.Random.rand_seed(seed + 100*i + 10)
        comm.Barrier()
        start = time.monotonic()
        solver = paired.sweep(d, ket, mpo, cfg, m, noise)
        elapsed.append(comm.allreduce(time.monotonic()-start, op=MPI.MAX))
        if comm.rank == 0:
            trace = np.asarray([list(x) for x in solver.energies])
            if trace.shape != (len(noise), 1 if current else 2) or not np.isfinite(trace).all():
                raise ValueError("incomplete scan")
            if m == cfg["dims"][-1]:
                checkpoint.save(d, ket, root/("final" if final else "prev"), ident,
                                {"aux":trace[-1].tolist(), "wall":elapsed, "hosts":hosts})
        comm.Barrier()
    print("scanned", comm.rank, elapsed, flush=True)
    atomic_json(root/f"rank-{comm.rank}.json", dict(host=hosts[comm.rank], cores=cores,
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, wall=elapsed))


def replay(root, ident, cfg, current):
    # A fresh single-process driver reads only this diagnostic's two snapshots.
    log = (root/"scan-0.log").read_text(errors="replace")
    ndav = list(map(int, re.findall(r"Ndav\s*=\s*(-?\d+)", log)))
    if (len(ndav) != 7 * sum(len(noise) for _,noise,_ in paired.sweep_plan(cfg))
            or not 0 < min(ndav) <= max(ndav) < 4000):
        raise ValueError("incomplete scan or Davidson limit")
    scratch = root/"measure"
    scratch.mkdir()
    d = ab.make_driver(4, *ident["sector"], scratch=str(scratch),
                       n_threads=cfg["threads"], stack_mem=cfg["stack_gib"] << 30)
    builders = op_builders(4, cfg["g"])
    ops = {key: ab.build_mpo(d, builders[key](), name=key) for key in ("H", "C2", "L2")}
    ops["G"] = d.get_identity_mpo()
    records = []
    for stage in ("prev", "final"):
        ket, progress = checkpoint.restore(d, root/stage, ident, 1 if current else 2)
        r = paired.measure(d, ket, ops, 4, cfg["g"], current,
                           {} if current else cfg["penalties"], stage == "final")
        records.append(r)
    report = check(records, ident["target"])
    # For this diagnostic both pair roots have zero exact penalty.
    error = float(np.max(np.abs(np.subtract(progress["aux"], report["energies"]))))
    report.update(progress, aux_error=error, records=records, identity=ident,
                  ndav=sum(ndav), max_ndav=max(ndav))
    atomic_json(root/"replay.json", report)
    if not report["local_checks"] or not error <= 1e-8:
        raise ValueError("distributed solve failed serial replay")
    print("REPLAY_OK", progress["hosts"], "scan seconds", sum(progress["wall"]),
          "max residual", report["max_residual"], "aux error", error)


if __name__ == "__main__":
    action, role, path = sys.argv[1:]
    if role not in ("pair", "current") or action not in ("scan", "replay"):
        raise ValueError("expected scan/replay and pair/current")
    cfg = read("configs/blind_N4.json")
    if cfg["N"] != 4:
        raise ValueError("only the N4 open control")
    cfg["threads"] = int(os.environ["SLURM_CPUS_PER_TASK"])
    sec = TARGETS_AB["current" if role == "current" else "vacuum"]
    ident = dict(target=role, config=cfg, test="open-mpi-4",
                 sector=[sec[k] for k in ("twos_a","twos_b","two_lz")])
    if action == "scan":
        from mpi4py import MPI
        try:
            scan(Path(path), ident, cfg, role=="current")
        except BaseException:
            import traceback
            traceback.print_exc()
            MPI.COMM_WORLD.Abort(1)
            raise
    else:
        replay(Path(path), ident, cfg, role=="current")
