"""Open MPI controls. Split a single operator, keep one MPS and verify in serial."""
from contextlib import nullcontext
import os
import re
import resource
from pathlib import Path
import socket
import sys
import tempfile
import time

import numpy as np

from fsdmrg import ab, checkpoint, model, paired
from fsdmrg.run import op_builders, atomic_json
from fsdmrg.targets import TARGETS_AB
from perf_run import check, physical_cores, read


def bind_socket(threads):
    """Keep one Linux CPU per physical core on EPYC socket 1, within the Slurm mask."""
    cpus = {}
    for cpu in sorted(os.sched_getaffinity(0)):
        topology = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
        if int((topology/"physical_package_id").read_text()) != 1:
            raise ValueError("first socket excluded for socket controls")
        cpus.setdefault((topology/"thread_siblings_list").read_text(), cpu)
    if len(cpus) != threads:
        raise ValueError(f"expected {threads} physical cores, got {len(cpus)}")
    os.sched_setaffinity(0, set(cpus.values()))


def partition(d, comm, op, balanced):
    """Keep all spin components and adjoints on the same rank."""
    types = d.bw.b.ParallelSimpleTypes

    def own(terms, mode):
        rule = d.bw.bs.ParallelRuleSimple(mode, d.mpi)
        return {k: v for k, v in terms.items()
                if rule.index_prefactor(*sorted(ab.split(x)[0] for x in k)) == 1}

    # IJ can split a one-body coefficient in half. Keep I for these terms.
    part = model.Op(op.const if comm.rank == 0 else 0., own(op.one, types.I),
                    own(op.two, types.IJ if balanced else types.I))
    # Exhaustive audit for the small open control only.
    parts = comm.allgather(part)
    counts = [len(p.one)+len(p.two) for p in parts]
    if (min(counts) == 0 or sum(counts) != len(op.one)+len(op.two)
            or ab.op_difference(sum(parts, model.Op()), op) != 0):
        raise ValueError("invalid Hamiltonian partition")
    print("partition", counts, flush=True)
    return part, counts


def scan(root, ident, cfg, current, scratch):
    from mpi4py import MPI
    comm = MPI.COMM_WORLD
    cores = physical_cores(cfg["threads"])
    hosts = comm.allgather(socket.gethostname())
    if (comm.size != int(os.environ["SLURM_NTASKS"]) or
            len(set(hosts)) != int(os.environ["SLURM_JOB_NUM_NODES"])):
        raise ValueError("MPI layout differs from Slurm")
    n = cfg["N"]
    mode = ident.get("storage_test", "shared")
    d = ab.make_driver(n, *ident["sector"], scratch=str(scratch), mpi=True,
                       n_threads=cfg["threads"], stack_mem=cfg["stack_gib"] << 30)
    # Rank-local MPO/environment files, but every rank needs the same root-written MPS.
    if mode != "shared":
        d.mps_dir = str(root/"shared")
    print("rank", comm.rank, "cores", cores, "scratch", scratch, "MPS", d.scratch,
          "case", mode, d.bw.b.Global.threading, flush=True)
    if (d.mpi.rank, d.mpi.size) != (comm.rank, comm.size):
        raise ValueError("communicators disagree")
    seed = cfg["seed"]+int(current)
    d.bw.b.Random.rand_seed(seed)
    builders = op_builders(n, cfg["g"])
    aux = builders["H"]()
    if not current:
        for key, value in cfg["penalties"].items():
            aux = aux + builders[key]().scaled(value)
    part, counts = partition(d, comm, aux, mode == "balanced")
    mpo, gate = ab.build_mpo(d, part, name="distributed", return_report=True)
    ket = d.get_random_mps(tag="KET", bond_dim=cfg["dims"][0], nroots=1 if current else 2,
                           full_fci=cfg["full_fci"], dot=2)
    if not current and (list(ket.weights) != [0.5, 0.5] or list(ket.info.targets) != [d.target]):
        raise ValueError("wrong weights")
    elapsed, stages = [], []
    for i, (m, noise, final) in enumerate(paired.sweep_plan(cfg)):
        d.bw.b.Random.rand_seed(seed + 100*i + 10)
        comm.Barrier()
        cpu = time.process_time()
        start = time.monotonic()
        solver = paired.sweep(d, ket, mpo, cfg, m, noise)
        wall = time.monotonic()-start
        stages.append(dict(M=m, sweeps=len(noise), wall_s=wall, cpu_s=time.process_time()-cpu,
                           peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
        elapsed.append(comm.allreduce(wall, op=MPI.MAX))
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
                stages=stages, counts=counts, gate=gate, mode=mode, scratch=str(scratch),
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, wall=elapsed))


def replay(root, ident, cfg, current):
    # A fresh single-process driver reads only this diagnostic's two snapshots.
    start = time.monotonic()
    n = cfg["N"]
    log = (root/"scan-0.log").read_text(errors="replace")
    ndav = list(map(int, re.findall(r"Ndav\s*=\s*(-?\d+)", log)))
    sweeps = sum(len(noise) for _,noise,_ in paired.sweep_plan(cfg))
    if (len(ndav) != (2*n-1) * sweeps
            or not 0 < min(ndav) <= max(ndav) < 4000):
        raise ValueError("incomplete scan or Davidson limit")
    scratch = root/"measure"
    scratch.mkdir()
    d = ab.make_driver(n, *ident["sector"], scratch=str(scratch),
                       n_threads=cfg["threads"], stack_mem=cfg["stack_gib"] << 30)
    builders = op_builders(n, cfg["g"])
    ops = {key: ab.build_mpo(d, builders[key](), name=key) for key in ("H", "C2", "L2")}
    ops["G"] = d.get_identity_mpo()
    records = []
    for stage in ("prev", "final"):
        ket, progress = checkpoint.restore(d, root/stage, ident, 1 if current else 2)
        r = paired.measure(d, ket, ops, n, cfg["g"], current,
                           {} if current else cfg["penalties"], stage == "final")
        records.append(r)
    report = check(records, ident["target"])
    if not current:
        report["local_checks"] &= bool(abs(np.prod(report["parity"])-1) <= 1e-7)
    # For this diagnostic both pair roots have zero exact penalty.
    error = float(np.max(np.abs(np.subtract(progress["aux"], report["energies"]))))
    timers = {key: list(map(float, re.findall(r"\b"+key+r"\s*=\s*([\d.]+)", log)))
              for key in ("Time sweep", "Tcomm", "Tidle", "Twait", "Teig", "Tblk")}
    if any(len(v) != sweeps for v in timers.values()):
        raise ValueError("incomplete MPI timing log")
    ranks = [read(root/f"rank-{i}.json") for i in range(len(progress["hosts"]))]
    if any(r["host"] != host or r["wall"] != progress["wall"] for r, host in
           zip(ranks, progress["hosts"])):
        raise ValueError("rank timing or host mismatch")
    report.update(progress, aux_error=error, records=records, identity=ident, ranks=ranks,
                  timers_s=timers, replay_s=time.monotonic()-start,
                  replay_peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  ndav=sum(ndav), max_ndav=max(ndav))
    atomic_json(root/"replay.json", report)
    if not report["local_checks"] or not error <= 1e-8:
        raise ValueError("distributed solve failed serial replay")
    print("REPLAY_OK", progress["hosts"], "scan seconds", sum(progress["wall"]),
          "max residual", report["max_residual"], "aux error", error)


if __name__ == "__main__":
    action, role, path, *options = sys.argv[1:]
    if role not in ("pair", "current") or action not in ("scan", "replay"):
        raise ValueError("expected scan/replay and pair/current")
    size, mode = options or ("4", "shared")
    if (size not in ("4", "7", "8") or mode not in ("shared", "local", "balanced")
            or (size != "4" and role != "pair")):
        raise ValueError("only open N4 or N7/8 pairs")
    cfg = read(f"configs/blind_N{size}.json")
    if cfg["N"] != int(size):
        raise ValueError("size mismatch")
    cfg["threads"] = int(os.environ["SLURM_CPUS_PER_TASK"])
    sec = TARGETS_AB["current" if role == "current" else "vacuum"]
    ident = dict(target=role, config=cfg, test=f"open-mpi-{size}",
                 sector=[sec[k] for k in ("twos_a","twos_b","two_lz")])
    if options:
        bind_socket(cfg["threads"])
        ident["storage_test"] = mode
    if action == "scan":
        from mpi4py import MPI
        try:
            directory = (nullcontext(Path(path)/"shared") if mode == "shared" else
                         tempfile.TemporaryDirectory(dir="/tmp", prefix="dmrg-mpi-"))
            with directory as scratch:
                scan(Path(path), ident, cfg, role=="current", scratch)
        except BaseException:
            import traceback
            traceback.print_exc()
            MPI.COMM_WORLD.Abort(1)
            raise
    else:
        replay(Path(path), ident, cfg, role=="current")
