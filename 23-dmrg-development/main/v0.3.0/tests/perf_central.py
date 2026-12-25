"""Observe open two-site pair scans. The probe uses a separate, untimed trajectory."""
import json
import os
from contextlib import contextmanager
from importlib.metadata import version
from time import monotonic_ns, process_time_ns
from unittest.mock import patch

import numpy as np

from fsdmrg import paired


def benchmark(d, h, step):
    # Tasked uses n_threads_op for the batch, the partial outputs and their reduction.
    from local_eigs import action, validate
    threading = d.bw.b.Global.threading
    saved = threading.n_threads_op
    if saved != 32:
        raise ValueError("unexpected operator thread count")
    v = np.column_stack([w.data for w in h.ket])
    with action(h) as mv:
        quality = validate(mv, v)
        if not (max(quality["residual"]) <= 1e-9 and quality["gram"] <= 1e-7):
            raise ValueError(f"central probe residual {quality}")
        results = dict(residual=quality["residual"], gram=quality["gram"])
        if step not in (0, 7, 8, 9, 12, 15, 17):
            return results
        # Time exactly the same vector in alternating order at each site.
        x = np.ascontiguousarray(v[:, 0])
        ref = mv(x)
        samples = []
        try:
            for k in (8, 16, 32, 32, 16, 8):
                threading.n_threads_op = k
                mv(x)
                t0, c0 = monotonic_ns(), process_time_ns()
                for _ in range(5):
                    y = mv(x)
                wall, cpu = monotonic_ns()-t0, process_time_ns()-c0
                rel = float(np.linalg.norm(y-ref) / max(1., np.linalg.norm(ref)))
                if not rel <= 1e-10:
                    raise ValueError("thread-dependent operator")
                samples.append(dict(cores=k, seconds=wall*2e-10, cpu=cpu/wall, rel=rel))
        finally:
            threading.n_threads_op = saved
        return dict(**results, samples=samples)


@contextmanager
def observe(cfg, folder, mode, *, final_replay=False):
    n = cfg["N"]
    if (n not in (7, 8) or version("block2") != "0.5.4" or cfg["threshold"] != 1e-18
            or cfg["threads"] != 32 or mode not in ("native", "probe", "kernel", "blas", "band", "scanband",
                                                    "xsmm", "scanxsmm", "scanright", "reuse",
                                                    "scanx", "scanorder", "scanboth", "xcheck")
            or (mode != "native" and cfg["subspace"] != 16)):
        raise ValueError("unsupported central control")
    sockets = {int(open(f"/sys/devices/system/cpu/cpu{i}/topology/physical_package_id").read())
               for i in os.sched_getaffinity(0)}
    if sockets != {int(os.getenv("PERF_SOCKET_ID", "1"))}:
        raise ValueError("requires all threads on the selected socket")
    original = paired.sweep
    backend = None
    scheduler = None
    if mode in ("scanx", "scanorder", "scanboth"):
        from perf_x import Scheduler
        scheduler = Scheduler(mode)
    if mode == "reuse":
        import perf_reuse
        backend = perf_reuse.backend()
    if mode in ("blas", "band", "scanband", "xsmm", "scanxsmm", "scanright"):
        from perf_kernel import providers, selected, registry
        backend = providers(band=mode in ("band", "scanband", "scanright"), xsmm=mode in ("xsmm", "scanxsmm"), n=n)
    count = 0
    if final_replay:
        if mode not in ("reuse","xcheck") or not (folder/"checkpoints/generation_00000002/COMPLETE").is_file():
            raise ValueError("final replay requires an open second-stage copy")
        count = (2*n-1)*len(cfg["dims"])*cfg["sweeps"]
    if mode == "xcheck":
        if not final_replay:
            raise ValueError("requires checkpoint copy")
        from perf_x import Scheduler
        probe_only = Scheduler("scanboth")
    row = None

    def event(d, name):
        nonlocal row, count
        if name == "DMRG::sweep::iter.eff_ham":
            sweep, offset = divmod(count, 2*n-1)
            bond = int(d._dmrg.me.center)
            if row is not None or bond != (2*n-2-offset if sweep%2 else offset):
                raise ValueError("unexpected sweep order")
            h = d._dmrg.current_multi_eff_ham
            probe = None
            if scheduler and abs(bond-n+1) <= 1:
                if not scheduler.ready:
                    probe = scheduler.prepare(h)
                scheduler.begin(h, scheduler.mode)
            row = dict(sweep=sweep, bond=bond, length=h.diag.total_memory,
                       cpu_start=process_time_ns(), start=monotonic_ns())
            if probe is not None:
                row["initial_check"] = probe
            if mode in ("scanband", "scanxsmm") or (mode == "scanright" and bond == n):
                bridge, _, tuned = backend
                bridge.perf_provider(tuned, 0)
            # block2 0.5.4 reads these fields just after this callback, before eigs.
            if "restart_keep" in cfg:
                solver = d._dmrg
                if solver.davidson_def_max_size != cfg["subspace"]:
                    raise ValueError("unexpected Davidson capacity")
                row["restart_keep"] = solver.davidson_def_min_size
                if row["restart_keep"] != cfg["restart_keep"]:
                    raise ValueError("restart setting changed during a sweep")
        elif name == "DMRG::sweep::iter.eff_ham.end":
            if mode in ("scanband", "scanxsmm", "scanright"):
                bridge, base, _ = backend
                bridge.perf_provider(base, 0)
                row["cumulative_selected"] = selected(bridge)
                if mode == "scanxsmm":
                    row.update(registry(bridge))
            row["end"] = monotonic_ns()
            row["cpu_s"] = (process_time_ns()-row.pop("cpu_start"))*1e-9
            if scheduler and scheduler.queue is not None:
                row["schedule"] = scheduler.end()
                if not row["schedule"]["calls"]:
                    raise ValueError("missed live queue")
            if mode == "probe" and abs(row["bond"]-n+1) <= 1:
                row.update(benchmark(d, d._dmrg.current_multi_eff_ham, row["sweep"]))
            if mode == "xcheck" and abs(row["bond"]-n+1) <= 1:
                row["variants"] = probe_only.check_solved(d._dmrg.current_multi_eff_ham)
            if mode == "reuse" and abs(row["bond"]-n+1) <= 1:
                row.update(perf_reuse.compare(d._dmrg.current_multi_eff_ham,row["sweep"],
                                              row["bond"]-n+1,n,backend))
            if mode in ("kernel", "blas", "band", "xsmm") and abs(row["bond"]-n+1) <= 1:
                from perf_kernel import compare
                row.update(compare(d._dmrg.current_multi_eff_ham, row["sweep"], row["bond"]-n+1,
                                   backend, band=mode == "band", xsmm=mode == "xsmm"))
            print(json.dumps(row, allow_nan=False), file=log, flush=True)
            row = None
            count += 1

    def instrument(d, *args, **kwargs):
        if "PERF_NUMA_MEM" in os.environ:
            if mode != "native" or cfg.get("restart_keep") != 4 or cfg["subspace"] != 16:
                raise ValueError("NUMA control requires a native p16 k4 run")
            from perf_numa import bind_workspaces
            bind_workspaces(int(os.environ["PERF_NUMA_MEM"]))
        d.set_callback(lambda name, level: event(d, name))
        return original(d, *args, **kwargs)

    with (folder/"central.jsonl").open("x") as log, patch.object(paired, "sweep", instrument):
        try:
            yield
        finally:
            if scheduler and scheduler.queue is not None:
                scheduler.end()
            if backend is not None:
                backend[0].perf_provider(backend[1], 0)
    if row is not None or count != (2*n-1)*(len(cfg["dims"])*cfg["sweeps"]+2):
        raise ValueError("incomplete callback coverage")
