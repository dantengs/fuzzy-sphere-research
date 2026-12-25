"""Zero-communication multi-GPU chain parallelism for the native CUDA engine.

The production chains are independent: every chain owns a Philox stream keyed by
its *global* chain index (``Config.chain_offset`` + lane) and all statistics are
per chain. A K-device run therefore splits ``[0, chains)`` into K contiguous
ranges, runs each range in its own worker process (one process per device,
``spawn`` start method, ``CUDA_VISIBLE_DEVICES`` fixed before the CUDA runtime is
initialised in the worker), sends back the undecoded per-chunk outputs, merges
them in global chain order, and reuses the single-device summary path. With the
same seed, Philox streams are partition independent. Cross-batch arithmetic
equivalence is tested separately from lossless host assembly.

Failures are fail-closed: the first worker exception or abnormal worker exit
terminates the remaining workers and is re-raised in the caller.

Scripts that call this module must guard their entry point with
``if __name__ == "__main__":`` (``spawn`` re-imports the main module).
"""
import builtins
import multiprocessing as mp
import os
import traceback
from threading import Lock
from multiprocessing.connection import wait
from time import perf_counter

import numpy as np

__all__ = ["run_cuda_gpu_multi", "run_raw_multi", "partition_chains", "WorkerError"]

_ENV = "CUDA_VISIBLE_DEVICES"
_spawn_lock = Lock()


class WorkerError(RuntimeError):
    """A worker died without reporting a Python exception."""


def partition_chains(chains, parts):
    """Contiguous balanced global chain ranges; the first ``chains % parts`` get one more."""
    chains, parts = int(chains), int(parts)
    if parts < 1 or chains < parts:
        raise ValueError("need at least one chain per device")
    base, extra = divmod(chains, parts)
    bounds = np.cumsum([0] + [base + (i < extra) for i in range(parts)])
    return [(int(a), int(b)) for a, b in zip(bounds[:-1], bounds[1:])]


def _ordinal(device):
    if isinstance(device, (bool, np.bool_)):
        raise ValueError("invalid CUDA device")
    if isinstance(device, (int, np.integer)):
        k = int(device)
    else:
        name = str(device)
        if name == "cuda":
            k = 0
        elif name.startswith("cuda:") and name[5:].isdigit():
            k = int(name[5:])
        elif name.isdigit():
            k = int(name)
        else:
            raise ValueError(f"the CUDA engine requires a CUDA device, got {device!r}")
    if k < 0:
        raise ValueError("invalid CUDA device")
    return k


def _visible(ordinal, parent_visible):
    """CUDA_VISIBLE_DEVICES value that exposes the caller's device ``ordinal`` as device 0."""
    if parent_visible is None:
        return str(ordinal)
    entries = [e.strip() for e in parent_visible.split(",")]
    if ordinal >= len(entries) or any(token in ('', '-1') for token in entries[:ordinal+1]):
        raise ValueError(f"device cuda:{ordinal} is not visible ({_ENV}={parent_visible!r})")
    return entries[ordinal]


def _worker(rank, job, conn):
    """Worker body. Sends ("ok", payload) or ("err", (type, message, traceback))."""
    try:
        if os.environ.get(_ENV) != job["visible"]:
            raise RuntimeError(f"worker {_ENV} mismatch: {os.environ.get(_ENV)!r} != {job['visible']!r}")
        fault = job.get("fault")
        if fault and fault.get("rank") == rank and fault.get("when", "start") == "start":
            if fault["mode"] == "exit":
                os._exit(int(fault.get("code", 17)))
            raise FloatingPointError(f"injected worker fault (rank {rank})")
        t0 = perf_counter()
        from .wrapper import CudaEngine
        e = job["engine"]
        engine = CudaEngine(e["n"], e["g"], e["dt"], avg_spatial=e["avg_spatial"],
                            bridge_theta0=e["bridge_theta0"], device=0, operators=e.get("operators"))
        t1 = perf_counter()
        r = job["run"]
        part = engine._run(*r["args"], higher_order=r["higher_order"], chain_range=job["chain_range"],
                           raw=True, anchor_grid_step=r.get("anchor_grid_step"),
                           device_workers=job.get("device_workers",1),ope_operators=r.get("ope_operators"),
                           ope_triples=r.get("ope_triples"),store_raw_ope=r.get("store_raw_ope",False))
        t2 = perf_counter()
        if fault and fault.get("rank") == rank and fault.get("when") == "after":
            if fault["mode"] == "exit":
                os._exit(int(fault.get("code", 17)))
            raise FloatingPointError(f"injected worker fault after run (rank {rank})")
        diag = np.stack([c["diagnostics"] for c in part["chunks"]])
        part["worker"] = dict(
            rank=rank, device=job["device"], visible_device=job["visible"], pid=os.getpid(),
            device_name=engine.info.name.decode(), chain_start=job["chain_range"][0],
            chain_stop=job["chain_range"][1], chunk_chains=int(part["chunk"]),
            engine_init_seconds=t1 - t0, run_seconds=t2 - t1,
            gpu_slice_seconds=float(diag[:, 0].sum()) / 1e3, gpu_correlator_seconds=float(diag[:, 1].sum()) / 1e3,
            peak_cuda_mem_mib=float(diag[:, 4].max()) / 1024**2)
        conn.send(("ok", part))
    except BaseException as exc:  # report everything, including KeyboardInterrupt
        try:
            conn.send(("err", (type(exc).__name__, str(exc), traceback.format_exc())))
        except Exception:
            pass
        raise SystemExit(1)
    finally:
        conn.close()


def _raise_worker(rank, job, kind, message, tb):
    where = f"[cuda_gpu worker rank {rank} device cuda:{job['device']} chains {job['chain_range'][0]}:{job['chain_range'][1]}]"
    cls = getattr(builtins, kind, None)
    if not (isinstance(cls, type) and issubclass(cls, Exception)):
        cls = WorkerError
    try:
        err = cls(f"{where} {kind}: {message}")
    except Exception:
        err = WorkerError(f"{where} {kind}: {message}")
    raise err from WorkerError("worker traceback:\n" + tb)


def _start(jobs):
    ctx = mp.get_context("spawn")
    procs, conns = [], []
    saved = os.environ.get(_ENV)
    try:
        for rank, job in enumerate(jobs):
            recv, send = ctx.Pipe(duplex=False)
            p = ctx.Process(target=_worker, args=(rank, job, send), daemon=True,
                            name=f"dqcuda-worker-{rank}")
            os.environ[_ENV] = job["visible"]  # inherited by the spawned interpreter at exec
            try:
                p.start()
            except BaseException:
                recv.close()
                raise
            finally:
                send.close()
                if saved is None:
                    os.environ.pop(_ENV, None)
                else:
                    os.environ[_ENV] = saved
            procs.append(p)
            conns.append(recv)
    except BaseException:
        for p in procs:
            p.terminate()
        for p in procs:
            p.join(5.)
            if p.is_alive():
                p.kill()
                p.join()
            p.close()
        for conn in conns:
            conn.close()
        raise
    return procs, conns


def _launch(jobs, timeout=None):
    """Collect reports in rank order and reap every successfully started child."""
    if timeout is not None and (not np.isfinite(timeout) or timeout <= 0):
        raise ValueError('timeout must be finite and positive')
    deadline = None if timeout is None else perf_counter() + float(timeout)
    with _spawn_lock:
        procs, conns = _start(jobs)
    results = [None] * len(jobs)
    ok = False
    try:
        pending = set(range(len(jobs)))
        while pending:
            waitables = {}
            for rank in pending:
                waitables[conns[rank]] = rank
                waitables[procs[rank].sentinel] = rank
            left = None if deadline is None else max(0., deadline - perf_counter())
            ready = wait(list(waitables), timeout=left)
            if not ready:
                raise TimeoutError(f"cuda_gpu workers {sorted(pending)} exceeded {timeout} s")
            for obj in ready:
                rank = waitables[obj]
                if rank not in pending:
                    continue
                conn = conns[rank]
                if obj is not conn and not conn.poll():
                    procs[rank].join(1.)
                    raise WorkerError(
                        f"[cuda_gpu worker rank {rank} device cuda:{jobs[rank]['device']}] exited with code "
                        f"{procs[rank].exitcode} before reporting a result")
                try:
                    status, payload = conn.recv()
                except EOFError:
                    procs[rank].join(1.)
                    raise WorkerError(
                        f"[cuda_gpu worker rank {rank} device cuda:{jobs[rank]['device']}] closed its pipe "
                        f"(exit code {procs[rank].exitcode}) before reporting a result") from None
                if status != "ok":
                    _raise_worker(rank, jobs[rank], *payload)
                results[rank] = payload
                pending.discard(rank)
        for rank, proc in enumerate(procs):
            proc.join(None if deadline is None else max(0., deadline - perf_counter()))
            if proc.is_alive():
                raise TimeoutError(f'worker rank {rank} did not exit after its report')
            if proc.exitcode != 0:
                raise WorkerError(f'worker rank {rank} exited with code {proc.exitcode} after reporting')
        ok = True
    finally:
        for p in procs:
            if not ok and p.is_alive():
                p.terminate()
        for p in procs:
            p.join(None if ok else 5.)
            if p.is_alive():
                p.kill()
                p.join()
            p.close()
        for c in conns:
            c.close()
    return results


def _jobs(n, g, dt, avg_spatial, bridge_theta0, run_args, higher_order, chains, devices, fault=None,
          operators=None, anchor_grid_step=None):
    devices = list(devices)
    if not devices:
        raise ValueError("devices must name at least one CUDA device")
    ordinals = [_ordinal(d) for d in devices]
    with _spawn_lock:
        parent_visible = os.environ.get(_ENV)
    visible = [_visible(k, parent_visible) for k in ordinals]
    ranges = partition_chains(chains, len(devices))
    engine = dict(n=n, g=float(g), dt=float(dt), avg_spatial=bool(avg_spatial), bridge_theta0=float(bridge_theta0))
    engine["operators"] = operators
    run = dict(args=tuple(run_args), higher_order=bool(higher_order), anchor_grid_step=anchor_grid_step)
    return [dict(device=k, visible=v, device_workers=visible.count(v), chain_range=cr,
                 engine=engine, run=run, fault=fault)
            for k, v, cr in zip(ordinals, visible, ranges)]


def run_raw_multi(n, g, dt, run_args, *, devices, avg_spatial=True, bridge_theta0=.9,
                  higher_order=False, timeout=None, _fault=None, operators=None, anchor_grid_step=None,
                  ope_operators=None, ope_triples=None, store_raw_ope=False):
    """Multi-process analogue of ``CudaEngine._run(*run_args)`` (production, tapes=None).

    ``run_args`` is the positional tuple ``(length, chains, warmup, sweeps, step, method,
    bridge_weight, tune, tau_steps, n_anchors, min_buffer, every, offset, chunk_chains,
    seed, None)``. Returns ``(assembled_result, worker_metadata)``.
    """
    from .wrapper import _assemble, _int
    run_args = tuple(run_args)
    if len(run_args) != 16 or run_args[15] is not None:
        raise ValueError("run_raw_multi supports production runs only (tapes=None)")
    length, chains = _int("slices", run_args[0], 2), _int("chains", run_args[1], 1)
    n_anchors, min_buffer = _int("n_anchors", run_args[9], 1), _int("min_buffer", run_args[10], 0)
    plan = None
    if operators is not None:
        from cpp_cpu.wrapper import CompiledPlan
        plan = CompiledPlan(n, operators, avg_spatial)
        operators = plan.operators
    triple_plan = None
    if ope_operators is not None or ope_triples is not None:
        from .ope_output import compile_triple_plan, joint_pair_plan, joint_geometry
        if ope_operators is None or ope_triples is None:
            raise ValueError("supply both ope_operators and ope_triples")
        triple_plan = compile_triple_plan(n,ope_operators)
        plan = joint_pair_plan(n,avg_spatial,plan,triple_plan,higher_order)
        operators = plan.operators
        ope_triples,_,_ = joint_geometry(ope_triples,length,[])
    jobs = _jobs(n, g, dt, avg_spatial, bridge_theta0, run_args, higher_order, chains, devices,
                 _fault, operators, anchor_grid_step)
    if triple_plan is not None:
        for job in jobs:
            job["run"].update(ope_operators=triple_plan.specs,ope_triples=ope_triples,
                              store_raw_ope=store_raw_ope)
    parts = _launch(jobs, timeout)
    workers = [p.pop("worker") for p in parts]
    r = _assemble(int(n), float(dt), length, n_anchors, min_buffer,
                  bool(higher_order) and plan is None, False, parts, plan=plan,triple_plan=triple_plan)
    return r, workers


def run_cuda_gpu_multi(n, g, theta, slices, warmup, sweeps, chains, seed=0, step=.5, method="pcn",
                       stabilization="full_qr", devices=(0,), chunk_chains=None, angular=False,
                       multipoles=True, correlator_tau_steps=None, measure_every=1, measure_offset=0,
                       n_anchors=1, min_buffer=0, avg_spatial=True, auto_tune_step=True,
                       bridge_weight=0., bridge_theta0=.9, verify_j=True, higher_order=False,
                       timeout=None, _fault=None, operators=None, anchor_grid_step=None, _return_raw=False,
                       ope_operators=None, ope_triples=None, store_raw_ope=False):
    """``run_cuda_gpu`` over several devices with globally ordered outputs.

    ``chunk_chains`` bounds each worker's chunk. Extra key ``multi_gpu`` holds per-device
    timing (worker run wall, GPU slice/correlator time from CUDA events) and aggregate
    chain-sweep rates. ``slice_update_ms_per_chain`` is the summed device time per chain.
    """
    from .wrapper import _production_args, _production_summary
    start = perf_counter()
    slices, chains, warmup, sweeps, seed, dt = _production_args(
        stabilization, verify_j, slices, chains, warmup, sweeps, seed, theta)
    run_args = (slices, chains, warmup, sweeps, step, method, bridge_weight, auto_tune_step,
                correlator_tau_steps, n_anchors, min_buffer, measure_every, measure_offset,
                chunk_chains, seed, None)
    t_launch = perf_counter()
    r, workers = run_raw_multi(n, g, dt, run_args, devices=devices, avg_spatial=avg_spatial,
                               bridge_theta0=bridge_theta0, higher_order=higher_order,
                               timeout=timeout, _fault=_fault, operators=operators,
                               anchor_grid_step=anchor_grid_step,ope_operators=ope_operators,
                               ope_triples=ope_triples,store_raw_ope=store_raw_ope)
    t_merged = perf_counter()
    names = list(dict.fromkeys(w["device_name"] for w in workers))
    out = _production_summary(
        r, start, n=n, g=g, theta=theta, dt=dt, slices=slices, warmup=warmup, sweeps=sweeps,
        chains=chains, method=method, stabilization=stabilization, seed=seed, step=step,
        bridge_weight=bridge_weight, bridge_theta0=bridge_theta0, n_anchors=n_anchors,
        min_buffer=min_buffer, device=",".join(f"cuda:{w['device']}" for w in workers),
        device_name=" | ".join(names), angular=angular, multipoles=multipoles)
    total = warmup + sweeps
    for w in workers:
        c = w["chain_stop"] - w["chain_start"]
        w["chains"] = c
        w["ch_sw_per_s_incl_warmup"] = c * total / w["run_seconds"]
        w["ch_sw_per_s_retained"] = c * sweeps / w["run_seconds"]
    wall = out["wall_seconds"]
    out["multi_gpu"] = dict(
        devices=[w["device"] for w in workers], workers=workers, start_method="spawn",
        launch_to_merge_seconds=t_merged - t_launch,
        aggregate_ch_sw_per_s_incl_warmup=chains * total / wall,
        aggregate_ch_sw_per_s_retained=chains * sweeps / wall,
        slowest_worker_run_seconds=max(w["run_seconds"] for w in workers))
    return (out, r) if _return_raw else out
