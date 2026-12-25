"""v0.3.0. One shared-basis pair OR one current per process. No reference inputs."""
import json
import resource
import sys
import time
from pathlib import Path

import numpy as np
import psutil
from scipy.linalg import eigh

from . import ab, checkpoint
from .run import atomic_json, op_builders
from .targets import TARGETS_AB
from .verify_state import verify


def phase_mark():
    rss = psutil.Process().memory_info().rss // 1024
    return [time.monotonic_ns(), resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, rss]


def matrix(d, states, op):
    return np.array([[float(d.expectation(b, op, k)) for k in states] for b in states])


def measure(d, ket, ops, nm, g, current, penalties, final):
    states = ([d.copy_mps(ket, tag="JJ")] if current else
              [d.split_mps(ket, i, tag=f"R{i}") for i in range(2)])
    for state in states:
        d.adjust_mps(state, dot=1)
    mats = {k: matrix(d, states, op) for k, op in ops.items()}
    G, H = mats["G"], mats["H"]
    skew = max(np.max(np.abs(m - m.T)) for m in mats.values())
    if skew > 1e-8 or np.linalg.eigvalsh(G).min() < 1e-7:
        raise ValueError("non-Hermitian measurement or rank loss")
    energy, coeff = eigh(H, G)
    labels = {k: np.diag(coeff.T @ mats[k] @ coeff) for k in ("C2", "L2")}
    result = dict(energies=energy.tolist(), **{k:v.tolist() for k,v in labels.items()},
                  matrices={k:v.tolist() for k,v in mats.items()}, coeff=coeff.tolist(),
                  skew=float(skew), gram_error=float(np.max(np.abs(G - np.eye(len(G))))))
    if not current:
        aux = H + sum(penalties[k]*mats[k] for k in penalties)
        result["max_aux_ritz"] = float(eigh(aux, G, eigvals_only=True)[-1])
        result["sector_floor"] = (2*nm-1)*(2-2*g) + 2*min(penalties.values())
        result["leakage_bound"] = ((labels["C2"]+labels["L2"])/2).tolist()
    if final:
        result["checks"] = verify(d, states, coeff, nm, g, current)
    return result


def sweep(d, ket, aux, cfg, m, noises, *, per_block=1, decomp_type=None):
    """Optional single-root diagnostic overrides. Defaults preserve the frozen solver."""
    ns = len(noises)
    keep = cfg.get("keep_one", False)
    restart = cfg.get("restart_keep")
    if restart is not None and (not keep or getattr(ket, "nroots", 1) != 2
                                or type(restart) is not int or not 2 <= restart < cfg["subspace"]):
        raise ValueError("restart_keep requires a KeepOne pair and 2 <= keep < subspace")
    if per_block != 1 or decomp_type is not None:
        if not keep or getattr(ket, "nroots", 1) != 1 or per_block not in (1, 2):
            raise ValueError("diagnostic overrides require single-root KeepOne")
        if decomp_type is not None and (decomp_type != "SVD" or any(noises)):
            raise ValueError("diagnostic SVD requires a zero-noise stage")
    d.dmrg(aux, ket, n_sweeps=-1 if keep else ns, bond_dims=[m]*ns, noises=noises, tol=0.,
           thrds=[cfg["threshold"]]*ns, dav_def_max_size=cfg["subspace"],
           lowmem_noise=cfg["lowmem_noise"], midmem_noise=cfg.get("midmem_noise", False),
           iprint=2, store_wfn_spectra=False,
           decomp_type=decomp_type)
    solver = d._dmrg
    if keep:
        # pyblock2 0.5.4 returns after setup for -1. Continue its serial, two-site
        # path here because the driver does not expose this native truncation flag.
        flag = d.bw.b.TruncationTypes.KeepOne
        solver.trunc_type = solver.trunc_type | (flag if per_block == 1 else flag * per_block)
        if restart is not None:
            # Retain more Ritz vectors on restart without enlarging the allocation.
            if solver.davidson_def_max_size != cfg["subspace"]:
                raise ValueError("unexpected Davidson capacity")
            solver.davidson_def_min_size = restart
            if solver.davidson_def_min_size != restart:
                raise ValueError("restart setting did not take effect")
        solver.me.init_environments(True)
        solver.solve(ns, ket.center == 0, 0., 0)
        if d.clean_scratch:
            solver.me.remove_partition_files()
        ket.info.bond_dim = max(ket.info.bond_dim, m, ket.info.get_max_bond_dimension())
    return solver


def sweep_plan(cfg):
    """Even sweep counts return the shared object to the same boundary."""
    for i, m in enumerate(cfg["dims"]):
        noises = [0.] * cfg["sweeps"]
        noises[:2] = cfg["noises"] if i == 0 else [cfg["later_noise"], 0.]
        yield m, noises, False
    yield cfg["dims"][-1], [0., 0.], True


def solve(cfg, target, folder, scratch, freeze_id, mode, *, diagnostic=None):
    if target not in ("pair", "current") or mode not in ("full", "prefix", "resume"):
        raise ValueError("unknown target or mode")
    nm, g = cfg["N"], cfg["g"]
    deferred = cfg.get("verification") == "sealed_checkpoint"
    if nm not in (4, 5, 6, 7, 8, 10, 12) or g < 0 or deferred != (nm > 8):
        raise ValueError("N=4..8 use inline Fock checks, N=10,12 require sealed validation")
    current = target == "current"
    sector = TARGETS_AB["current" if current else "vacuum"]
    nr = 1 if current else 2
    seed = cfg["seed"] + int(current)
    identity = dict(version="0.3.0", freeze_id=freeze_id, target=target, config=cfg,
                    sector=[sector[k] for k in ("twos_a", "twos_b", "two_lz")], seed=seed)
    d = ab.make_driver(nm, *identity["sector"], scratch=str(scratch),
                       n_threads=cfg["threads"], stack_mem=cfg["stack_gib"] << 30,
                       n_mkl_threads=cfg.get("n_mkl_threads", 1))
    if "n_mkl_threads" in cfg:
        print(d.bw.b.Global.threading, flush=True)
    d.bw.b.Random.rand_seed(seed)
    builders = op_builders(nm, g)
    ops = {k: builders[k]() for k in ("H", "C2", "L2")}
    penalties = {} if current else cfg["penalties"]
    if not current:
        ops["aux"] = ops["H"]
        for key, value in penalties.items():
            ops["aux"] = ops["aux"] + ops[key].scaled(value)
    mpo, gates = {}, {}
    for name, op in ops.items():
        mpo[name], gates[name] = ab.build_mpo(d, op, name=name, return_report=True)
    aux = mpo["H"] if current else mpo.pop("aux")
    mpo["G"] = d.get_identity_mpo()
    cp = folder / "checkpoints"
    if mode == "resume":
        ket, progress = checkpoint.restore(d, cp, identity, nr)
        if ket is None:
            raise ValueError("resume requires a completed generation")
        records = progress["records"]
    else:
        if cp.exists():
            raise FileExistsError("fresh solve requires clean checkpoint directory")
        records = []
        ket = d.get_random_mps(tag="KET", bond_dim=cfg["dims"][0], nroots=nr,
                               full_fci=cfg["full_fci"], dot=2)
    if not current and (ket.nroots != 2 or list(ket.weights) != [0.5, 0.5]
                        or list(ket.info.targets) != [d.target]):
        raise ValueError("wrong roots, weights or symmetry")
    if diagnostic is not None:
        if (mode != "resume" or not current or nm != 8 or len(records) != 1
                or diagnostic not in ("control", "keep2", "svd")):
            raise ValueError("expected an open N8 current diagnostic from the first stage")
        # Descendants must never be accepted as checkpoints of the source run.
        identity["open_diagnostic"] = diagnostic
        identity["parent_freeze_id"] = identity["freeze_id"]
        identity["freeze_id"] = None
    for i, (m, noises, final) in enumerate(sweep_plan(cfg)):
        if i < len(records):
            continue
        d.bw.b.Random.rand_seed(seed + 100*i + 10)
        ns = len(noises)
        before = phase_mark()
        start = time.monotonic()
        solver = sweep(d, ket, aux, cfg, m, noises, per_block=2 if diagnostic == "keep2" else 1,
                       decomp_type="SVD" if final and diagnostic == "svd" else None)
        elapsed = time.monotonic() - start
        after = phase_mark()
        energies = [list(row) for row in solver.energies]
        if len(energies) != ns or any(len(row) != nr for row in energies):
            raise ValueError("incomplete DMRG sweeps")
        start = time.monotonic()
        rec = measure(d, ket, mpo, nm, g, current, penalties, final and not deferred)
        rec["phase_marks"] = [before, after, phase_mark()]
        rec.update(M=m, used=int(ket.info.get_max_bond_dimension()), noises=noises,
                   right_blocks=[int(ket.info.right_dims[j].n) for j in range(ket.dot, ket.n_sites)],
                   aux_sweeps=energies, discarded=list(solver.discarded_weights),
                   last_sweep_sizes={k:int(getattr(solver, "sweep_max_"+k+"_size"))
                                     for k in ("eff_ham", "eff_wfn", "pket")},
                   dmrg_s=elapsed, measure_s=time.monotonic()-start,
                   rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        # A previous solver holds its MovingEnvironment. Drop both references
        # before constructing the next one, without touching the shared MPS.
        if deferred:
            d._dmrg = None
            del solver
        records.append(rec)
        checkpoint.save(d, ket, cp, identity, {"records":records})
        if mode == "prefix":
            return
    result = dict(**identity, gates=gates, records=records, resumed=(mode=="resume"))
    if deferred:
        result["verification_pending"] = True
    atomic_json(str(folder/"result.json"), result)


if __name__ == "__main__":
    path, target, folder, scratch, freeze_id, mode = sys.argv[1:]
    Path(scratch).mkdir(parents=True, exist_ok=False)
    solve(json.loads(Path(path).read_text()), target, Path(folder), Path(scratch), freeze_id, mode)
