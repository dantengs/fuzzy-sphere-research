"""block2 driver: one target state per process.

    python -m fsdmrg.run CONFIG.toml TARGET

S needs the vacuum run first (its final MPS is copied from <scratch_root>/vacuum).
Results: <out>/<TARGET>/results.json (atomic rewrite after every stage); integrals with their
spin-free gate report: <out>/integrals.npz + integrals_report.json.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import socket
import sys
import time
try:
    import tomllib
except ModuleNotFoundError:  # Python < 3.11 (cluster python3.9)
    import tomli as tomllib

import numpy as np

from . import model as M
from . import spinfree as SF
from .block2_ham import make_driver, build_mpo
from .targets import TARGETS, TARGETS_AB
from . import ab as AB

VERSION = "0.2.0"


def atomic_json(path, obj):
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w") as f:
        json.dump(obj, f, indent=1, default=float)
    os.replace(tmp, path)


def op_builders(nm, g):
    return {"H": lambda: M.hamiltonian(nm, g), "L2": lambda: M.l_squared(nm),
            "C2": lambda: M.casimir_sp4(nm), "SB2": lambda: M.su2_segment_square(nm, (1, 3)),
            "SA2": lambda: M.su2_segment_square(nm, (0, 2))}


def operators(nm, g, names):
    builders = op_builders(nm, g)
    out, reports = {}, {}
    for n in names:
        e0, h, gg, rep = SF.to_spinfree(builders[n](), nm, n)
        out[n] = (e0, h, gg)
        reports[n] = rep
    return out, reports


def save_integrals(path, ints, reports, cfg):
    if os.path.exists(path):
        return
    arrs = {}
    for n, (e0, h, g) in ints.items():
        arrs[f"{n}_e0"], arrs[f"{n}_h"], arrs[f"{n}_g"] = np.array(e0), h, g
    arrs["orb_two_lz"] = SF.orbital_two_lz(int(cfg["N"]))
    tmp = f"{path}.{os.getpid()}.tmp.npz"          # unique: six jobs may start together
    np.savez_compressed(tmp, **arrs)
    os.replace(tmp, path)
    sha = hashlib.sha256(open(path, "rb").read()).hexdigest()
    atomic_json(path.replace(".npz", "_report.json"),
                dict(version=VERSION, N=cfg["N"], g=cfg["g"], sha256=sha, gates=reports,
                     mapping="p=2(m-1)+seg, seg A=(1,3), B=(2,4); spin up={1,2}, down={3,4}"))


def mps_files(scratch, tag):
    return [f for f in os.listdir(scratch) if f".{tag}." in f or f.startswith(f"{tag}-")]


def save_tag(d, ket, tag):
    """Persist ket under `tag` (copy) plus its mps_info for load_mps."""
    cp = d.copy_mps(ket, tag=tag)
    cp.info.save_data(os.path.join(d.scratch, f"{tag}-mps_info.bin"))
    return tag


def import_tag(src_scratch, dst_scratch, tag):
    files = mps_files(src_scratch, tag)
    if not files:
        raise FileNotFoundError(f"no MPS files for tag {tag} in {src_scratch}")
    for f in mps_files(dst_scratch, tag):           # drop stale copies (e.g. left by a cancelled job)
        os.remove(os.path.join(dst_scratch, f))
    for f in files:
        shutil.copy2(os.path.join(src_scratch, f), os.path.join(dst_scratch, f))


def linear_extrapolation(stages):
    """E(dw) = E0 + a dw from the last two (or three) stages; returns (E0, |E0-E_last|)."""
    pts = [(s["discarded_weight"], s["energy_physical"]) for s in stages if s.get("discarded_weight") is not None]
    if len(pts) < 2:
        return None
    pts = pts[-3:] if len(pts) >= 3 else pts
    x = np.array([p[0] for p in pts]); y = np.array([p[1] for p in pts])
    a, e0 = np.polyfit(x, y, 1)
    a2, e2 = np.polyfit(x[-2:], y[-2:], 1)
    return dict(E_extrap=float(e0), E_extrap_last2=float(e2), slope=float(a),
                spread=float(abs(e0 - e2)), correction=float(abs(y[-1] - e0)), points=len(pts))


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 2:
        raise SystemExit("usage: python -m fsdmrg.run CONFIG.toml TARGET")
    cfg = tomllib.load(open(argv[0], "rb"))
    name = argv[1]
    scheme = cfg.get("scheme", "su2")
    t = (TARGETS_AB if scheme == "su2xsu2" else TARGETS)[name]
    nm, g = int(cfg["N"]), float(cfg["g"])
    out = os.path.abspath(cfg["out"]); os.makedirs(os.path.join(out, name), exist_ok=True)
    scratch_root = os.path.abspath(cfg["scratch_root"])
    scratch = os.path.join(scratch_root, name); os.makedirs(scratch, exist_ok=True)
    respath = os.path.join(out, name, "results.json")
    nthr = int(cfg.get("n_threads", 8)); smem = int(float(cfg.get("stack_mem_gb", 8)) * (1 << 30))
    pen = {}
    for op, key in t["aux"].items():
        c = float(cfg.get(key, 5.0))
        if c != 0.0:                       # penalty switched off in the config: keep the MPO small
            pen[op] = c
    tb = time.time()
    if scheme == "su2xsu2":
        # ---- SU(2)_A x SU(2)_B: four-flavour operators -> gated generic MPO (fsdmrg/ab.py)
        need = ["H", "L2", "C2"]
        bld = op_builders(nm, g)
        opsF = {k: bld[k]() for k in need}
        d = AB.make_driver(nm, t["twos_a"], t["twos_b"], t["two_lz"], scratch=scratch, n_threads=nthr, stack_mem=smem)
        aux = opsF["H"]
        for op, c in pen.items():
            aux = aux + opsF[op].scaled(c)
        mpo_aux, rep_aux = AB.build_mpo(d, aux, name="aux", return_report=True)
        mpo, reports = {}, {"aux": rep_aux}
        for k in need:
            mpo[k], reports[k] = AB.build_mpo(d, opsF[k], name=k, return_report=True)
        atomic_json(os.path.join(out, "gates_su2xsu2.json"), dict(version=VERSION, N=nm, g=g, gates=reports))
        integ_sha = None
    else:
        # ---- operators and integrals (all gated)
        need = ["H", "L2", "C2", "SB2", "SA2"]
        ints, reports = operators(nm, g, need)
        save_integrals(os.path.join(out, "integrals.npz"), ints, reports, cfg)
        e0, h, gg = ints["H"]
        e0a, ha, ga = e0, h.copy(), gg.copy()
        for op, c in pen.items():
            oe, oh, og = ints[op]
            e0a += c * oe; ha += c * oh; ga += c * og
        d = make_driver(nm, t["twos"], t["two_lz"], scratch=scratch, n_threads=nthr, stack_mem=smem)
        mpo_aux = build_mpo(d, e0a, ha, ga, iprint=1)
        mpo = {k: build_mpo(d, *ints[k]) for k in need}
        integ_sha = hashlib.sha256(open(os.path.join(out, "integrals.npz"), "rb").read()).hexdigest()
    mpo_seconds = time.time() - tb

    proj, weights = [], []
    for p in t["project"]:
        # Always re-import the projected state: block2 may canonicalise a loaded MPS in place, and a
        # copy left in node-local scratch by a cancelled job can be inconsistent (N10 job 5263: MKL
        # DGEMM errors, overlap with the vacuum ~3e-6 while S collapsed onto the vacuum).
        tag = f"{p}_final"
        shared = os.path.join(out, p, "mps_final")
        src = shared if os.path.isdir(shared) and mps_files(shared, tag) else os.path.join(scratch_root, p)
        if os.path.abspath(src) != os.path.abspath(scratch):
            import_tag(src, scratch, tag)
        proj.append(d.load_mps(tag)); weights.append(float(cfg.get("proj_weight", 20.0)))

    dims = [int(x) for x in cfg["bond_dims"]]
    res = dict(version=VERSION, scheme=scheme, N=nm, g=g, target=name,
               twos=t.get("twos"), twos_a=t.get("twos_a"), twos_b=t.get("twos_b"), two_lz=t["two_lz"],
               penalties=pen, projected=t["project"], proj_weights=weights, config=cfg,
               host=socket.gethostname(), stages=[], mpo_seconds=mpo_seconds,
               integrals_sha256=integ_sha)
    if os.path.exists(respath) and cfg.get("resume", True):
        old = json.load(open(respath))
        for k in ("N", "g", "target", "penalties"):
            if old.get(k) != res[k]:
                raise SystemExit(f"resume mismatch in {k}: {old.get(k)} vs {res[k]}")
        res["stages"] = old["stages"]

    done = {s["bond_dim"] for s in res["stages"]}
    ket = None
    if res["stages"]:
        ket = d.load_mps(res["stages"][-1]["mps_tag"])
        ket = d.copy_mps(ket, tag="KET")
    else:
        M0 = int(cfg.get("init_bond_dim", dims[0]))
        mode = cfg.get(f"{name}_init", cfg.get("excited_init", "vacuum")) if proj else "random"
        res["init_mode"] = mode
        if mode == "vacuum":
            # Excited state seeded from the projected state: |vac> + c |random>. A random start
            # at small M fell into a vacuum/stress mixture at N=8 (overlap 0.26, <L2>=0.53).
            rnd = d.get_random_mps(tag="RND0", bond_dim=M0, nroots=1)
            ket = d.get_random_mps(tag="KET", bond_dim=M0, nroots=1)
            d.addition(ket, proj[0], rnd, mpo_a=1.0, mpo_b=float(cfg.get("init_random_weight", 0.3)),
                       n_sweeps=4, bra_bond_dims=[M0] * 4, iprint=0)
        elif mode == "sa2":
            # State-averaged lowest two roots of the auxiliary Hamiltonian, then keep root 1.
            sa = d.get_random_mps(tag="SA", bond_dim=M0, nroots=2)
            nsa = int(cfg.get("sa_sweeps", 8))
            d.dmrg(mpo_aux, sa, n_sweeps=nsa, bond_dims=[M0] * nsa,
                   noises=([1e-5] * 2 + [1e-6] * 2 + [0.0] * nsa)[:nsa], thrds=[1e-8] * nsa, iprint=0)
            ket = d.split_mps(sa, 1, tag="KET")
        else:
            ket = d.get_random_mps(tag="KET", bond_dim=M0, nroots=1)

    nsw0 = int(cfg.get("sweeps_per_stage", 10))
    t2o = cfg.get("twosite_to_onesite")          # e.g. 2: two-site sweeps first, then one-site
    eps = float(cfg.get("reinject_eps", 1e-3))
    for k, Mx in enumerate(dims):
        if Mx in done:
            continue
        final = k == len(dims) - 1
        first = not res["stages"]
        if not first and eps > 0:
            # With U(1)_Lz many small QN sectors vanish when an earlier, smaller bond dimension
            # truncates them, and DMRG noise cannot recreate a sector missing on both sides of a
            # cut (N=6 vacuum stuck 1.4e-4 above ED). Re-seed every sector: fit
            # |ket> + eps |random(M)> into a fresh MPS of the new bond dimension.
            ti = time.time()
            # the random part only has to re-seed lost sectors: a full-M random MPS fills every block
            # and made the first sweep of a stage the memory peak (N10 M>=4000 OOM at 60 GB)
            rdim = int(cfg.get("reinject_rand_dim", min(Mx, max(200, Mx // 8))))
            rnd = d.get_random_mps(tag=f"RND{Mx}", bond_dim=rdim, nroots=1)
            bra = d.get_random_mps(tag=f"KET{Mx}", bond_dim=Mx, nroots=1)
            d.addition(bra, ket, rnd, mpo_a=1.0, mpo_b=eps, n_sweeps=4, bra_bond_dims=[Mx] * 4, iprint=0)
            ket = bra
            reinject_seconds = time.time() - ti
        else:
            reinject_seconds = 0.0
        nsw = int(cfg.get("final_sweeps", nsw0)) if final else nsw0
        noises = [float(x) for x in cfg.get("first_noises" if first else "later_noises",
                                           [1e-5, 1e-5, 1e-6, 1e-6, 0.0] if first else [1e-7, 0.0])]
        noises = (noises + [0.0] * nsw)[:nsw]
        thrd = float(cfg.get("final_davidson_thrd" if final else "davidson_thrd", 1e-10 if final else 1e-8))
        tol = float(cfg.get("final_tol" if final else "stage_tol", 1e-9 if final else 1e-6))
        ts = time.time()
        E = d.dmrg(mpo_aux, ket, n_sweeps=nsw, bond_dims=[Mx] * nsw, noises=noises, thrds=[thrd] * nsw,
                   tol=tol, iprint=int(cfg.get("iprint", 1)),
                   twosite_to_onesite=(int(t2o) if t2o is not None and nsw > int(t2o) else None),
                   dav_def_max_size=int(cfg.get("dav_max_size", 50)), lowmem_noise=bool(cfg.get("lowmem_noise", False)),
                   proj_mpss=proj or None, proj_weights=weights or None)
        dmrg_seconds = time.time() - ts
        if ket.dot == 1:                  # after one-site sweeps: back to two-site form for re-injection
            ket = d.adjust_mps(ket, dot=2)[0]
        me = getattr(d, "_dmrg", None)
        dws = [float(x) for x in me.discarded_weights] if me is not None else []
        sweep_E = [float(x[0]) if hasattr(x, "__len__") else float(x) for x in me.energies] if me is not None else []
        tm = time.time()
        vals = {kk: float(d.expectation(ket, mpo[kk], ket)) for kk in need}
        meas_seconds = time.time() - tm
        tag = save_tag(d, ket, f"{name}_M{Mx}")
        stage = dict(bond_dim=Mx, bond_dim_used=int(ket.info.get_max_bond_dimension()), energy_aux=float(E),
                     energy_physical=vals["H"], L2=vals["L2"], C2=vals["C2"], SB2=vals.get("SB2"), SA2=vals.get("SA2"),
                     discarded_weight=max(dws) if dws else None, sweep_energies=sweep_E,
                     n_sweeps=len(sweep_E), n_sweeps_max=nsw, twosite_to_onesite=t2o, noises=noises, davidson_thrd=thrd, tol=tol,
                     dmrg_seconds=dmrg_seconds, measure_seconds=meas_seconds, mps_tag=tag,
                     reinject_eps=eps if reinject_seconds else 0.0, reinject_seconds=reinject_seconds,
                     finished=time.strftime("%Y-%m-%dT%H:%M:%S"))
        if proj:
            stage["proj_overlaps"] = [abs(float(d.expectation(p, d.get_identity_mpo(), ket))) for p in proj]
        res["stages"].append(stage)
        res["extrapolation"] = linear_extrapolation(res["stages"])
        atomic_json(respath, res)
        print("STAGE", json.dumps({k: v for k, v in stage.items() if k != "sweep_energies"}, default=float), flush=True)

    save_tag(d, ket, f"{name}_final")
    # Export the final MPS to the shared output dir, so node-local scratch can be used and a
    # later job on another node (S needs vacuum_final) can import it.
    shared = os.path.join(out, name, "mps_final")
    os.makedirs(shared, exist_ok=True)
    for f in mps_files(scratch, f"{name}_final"):
        shutil.copy2(os.path.join(scratch, f), os.path.join(shared, f))
    res["final_mps_dir"] = shared
    res["status"] = "computed"
    atomic_json(respath, res)


if __name__ == "__main__":
    main()
