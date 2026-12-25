"""OPE coefficients from finished DMRG states, in the Tcc ope3 conventions (see ope_defs.py).

    python -m fsdmrg.ope CONFIG [OPS_DIR or ""] [REFERENCE_CSV]

States (S=0, Lz=0 sector): vacuum, S, phi00, T00 (phase 1) and stress00 (phase 2, optional).
Operators: n0 (built here) and the Tcc-exported Terms ops/<stem>_N<N>.txt (ope_defs.OP_FILES):
Q_G (tensor insertion), gamma2 rank 0/2, singlet candidates (density^2, pair^2) rank 0/2.
Elements whose state or operator file is missing are skipped (and so are the channels needing them).
Writes <out>/ope/ope.json.
"""
from __future__ import annotations

import csv
import json
import os
import sys
import time

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

from . import opio, ope_defs as D, spinfree as SF
from .block2_ham import make_driver, build_mpo
from . import ab as AB
from .run import import_tag, mps_files, atomic_json

STATES = {"vac": "vacuum", "S": "S", "phi": "phi00", "T": "T00", "stress": "stress00"}


def read_ref(path):
    return {r["channel"]: float(r["value"]) for r in csv.DictReader(l for l in open(path) if not l.startswith("#"))
            if r.get("basis") == "raw"}


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    cfg = tomllib.load(open(argv[0], "rb"))
    nm = int(cfg["N"])
    opsdir = argv[1] if len(argv) > 1 and argv[1] else os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "ops")
    ref_csv = argv[2] if len(argv) > 2 else None
    out = os.path.abspath(cfg["out"])
    scratch = os.path.join(os.path.abspath(cfg["scratch_root"]), "ope")
    os.makedirs(scratch, exist_ok=True); os.makedirs(os.path.join(out, "ope"), exist_ok=True)
    t_start = time.time()

    scheme = cfg.get("scheme", "su2")
    kw = dict(scratch=scratch, n_threads=int(cfg.get("n_threads", 8)),
              stack_mem=int(float(cfg.get("stack_mem_gb", 8)) * (1 << 30)))
    d = AB.make_driver(nm, 0, 0, 0, **kw) if scheme == "su2xsu2" else make_driver(nm, 0, 0, **kw)

    mps, bond = {}, {}
    for key, t in STATES.items():
        tag = f"{t}_final"
        if True:                                         # always fresh copies (see run.py)
            shared = os.path.join(out, t, "mps_final")
            src = shared if os.path.isdir(shared) and mps_files(shared, tag) else os.path.join(cfg["scratch_root"], t)
            try:
                import_tag(src, scratch, tag)
            except Exception as e:                       # noqa: BLE001
                if key in ("vac", "S", "phi", "T"):
                    raise
                print(f"OPE: state {t} unavailable ({e}); phase-2 stress channels skipped")
                continue
        mps[key] = d.load_mps(tag)
        rj = os.path.join(out, t, "results.json")
        bond[key] = json.load(open(rj))["stages"][-1]["bond_dim"] if os.path.exists(rj) else None

    elements = [e for e in D.ELEMENTS_P1 + D.ELEMENTS_P2 if e[0] in mps and e[2] in mps]
    need_ops = sorted({o for _, o, _ in elements})
    reports, mpo, files = {}, {}, {}
    for name in need_ops:
        if name == "n0":
            op = D.n0_op(nm)
        else:
            f = os.path.join(opsdir, f"{D.OP_FILES[name]}_N{nm}.txt")
            if not os.path.exists(f):
                print(f"OPE: operator file {f} missing; elements with {name} skipped")
                continue
            op = opio.read_terms(f); files[name] = f
        if scheme == "su2xsu2":
            mpo[name], reports[name] = AB.build_mpo(d, op, name=name, return_report=True)
        else:
            e0, h, g, rep = SF.to_spinfree(op, nm, name)
            reports[name] = rep
            mpo[name] = build_mpo(d, e0, h, g)
    elements = [e for e in elements if e[1] in mpo]

    t0 = time.time()
    amp = {}
    for (b, o, k) in elements:
        amp[(b, o, k)] = float(d.expectation(mps[b], mpo[o], mps[k]))
    coeff = D.coefficients(amp)
    res = dict(N=nm, g=cfg["g"], scheme=scheme, operator_files=files, gates=reports, seconds_expectation=time.time() - t0,
               seconds_total=time.time() - t_start,
               amplitudes={f"<{b}|{o}|{k}>": v for (b, o, k), v in amp.items()}, coefficients=coeff, bond_dims=bond)
    if ref_csv:
        ref = read_ref(ref_csv)
        res["reference_csv"] = os.path.abspath(ref_csv)
        res["reference"] = {k: ref.get(k) for k in coeff}
        res["difference"] = {k: coeff[k] - ref[k] for k in coeff if k in ref}
    atomic_json(os.path.join(out, "ope", "ope.json"), res)
    for k, v in coeff.items():
        r = res.get("reference", {}).get(k)
        print(f"{k:26s} {v:+.10f}" + (f"   Tcc {r:+.10f}  diff {v - r:+.2e}" if r is not None else ""))
    print(f"OPE_DONE elements={len(amp)} seconds={res['seconds_total']:.1f}")


if __name__ == "__main__":
    main()
