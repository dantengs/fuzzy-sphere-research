"""Exact-diagonalisation check of the Tcc OPE conventions (independent of block2).

    python tests/ope_ed_check.py N g [REFERENCE_CSV]
Fock ED in the sector (Ne=2N, Lz=0, Q13=Q24=0); degenerate multiplets are resolved by C2, L2 and S_A^2.
States: vac, S (2nd C2=0), phi (C2=2), T (C2=5) with L=0, and stress = lowest C2=0, L=2 (its Lz=0 component).
Operators from ops/*_N<N>.txt (exported from Tcc by scripts/export_qg.jl and scripts/export_ope2.jl).
"""
import csv
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from fsdmrg import model as M, ed, opio, ope_defs as D  # noqa: E402


def read_ref(path):
    return {r["channel"]: float(r["value"]) for r in csv.DictReader(l for l in open(path) if not l.startswith("#"))
            if r.get("basis") == "raw"}


def main():
    nm = int(sys.argv[1]); g = float(sys.argv[2])
    ref = read_ref(sys.argv[3]) if len(sys.argv) > 3 else {}
    ops = {"H": M.hamiltonian(nm, g), "L2": M.l_squared(nm), "C2": M.casimir_sp4(nm),
           "SA2": M.su2_segment_square(nm, (0, 2)), "n0": D.n0_op(nm)}
    for k, stem in D.OP_FILES.items():
        f = os.path.join(ROOT, "ops", f"{stem}_N{nm}.txt")
        if os.path.exists(f):
            ops[k] = opio.read_terms(f)
    st = ed.sector_states(nm, (2 * nm, 0, 0, 0))
    mats = {k: ed.matrix(o, st) for k, o in ops.items()}
    e, v = ed.lowest(mats["H"], 80)
    X = mats["C2"] + 0.37 * mats["L2"] + 0.11 * mats["SA2"]
    lab, i = [], 0
    while i < len(e):
        j = i
        while j + 1 < len(e) and abs(e[j + 1] - e[i]) < 1e-8:
            j += 1
        blk = v[:, i:j + 1]
        w, u = np.linalg.eigh(blk.T @ (X @ blk))
        for k in range(u.shape[1]):
            x = blk @ u[:, k]
            lab.append(dict(E=e[i], x=x, C2=x @ mats["C2"] @ x, L2=x @ mats["L2"] @ x, SA2=x @ mats["SA2"] @ x))
        i = j + 1

    def pick(c2, l2=0.0, ordinal=1):
        h = [s for s in lab if abs(s["C2"] - c2) < 1e-6 and abs(s["L2"] - l2) < 1e-6 and abs(s["SA2"]) < 1e-6]
        return h[ordinal - 1]
    S_ = {"vac": pick(0), "S": pick(0, 0, 2), "phi": pick(2), "T": pick(5), "stress": pick(0, 6.0)}
    a = {}
    for (b, o, k) in D.ELEMENTS_P1 + D.ELEMENTS_P2:
        if o in mats:
            a[(b, o, k)] = float(S_[b]["x"] @ (mats[o] @ S_[k]["x"]))
    print("energies", {k: round(s["E"], 10) for k, s in S_.items()})
    for k, val in D.coefficients(a).items():
        r = ref.get(k)
        print(f"{k:26s} {val:+.12f}" + (f"   Tcc {r:+.12f}  diff {val - r:+.2e}" if r is not None else ""))


if __name__ == "__main__":
    main()
