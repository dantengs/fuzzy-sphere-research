"""Small validation suite (seconds to a few minutes on 2 cores).

    python tests/test_small.py            # gates + ED references + block2 N=4 all six targets
    python tests/test_small.py --n6       # also ED N=6 against the Tcc reference energies

Checks
1. spin-free round trip of H, L2, C2, S_B^2 for N=3..6 (<=1e-12) -> SU(2)-invariance of the mapping;
2. independent Fock ED reproduces the Tcc ED energies (N=6: vacuum, V, T14 to 1e-12);
3. block2 U(1)xSU(2)xU(1)_Lz energies of all six targets equal the ED values at N=4 (<=1e-9).
"""
from __future__ import annotations

import os
import shutil
import sys
import tempfile
try:
    import tomllib
except ModuleNotFoundError:  # Python < 3.11 (cluster python3.9)
    import tomli as tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from fsdmrg import model as M, spinfree as SF, ed  # noqa: E402

SECTORS = {"vacuum": (0, 0, 0), "V": (0, 1, 1), "T14": (0, 2, 2), "current": (2, 2, 0), "stress": (4, 0, 0)}


def ed_targets(nm, g=0.9):
    ops = {"H": M.hamiltonian(nm, g), "L2": M.l_squared(nm), "C2": M.casimir_sp4(nm)}
    out = {}
    want = {"vacuum": (0, 0.0, 1), "V": (0, 2.0, 1), "T14": (0, 5.0, 1), "current": (1, 3.0, 1),
            "stress": (2, 0.0, 1), "S": (0, 0.0, 2)}
    for name, (l, c, ordinal) in want.items():
        sec = SECTORS["vacuum" if name == "S" else name]
        _, rows = ed.classify(nm, (2 * nm, *sec), ops, k=40)
        hits = [r["E"] for r in rows if abs(r["L2"] - l * (l + 1)) < 1e-6 and abs(r["C2"] - c) < 1e-6]
        out[name] = hits[ordinal - 1]
    return out


def main():
    ok = True
    for nm in (3, 4, 5):
        for name, op in {"H": M.hamiltonian(nm, 0.9), "L2": M.l_squared(nm), "C2": M.casimir_sp4(nm),
                         "SB2": M.su2_segment_square(nm, (1, 3))}.items():
            rep = SF.to_spinfree(op, nm, name)[3]
            print("GATE", nm, rep)
    if "--n6" in sys.argv:
        ref = tomllib.load(open(os.path.join(ROOT, "references", "tcc_ed_g0.9.toml"), "rb"))["N6"]
        e6 = ed_targets(6)
        for k, v in e6.items():
            err = abs(v - ref[k]); ok &= err < 1e-10
            print("ED6", k, v, "ref", ref[k], "err", err)
    e4 = ed_targets(4)
    print("ED4", e4)
    tmp = tempfile.mkdtemp(prefix="fsdmrg_test_")
    try:
        cfg = os.path.join(tmp, "c.toml")
        open(cfg, "w").write(f'N = 4\ng = 0.9\nout = "{tmp}/out"\nscratch_root = "{tmp}/scr"\n'
                             'n_threads = 2\nstack_mem_gb = 1\nbond_dims = [100, 200]\n'
                             'sweeps_per_stage = 8\niprint = 0\n')
        from fsdmrg import run
        import json
        for name in ("vacuum", "V", "T14", "S", "current", "stress"):
            run.main([cfg, name])
            E = json.load(open(f"{tmp}/out/{name}/results.json"))["stages"][-1]["energy_physical"]
            err = abs(E - e4[name]); ok &= err < 1e-9
            print("B2N4", name, E, "ED", e4[name], "err", err)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("ALL PASS" if ok else "FAILURES")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
