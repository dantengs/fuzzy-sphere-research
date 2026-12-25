"""Collect the six target results of one run directory and form scaling dimensions.

    python -m fsdmrg.summarize OUT_DIR [REFERENCE.toml]

Delta_X(current) = 2 (E_X - E_0)/(E_J - E_0),  Delta_X(stress) = 3 (E_X - E_0)/(E_T - E_0),
for both the last-stage energies and the truncation-extrapolated energies. Optional reference
energies (e.g. Tcc ED) give actual errors.
"""
from __future__ import annotations

import json
import os
import sys
try:
    import tomllib
except ModuleNotFoundError:  # Python < 3.11 (cluster python3.9)
    import tomli as tomllib

NAMES = ("vacuum", "V", "T14", "S", "current", "stress")


def current_dimension(E, state="S"):
    """Use only the supplied physical energies, including both calibration endpoints."""
    gap = E["current"] - E["vacuum"]
    if not gap > 0:
        raise ValueError("nonpositive current gap")
    return 2 * (E[state] - E["vacuum"]) / gap


def dims(E):
    out = {}
    if not all(k in E for k in ("vacuum", "current", "stress")):
        return out
    gj, gt = E["current"] - E["vacuum"], E["stress"] - E["vacuum"]
    for x in ("V", "S", "T14"):
        if x in E:
            out[x] = {"current": current_dimension(E, x), "stress": 3 * (E[x] - E["vacuum"]) / gt}
    out["stress_current_mismatch"] = 2 * gt / gj - 3
    return out


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    out = argv[0]
    ref = tomllib.load(open(argv[1], "rb")) if len(argv) > 1 else {}
    last, extr, rows = {}, {}, []
    for n in NAMES:
        p = os.path.join(out, n, "results.json")
        if not os.path.exists(p):
            continue
        r = json.load(open(p))
        s = r["stages"][-1]
        last[n] = s["energy_physical"]
        ex = r.get("extrapolation") or {}
        if ex.get("E_extrap") is not None:
            extr[n] = ex["E_extrap"]
        rows.append(dict(target=n, bond_dim=s["bond_dim"], used=s["bond_dim_used"], E=s["energy_physical"],
                         dw=s["discarded_weight"], L2=s["L2"], C2=s["C2"], E_extrap=ex.get("E_extrap"),
                         extrap_spread=ex.get("spread"), seconds=sum(x["dmrg_seconds"] for x in r["stages"]),
                         E_ref=ref.get(n), err=(s["energy_physical"] - ref[n]) if n in ref else None))
    summary = dict(rows=rows, dims_last=dims(last), dims_extrap=dims(extr) if len(extr) == len(last) else {},
                   dims_ref=dims(ref) if ref else {})
    if ref and summary["dims_last"]:
        summary["dim_errors_last"] = {x: {c: summary["dims_last"][x][c] - summary["dims_ref"][x][c]
                                          for c in ("current", "stress")}
                                      for x in ("V", "S", "T14") if x in summary["dims_last"]}
    json.dump(summary, open(os.path.join(out, "summary.json"), "w"), indent=1, default=float)
    for r in rows:
        print(r)
    for k in ("dims_last", "dims_extrap", "dims_ref", "dim_errors_last"):
        if summary.get(k):
            print(k, json.dumps(summary[k], indent=None, default=float))


if __name__ == "__main__":
    main()
