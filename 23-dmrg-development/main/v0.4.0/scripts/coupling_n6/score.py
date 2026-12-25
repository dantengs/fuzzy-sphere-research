"""Post hoc N=6 comparison in the explicit occupation basis. Run after confirmation."""
import json
from functools import lru_cache
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.optimize import brentq

from fsdmrg import ed, model
from fsdmrg.targets import TARGETS_AB
from states import ENDS, ROLES, check, checked


def operators(name):
    t = TARGETS_AB[name]
    basis = ed.sector_states(6, (12, t["two_lz"], t["twos_a"], t["twos_b"]))
    return tuple(ed.matrix(op(6), basis)
                 for op in (model.density_interaction, model.pair_interaction,
                            model.l_squared, model.casimir_sp4))


def summary(e):
    vacuum, current, stress = map(float, e)
    dj, dt = current-vacuum, stress-vacuum
    check(dj > 0 and dt > 0, "invalid gap")
    f = 2*dt-3*dj
    return dict(E=list(map(float, e)), gap_J=dj, gap_T=dt, F=f, R=f/dj)


def main():
    proposal = json.loads(Path("proposals.json").read_text())
    g = proposal["roots"]
    direct = {side: summary([checked(side, name) for name in ROLES])
              for side in ["left", "right", "confirm"]}
    costs = {}
    for side in direct:
        entries = {}
        for name in ROLES:
            data = json.loads((Path(side)/name/"result.json").read_text())
            check(data["identity"]["config"]["g"] == (ENDS[side] if side in ENDS else g["hermite"]),
                  "wrong coupling")
            seq = data["records"]
            entries[name] = dict(scan_s=sum(r["dmrg_s"] for r in seq),
                                 measure_s=sum(r["measure_s"] for r in seq),
                                 peak_kib=max(r["rss_kib"] for r in seq))
        costs[side] = entries

    seconds = [json.loads(Path(f"project-{name}.json").read_text())["seconds"] for name in ROLES]
    extra = dict(load=sum(s["load"] for s in seconds),
                 hermite=sum(s["P_build"]+s["P_diagonal"] for s in seconds),
                 ec=sum(sum(v for k,v in s.items() if k not in ("load","fock")) for s in seconds),
                 fock=sum(s["fock"] for s in seconds))
    start = perf_counter()
    ops = {name: operators(name) for name in ROLES}
    peak = {"labels": 0., "residual": 0.}

    @lru_cache(None)
    def exact(x):
        energies, de = [], []
        for name in ROLES:
            d, p, l, c = ops[name]
            h = d-x*p
            _, v = ed.lowest(h+8*c if name == "stress" else h, 1)
            v = v[:,0]
            e = float(v @ (h @ v))
            energies.append(e)
            de.append(-float(v @ (p @ v)))
            t = TARGETS_AB[name]
            ell = t["target_L"]
            peak["labels"] = max(peak["labels"], abs(float(v @ (l @ v))-ell*(ell+1)),
                                 abs(float(v @ (c @ v))-t["target_C2"]))
            peak["residual"] = max(peak["residual"], float(np.linalg.norm(h @ v-e*v)))
        row = summary(energies)
        df = de[0]-3*de[1]+2*de[2]
        return dict(**row, dE=de, dF=df, dR=(df-row["R"]*(de[1]-de[0]))/row["gap_J"])

    a,b = ENDS.values()
    root = brentq(lambda x: exact(x)["F"], a, b, xtol=1e-13)
    measured = {k: dict(g=x, g_minus_ref=x-root, **exact(x)) for k,x in g.items()}
    slope_error = max(abs(exact(x)["dE"][i]-proposal["dE"][i][j])
                      for j,x in enumerate((a,b)) for i in range(3))
    check(peak["labels"] < 1e-7 and peak["residual"] < 1e-8 and abs(exact(root)["R"]) < 1e-11,
          "reference failed physical tests")
    check(max(abs(measured["hermite"]["E"][i]-direct["confirm"]["E"][i]) for i in range(3))
          < 1e-8, "independent candidate mismatch")
    result = dict(ED_root=root, ED_at_root=exact(root), ED_candidates=measured,
                  ED_check_max=peak, ED_end_slope_error=slope_error,
                  ED_unique_points=exact.cache_info().currsize, ED_s=perf_counter()-start,
                  DMRG=direct, cost_by_point=costs, projection_seconds=extra,
                  primary_pass=abs(direct["confirm"]["R"]) <= 1e-5)
    with Path("score.json").open("x") as out:
        json.dump(result, out, allow_nan=False, indent=2)
    print("SCORE", root, direct["confirm"]["R"], result["primary_pass"], flush=True)


if __name__ == "__main__":
    main()
