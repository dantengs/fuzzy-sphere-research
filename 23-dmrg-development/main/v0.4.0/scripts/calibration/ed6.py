"""Post-hoc exact diagonalization for the public small case only."""
import json
from pathlib import Path
import sys

import numpy as np

from fsdmrg import ed, model
from fsdmrg.summarize import current_dimension
from match import digest, need


def run():
    need(sys.argv[1] == "6", "N=6 only")
    data = json.loads(Path("confirmation.json").read_text())
    need(data["N"] == 6 and all(digest(p) == h for p,h in data["files"].items()), "unlocked")
    old = Path("reference-root.json")
    prior = json.loads(old.read_text())
    row = data["final"]
    g = row["g"]
    # In the physical Mz=0, Sz_A=Sz_B=0 basis isolate the two lowest scalar singlets.
    basis = ed.sector_states(6, (12,0,0,0))
    h = ed.matrix(model.hamiltonian(6, g), basis)
    l = ed.matrix(model.l_squared(6), basis)
    c = ed.matrix(model.casimir_sp4(6), basis)
    _, v = ed.lowest(h+8*(l+c), 2)
    energies, residuals = {}, {}
    for i, role in enumerate(("vacuum","S")):
        x = v[:,i]
        energies[role] = float(x @ (h@x))
        residuals[role] = [float(np.linalg.norm(z)) for z in
                           (h@x-energies[role]*x, l@x, c@x)]
        need(max(residuals[role]) < 1e-8, "incorrect scalar")
    for role in ("current","stress"):
        path = Path("confirm")/f"N6-{role}"
        need(json.loads((path/"input.json").read_text())["config"]["g"] == g, "wrong point")
        energies[role] = json.loads((path/"small.json").read_text())["H"]["ed"]
    delta = current_dimension(energies)
    report = dict(root_ED=prior["ED_root"], root_DM=g, root_difference=g-prior["ED_root"],
                  reference_sha=digest(old), delta_S_ED_same_g=delta, delta_S_DM=row["Delta_S"],
                  delta_difference=row["Delta_S"]-delta, residuals=residuals, E_ED=energies,
                  dE={k:row["energy"][k]-e for k,e in energies.items()}, basis_size=len(basis))
    with Path("reference-check.json").open("x") as out:
        json.dump(report,out,indent=1,allow_nan=False)
    print(report)


if __name__ == "__main__":
    run()
