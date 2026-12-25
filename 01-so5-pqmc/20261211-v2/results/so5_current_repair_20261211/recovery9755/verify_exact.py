"""Independent local check of D^2-D, using integers for every measured cut."""
from pathlib import Path
import math
import json
import sys
import numpy as np
from dqcp_v2 import stabilization as st
import replay_field


def exact_residual(d):
    coeff = [float(x).as_integer_ratio() for x in np.stack([d.real, d.imag]).flat]
    denom = max(b for a,b in coeff)
    real,imag = np.array([a*(denom//b) for a,b in coeff], dtype=object).reshape((2,)+d.shape)
    u = real @ real - imag @ imag - denom*real
    v = real @ imag + imag @ real - denom*imag
    defect2 = sum((u*u+v*v).flat)
    den2 = denom**2 * max(denom**2, sum((real*real+imag*imag).flat))
    return math.sqrt(defect2/den2)


def main():
    here = Path(__file__).resolve().parent
    orig = st._validate_dd_cuts
    evidence = {}
    def check(d, logs, occ, tol, cid):
        exact = np.array([exact_residual(x) for x in d])
        checked, spread = orig(d, logs, occ, tol, cid)
        if not np.isclose(checked, exact.max(), rtol=1e-12, atol=1e-25) or exact.max()>tol:
            raise ArithmeticError("integer check mismatch")
        evidence.update(worst_cut=int(exact.argmax()), exact_rational_max=float(exact.max()),
                        validated_max=checked, loaded_cuts=len(d), backend="local", tolerance=tol)
        return checked, spread
    st._validate_dd_cuts = check
    sys.argv = [sys.argv[0], str(here/"failure_00367.npz")]
    replay_field.main()
    print(evidence)
    (here/"exact_local.json").write_text(json.dumps(evidence,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    main()
