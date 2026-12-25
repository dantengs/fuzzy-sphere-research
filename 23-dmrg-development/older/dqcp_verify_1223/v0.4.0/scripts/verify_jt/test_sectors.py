"""Validate the operator decomposition coefficient by coefficient before fixing spins."""
import sys

import numpy as np

from fsdmrg import model, spinfree
from fsdmrg.run import op_builders
from spin_dmrg import jt_sectors


def test_sectors(n=6):
    full = op_builders(n, 0.)
    z2 = model.square_sum(n, [np.diag(model.two_lz(n)/2)])
    soc = full["SA2"]() + full["SB2"]()
    for label, fixed, remainder in (("L2", z2, jt_sectors.transverse(n)),
                                    ("C2", soc, jt_sectors.complement(n))):
        old = full[label]()
        err = spinfree.op_difference(old, remainder + fixed)
        if not err < 1.e-11:
            raise ArithmeticError(f"full {label} does not split: {err}")
        print("COEFFICIENTS", label, err, "old", len(old.one), len(old.two),
              "remainder", len(remainder.one), len(remainder.two))
    for q, expected in (((2, 0, 2), (1., 2.)), ((0, 0, 4), (4., 0.))):
        trimmed = jt_sectors.builders(n, (2*n, *q))
        assert tuple(trimmed[k]().const for k in ("L2", "C2")) == expected
    try:
        jt_sectors.builders(n, (2*n, 0, 0, 0))
    except ValueError:
        return
    raise AssertionError("unexpected acceptance of another sector")


if __name__ == "__main__":
    test_sectors(int(sys.argv[1]))
