"""Small fabricated eigenspaces, with exact unit shifts and a missing branch."""
from copy import deepcopy
from math import isclose, sqrt
from pathlib import Path
import sys

if not (__debug__ and sys.flags.isolated and sys.dont_write_bytecode):
    raise RuntimeError("use python -I -B")
sys.path.insert(0,str(Path(__file__).resolve().parent))
from tower import column,diagnostic_table


def test():
    r = dict(n=90,verified_low_modes=True,dipole=dict(status="INCONCLUSIVE",dimension=None),
        reference=dict(indices=dict(S=[0,1],J=[2],T=[3]),
                       modes=[dict(E=z,errors={"H":0}) for z in (-10,-4,-6,-4,-2)],
                       probes=dict(vacuum_dipole=dict(norm=1),
                                   scalar_dipole=dict(norm=4,weights=[0,0,0,0,1]))))
    assert column(r)[4:]==[5,1.,0.,.25,0.,0.]
    mixed = deepcopy(r)
    mixed["reference"]["probes"]["scalar_dipole"]["weights"] = [.25,0,0,0,.75]
    assert column(mixed)[6]==.25
    assert isclose(column(mixed)[8],1./sqrt(1.+1.e-7),rel_tol=1.e-14)
    mixed["reference"]["modes"][0]["errors"]["H"] = 2.
    assert isclose(column(mixed)[9],.5/sqrt(1.+1.e-7),rel_tol=1.e-14)
    mixed["verified_low_modes"] = False
    assert column(mixed)[-2:]==[None,None]
    incomplete = deepcopy(mixed)
    incomplete["reference"]["probes"] = {}
    assert column(incomplete)[4:]==[None]*6
    assert all(len(row)==10 for row in diagnostic_table([r,mixed,incomplete]))
    for bad in ([-1,0,0,0,1],[0,0,0,0,2],[0,1]):
        r["reference"]["probes"]["scalar_dipole"]["weights"] = bad
        try:
            column(r)
        except ArithmeticError:
            continue
        raise AssertionError("invalid weight was accepted")
    print("SYNTHETIC DIPOLE COMPLETE")


if __name__=="__main__":
    test()
