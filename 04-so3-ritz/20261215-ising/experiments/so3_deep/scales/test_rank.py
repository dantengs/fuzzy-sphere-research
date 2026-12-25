"""Manufactured two-point Gram data. No physical solver or outcome files."""
from fractions import Fraction as Q
from pathlib import Path
import sys

assert __debug__ and sys.flags.isolated and sys.dont_write_bytecode
sys.path.insert(0,str(Path(__file__).resolve().parent))
from scale_audit import source_terms


def run():
    # A synthetic diagonal action with two equally weighted eigenvalues
    # m +/- sqrt(d), in arbitrary units. Exercise each metric rank status.
    for m,d,rank,status in ((0,0,0,"ZERO_IMAGE"),(1,0,1,"DEPENDENT"),
                            (1,Q(1,10**12),1,"CUTOFF"),(0,1,2,"FULL")):
        moments = [1,m,m*m+d,m*m+d,m**3+3*m*d]
        scaled = [str(Q(value)/5**degree) for value,degree in zip(moments,(0,1,2,2,3))]
        anchor = dict(moments=dict(J=scaled),ranks=dict(J2=rank),
                      roots=dict(J1=[str(5+m)],J2=[] if rank!=2 else ["4","6"]))
        values = source_terms(3,"J",{},anchor)
        assert values[3:]==(max(1,rank),rank,status)
        assert len(values[2])==max(1,rank)
        anchor["ranks"]["J2"] = (rank+1)%3
        try:
            source_terms(3,"J",{},anchor)
        except ValueError:
            continue
        raise AssertionError("rank mismatch accepted")
    print("PASS synthetic rank cases=4 negative_controls=4")


if __name__=="__main__":
    try:
        run()
    except BaseException as exc:
        print(type(exc).__name__)
        sys.exit(1)
