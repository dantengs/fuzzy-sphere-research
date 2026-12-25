"""Manufactured algebra and I/O tests; no physical data or solver runs."""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from io import StringIO
from pathlib import Path
import csv
import sys
import unittest

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from so3_deep import calibrate, projected, ritz, run


class Checks(unittest.TestCase):
    def test_redundant_gram(self):
        g = [[F(1),F(2)],[F(2),F(4)]]
        h = [[F(3),F(6)],[F(6),F(12)]]
        columns = [[F(1),F(0)],[F(0),F(1)]]
        q = ritz._problem(g,h,columns,{})
        self.assertEqual(q["rank"],1)
        self.assertEqual(D(q["roots"][0]),D(3))
        h[1][1] += F(1,10**70)
        with self.assertRaises(ArithmeticError):
            ritz._problem(g,h,columns,{})

    def test_roots(self):
        with localcontext() as ctx:
            ctx.prec = 88
            result = ritz._jacobi([[D(7),D(-3)],[D(-3),D(7)]])
            self.assertEqual([x[0] for x in result],[D(4),D(10)])

    def test_signed_packing(self):
        m = 1<<80
        g = projected._unpack([7-3*m,-3+9*m],80,10,[1,1],1)
        self.assertEqual(g,[[7,-3],[-3,9]])
        with self.assertRaises(ArithmeticError):
            projected._unpack([7-3*m,-3+9*m],80,8,[1,1],1)

    def test_invalid(self):
        for ns in ([],[3,3],[True],[4.],[0],[1]):
            with self.assertRaises(ValueError):
                run.solve(ns)

    def test_missing_and_nonpositive(self):
        for x,y,message in ((None,"5","MISSING_S"),("7",None,"MISSING_SCALE"),
                            ("7","-3","NONPOSITIVE_SCALE"),("7","0","NONPOSITIVE_SCALE")):
            self.assertEqual(calibrate._report(None if x is None else D(x),
                                               None if y is None else D(y),2),(None,message))
        self.assertEqual(calibrate._report(D("7.5"),D("2.5"),3),("9","CONDITIONAL"))

    def test_table(self):
        gaps = dict(zip(run.MARKS,["1","2",None,"-1","4","5"]))
        spaces = {}
        for name in run.SPACES:
            values = {k:calibrate._report(D(10),D(v) if v is not None else None,
                                          2 if k.startswith("J") else 3) for k,v in gaps.items()}
            spaces[name] = dict(vacuum="11",s="10",gaps=gaps,
                                dimensions={k:a for k,(a,_) in values.items()},
                                flags={k:b for k,(_,b) in values.items()})
        obj = dict(n=23,spaces=spaces,scales=dict(T2_over_J2="1.33",T1_over_J1=None))
        rows = list(csv.DictReader(StringIO(run.table([obj]).decode("utf-8-sig"))))
        self.assertEqual([r["space"] for r in rows],list(run.SPACES))
        for row in rows:
            self.assertEqual(row["DeltaS_J2"],"20")
            self.assertEqual(row["DeltaS_T2"],"15")
            self.assertEqual(row["DeltaS_J1"],"")
            self.assertEqual(row["T1"],"-1")
            self.assertEqual(row["status_T1"],"NONPOSITIVE_SCALE")


if __name__=="__main__":
    unittest.main()
