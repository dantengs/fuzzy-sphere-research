"""Offline unit checks for the opt-in first return, without a solver."""
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1])]
sys.modules["fsdmrg.ed"]=None
import spin_dmrg
spin_dmrg.__path__.insert(0,str(HERE.parents[1]/"speed/extension/overlay"))
from pair_support import incoming,verify_support,sweep_once


class Check(unittest.TestCase):
    def test_dependency_names_are_unambiguous(self):
        import anchor
        _,extra=anchor.support_inputs(6)
        inputs=(HERE.parents[2]/"qa/n6/sources.txt").read_text("utf8").splitlines()
        original={Path(k).name for k in inputs if k.endswith(".py")}
        self.assertIn("support.py",original)
        self.assertTrue(all(Path(k).name not in original for k in extra))

    def test_two_returns_without_late_restrictions(self):
        import anchor
        self.assertEqual(anchor.support_inputs(8,"d")[0],"ad")
        self.assertEqual(anchor.support_inputs(10,"d")[0],"adda")
        self.assertEqual(anchor.support_inputs(10,"e")[0],"aeea")
        self.assertEqual([anchor.directions_budget("e2",i,2100) for i in range(4)],[525,525,2100,2100])
        self.assertEqual(anchor.directions_budget("a1",0,2100),2100)
        self.assertEqual(anchor.directions_budget("e2",0,1001),251)
        self.assertEqual(anchor.support_inputs(10)[0],"acca")
        for mode,n in (("c2",2),("d3",1),("a4",0)):
            self.assertEqual([i for i in range(6) if anchor.restricted(mode,i)],list(range(n)))

    def test_effective_budget_not_just_a_flag(self):
        from compare import verify_limit
        cut={"expansion":{"left":{"added":525},"right":{"added":0}}}
        sample={"directions_budget":525,"records":[{},cut,{}]}
        verify_limit(sample,"e2",1,2100)
        with self.assertRaises(ValueError):
            verify_limit(sample,"e2",2,2100)
        for count in (0,-1,526,1.5,True):
            cut["expansion"]["left"]["added"]=count
            with self.assertRaises(ValueError):
                verify_limit(sample,"e2",1,2100)

    def test_rejects_faster_but_unmatched(self):
        from audit_support import decision
        rows=[dict(N=n,baseline="a1",mode="e2",physics=True,memory=True,baseline_s=100.,trial_s=90.)
              for n in (6,8,10)]
        rows.append(dict(rows[-1],baseline="a4",mode="e3"))
        self.assertTrue(decision(rows,"e")["eligible"])
        for update in (dict(physics=False),dict(memory=False),dict(trial_s=90.1)):
            self.assertFalse(decision(rows[:-1]+[dict(rows[-1],**update)],"e")["eligible"])
        slow_reverse=rows[:2]+[dict(rows[2],trial_s=60.),dict(rows[3],trial_s=101.)]
        self.assertFalse(decision(slow_reverse,"e")["eligible"])
        with self.assertRaises(ValueError):
            decision(rows[:-1],"e")
        with self.assertRaises(ValueError):
            decision([dict(rows[0],memory=False),*rows[1:]],"e")

    def test_two_sided_shared_support(self):
        # An asymmetric pair of matrices with different column and row spaces.
        x={0:np.zeros((2,7,4)),1:np.zeros((2,3,2))}
        x[0][0,2,0]=x[0][1,6,3]=1.
        def apply():
            return incoming(x,1,SimpleNamespace(N=6,penalty=0.),3,None,None,None,None,{0:7},{0:4})
        a,b,d=apply()
        self.assertEqual((a[0].shape,b[0].shape),((7,2),(4,2)))
        self.assertEqual(max(d["loss_rebuilt"]),0.)
        rec={"records":[{"expansion":z} for z in ({},d,{})]}
        verify_support(rec,True)
        with self.assertRaises(ValueError):
            verify_support(rec,False)
        d["loss_rebuilt"][1]=float("nan")
        with self.assertRaises(ValueError):
            verify_support(rec,True)
        x[1][0,0,0]=1e-3
        with self.assertRaisesRegex(ValueError,"reconstruction"):
            apply()

    def test_sweep_exception_restores_provider(self):
        sentinel=object()
        stub=SimpleNamespace(directions=sentinel)
        def fail(_):
            self.assertIs(stub.directions,incoming)
            raise RuntimeError("failure")
        engine=SimpleNamespace(strategy="expand",joint=False,x={},sweep=fail)
        from unittest.mock import patch
        with patch.object(spin_dmrg,"sweep",stub,create=True):
            with self.assertRaisesRegex(RuntimeError,"failure"):
                sweep_once(engine,2)
        self.assertIs(stub.directions,sentinel)


if __name__=="__main__":
    unittest.main()
