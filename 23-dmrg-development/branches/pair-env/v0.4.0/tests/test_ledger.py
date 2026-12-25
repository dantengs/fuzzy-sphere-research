"""Offline tests for accuracy-gated timing and restart-aware convergence measurements."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"/"cal14"))
from parallel import add_scaling
from resolution import changes, ROLES


def sample(role,m,delta=0.,g=1.,stable=True):
    e,ell,c = {"pair":([1.,3.8],[0.,0.],[0.,0.]),"current":([3.],[2.],[3.]),
               "stress":([4.],[6.],[0.])}[role]
    return dict(g=g,M=m,energy=[v+delta for v in e],slope=[0.]*len(e),L2=ell,C2=c,
                drift=0. if stable else None,stable=stable)


def run(role,job,rows,parent=None):
    ident = dict(N=12,g=rows[-1]["g"],role=role,source="test",job=job,
                 penalty=0. if role=="current" else 8.)
    if parent:
        ident.update(parent="coarse/"+role,parent_digest=parent["manifest"])
    return dict(identity=ident,manifest="seal"+job,rows=rows)


class Review(unittest.TestCase):
    def test_gate_both_sides(self):
        a = dict(method="fast",group="T",host="machine",threads=1,
                 matched=True,elapsed_s=10.,dmrg_s=8.)
        b = dict(a,threads=4,elapsed_s=4.,dmrg_s=2.)
        add_scaling([b,a])
        self.assertEqual((b["elapsed_speedup"],b["dmrg_efficiency"]),(2.5,1.))
        for x,y in [(dict(a,matched=False),b),(a,dict(b,matched=False)),(dict(a,host="other"),b),
                    (dict(a,method="slow"),b),(dict(a,group="J"),b)]:
            add_scaling([x,y])
            self.assertFalse(y["scaling_ok"])
            self.assertIsNone(y["elapsed_speedup"])
            self.assertIsNone(y["dmrg_efficiency"])
            self.assertEqual(y["elapsed_s"],4.)
        with self.assertRaises(ValueError):
            add_scaling([a,a,b])

    def test_separate_same_g_restarts(self):
        base = {("coarse",k):run(k,k,[sample(k,4,0. if k=="pair" else 1e-3)]) for k in ROLES}
        now = [run(k,"new"+k,[sample(k,4 if k=="pair" else 8)],base["coarse",k]) for k in ROLES]
        result = {r["kind"]:r for r in changes("p",now,base)}
        self.assertEqual(set(result),{"parent","lower","JT"})
        r = result["JT"]
        self.assertFalse(r["all_raised"] or r["both_matched"])
        self.assertEqual(r["pair_old_job"],r["pair_job"])
        self.assertAlmostEqual(r["dF"],1.e-3)
        self.assertAlmostEqual(r["B_F"],5.e-3)
        self.assertGreater(r["B_R"],abs(r["dR"]))
        self.assertGreater(r["dDelta_S"],0.)
        base["coarse","current"]["identity"]["g"] = .9
        self.assertTrue(all(x["raised"]=="stress" for x in changes("p",now,base)))
        base["coarse","stress"]["identity"]["penalty"] = 2.
        self.assertFalse(changes("p",now,base))
        now[0]["identity"]["parent_digest"] = "different"
        with self.assertRaises(ValueError):
            changes("p",now,base)

    def test_unstable_coarse_level(self):
        now = [run(k,k,[sample(k,4),sample(k,8)]) for k in ROLES]
        out, = changes("p",now,{})[:1]
        self.assertTrue(out["both_matched"])
        now[0]["rows"][0] = sample("pair",4,stable=False)
        out = changes("p",now,{})[0]
        self.assertFalse(out["old_stable"] or out["both_matched"])
        self.assertTrue(out["all_raised"] and out["stable"])


if __name__=="__main__":
    unittest.main()
