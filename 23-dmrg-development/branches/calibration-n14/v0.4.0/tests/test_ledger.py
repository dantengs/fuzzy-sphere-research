"""Offline tests for accuracy-gated timing and restart-aware convergence measurements."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"scripts"/"cal14"))
from ledger import audit_svd, memory_rows
from parallel import add_scaling
from resolution import changes, progress, ROLES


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


def worker(job, role, first, values, g=1.):
    size = 2**20
    peak = max(values)*size
    duration = len(values)
    identity = dict(job=job, role=role, g=g, N=12, M=[3000])
    meta = dict(job=job, node="node", peak_kib=peak, elapsed_s=duration, physical_core_s=duration,
                read_blocks=0, write_blocks=0)
    stage = dict(stage="solve", job=job, cores=1, cpu_s=duration, elapsed=duration, start=first,
                 finish=first+duration, peak_kib=peak, ru_peak_kib=peak, proc_hwm_kib=peak,
                 samples=[(first+t, v*size, peak) for t, v in enumerate(values)])
    return (meta, first, first, first+duration, [stage]), identity


class Review(unittest.TestCase):
    def test_concurrent_rss_by_coupling(self):
        # The first and second workers overlap, reaching their own peaks at distinct times.
        group = [worker("1", "pair", 0, [6, 2, 1]), worker("2", "current", 1, [5, 8]),
                 worker("3", "stress", 5, [7]), worker("4", "pair", 7, [10]),
                 worker("5", "stress", 0, [15], 1.00000000001)]
        row = dict(N=12, g=1., tag="choice", pair_job="1", current_job="2", stress_job="3")
        group[3][1]["M"] = [4500]
        all_g, choice, raised, standard, other, _ = memory_rows(group, [row], 12)
        self.assertEqual((raised["jobs"], standard["jobs"]), ("4", "1 2 3"))
        self.assertEqual((choice["concurrent_sample_gib"], choice["concurrent_stage_bound_gib"]), (9, 14))
        self.assertEqual((choice["pair_gib"], choice["current_gib"], choice["stress_gib"]), (6, 8, 7))
        self.assertEqual((all_g["jobs"], all_g["concurrent_sample_gib"]), ("1 2 3 4", 10))
        self.assertEqual((other["jobs"], other["concurrent_sample_gib"], other["pair_gib"]), ("5", 15, None))
        for bad in (dict(row, pair_job="2"), dict(row, stress_job="5"), dict(row, current_job="6")):
            with self.assertRaises(ValueError):
                memory_rows(group, [bad], 12)
        with self.assertRaises(ValueError):
            memory_rows(group+group[-1:], [row], 12)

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

    def test_prefix_cost_and_restarts(self):
        def r(k, i, m=4, delta=0.):
            return dict(sample(k,m,delta,stable=i>1),sweeps=i*2,dmrg_s=8.,measure_s=1.)
        base = {("coarse",k):run(k,k,[r(k,1,delta=.001)]) for k in ROLES}
        now = [run(k,"next"+k,[r(k,1),r(k,2)],base["coarse",k]) for k in ROLES]
        base["coarse","current"]["identity"]["g"] = .8
        base["coarse","stress"]["rows"][0]["M"] = 2
        first,second,last = progress("p",now,base)
        self.assertFalse(first["screen"] or second["screen"] or second["terminal"])
        self.assertTrue(last["terminal"] and last["screen"])
        self.assertEqual((first["pair_job"],first["current_job"],first["stress_job"]),
                         ("pair","nextcurrent","nextstress"))
        self.assertEqual((last["pair_sweeps"],last["current_sweeps"],last["stress_sweeps"]),(6,4,4))
        self.assertEqual((last["max_solver_s"],last["sum_solver_s"]),(27.,63.))
        self.assertEqual(last["minus_last_R"],0.)
        self.assertAlmostEqual(first["minus_last_R"],.001/1.999)
        self.assertIsNone(first["g_tangent"])
        now[1]["identity"]["source"] = "unrelated"
        with self.assertRaises(ValueError):
            progress("p",now,base)

    def test_unstable_coarse_level(self):
        now = [run(k,k,[sample(k,4),sample(k,8)]) for k in ROLES]
        out, = changes("p",now,{})[:1]
        self.assertTrue(out["both_matched"])
        now[0]["rows"][0] = sample("pair",4,stable=False)
        out = changes("p",now,{})[0]
        self.assertFalse(out["old_stable"] or out["both_matched"])
        self.assertTrue(out["all_raised"] and out["stable"])


class Recovery(unittest.TestCase):
    def test_retry_record(self):
        cfg=dict(svd_retry="r",generator="g",solver="s",extension="e")
        sources=(cfg,{"svdretry/svd_retry.py":"r","svdretry/advance.py":"g"},{"probe/solve14.py":"s"})
        log='SVD_POLICY {"svd_retry":"r","solver":"s","extension":"e"}\n'
        failure="SVD_RETRY (632, 926) "+"1"*64+"\n"
        success="SVD_RECOVERED (632, 926) 1.1207423257968165e-13 2.631850293255411e-11\n"
        self.assertEqual(audit_svd(log,*sources),0)
        self.assertEqual(audit_svd(log+(failure+success)*2,*sources),2)
        for bad in (failure,success,failure+failure+success,failure+success.replace("632","634"),
                    failure+success.replace("e-13","e-9"),failure+success.replace("e-11","e-8")):
            with self.assertRaises(ValueError):
                audit_svd(log+bad,*sources)


if __name__=="__main__":
    unittest.main()
