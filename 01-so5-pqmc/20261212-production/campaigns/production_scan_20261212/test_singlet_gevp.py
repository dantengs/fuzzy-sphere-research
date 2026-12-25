"""Independent deterministic checks of connected, GEVP and paired deletions."""
import sys
import unittest
from pathlib import Path
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'dqcp_standalone'))
from singlet_gevp import matrices,orientation,vector


class SingletChecks(unittest.TestCase):
    def test_cross_chain_endpoint_subtraction(self):
        cfg=dict(n=8,dt=.1,pairs=[[1,2]],relatives=[0])
        inputs=[]
        for i,w in enumerate((1.,2.,3.,4.)):
            a=(i+1)*.2; b=(i+2)*.1; d=2+i*.2
            block=dict(weight=w,singlet_one=np.array([[w*b],[w*a]],complex),
                       singlet_two=np.array([[[w*d]]],complex))
            inputs.append(({'config':cfg},{'chain_id':i},{k:block for k in ('B1','B2','B3')},{}))
        _,m=matrices(inputs,[0,1,2,3],[0])
        w=np.array([1.,2.,3.,4.]);a=w*np.arange(1,5)*.2;b=w*np.arange(2,6)*.1
        expected=np.dot(w,2+np.arange(4)*.2)/w.sum()-(a.sum()*b.sum()-np.dot(a,b))/(w.sum()**2-np.dot(w,w))
        self.assertAlmostEqual(m[0,0,0].real,expected)
        _,removed=matrices(inputs,[1,2,3],[0])
        w=w[1:];a=a[1:];b=b[1:]
        expected=np.dot(w,2+np.arange(1,4)*.2)/w.sum()-(a.sum()*b.sum()-np.dot(a,b))/(w.sum()**2-np.dot(w,w))
        self.assertAlmostEqual(removed[0,0,0].real,expected)

    def test_gevp_and_paired_deletions(self):
        t=np.arange(6)*.1
        mat=np.array([np.diag(np.exp(-np.array([.7,1.5])*x)) for x in t])
        v,d=vector(t,mat,.1,.2,1e8)
        self.assertAlmostEqual(abs(v[1]),0.)
        self.assertLess(d['metric_condition'],1e8)
        cfg=dict(n=8,dt=.1,pairs=[[2,2+i] for i in range(6)],relatives=[0])
        rows=[]
        for i in range(8):
            c=np.exp(-(0.7+.02*i)*t);j=np.exp(-(1.2+.03*i)*t)
            spin=np.ones((6,8),complex);spin[:,3]=j
            block=dict(weight=1.,singlet_one=np.zeros((6,1),complex),
                       singlet_two=c[:,None,None].astype(complex),spin=spin)
            rows.append(({'config':cfg},{'chain_id':i},{k:block for k in ('B1','B2','B3')},{}))
        plan=dict(t0=.1,td=.2,max_metric_condition=1e8,singlet_window=[.1,.5],current_window=[.1,.5])
        out=orientation(rows,[0,1,2,3],[4,5,6,7],[0],plan)
        self.assertEqual(out['status'],'EXPLORATORY')
        for r in out['replicas']:
            self.assertAlmostEqual(r['ratio'],2*r['E_S']/r['E_J'])
        self.assertGreater(out['estimates']['2E_S_over_E_J']['se'],0)
        self.assertEqual([r['deleted_chain'] for r in out['replicas']],[None]+list(range(8)))


if __name__=='__main__':unittest.main()
