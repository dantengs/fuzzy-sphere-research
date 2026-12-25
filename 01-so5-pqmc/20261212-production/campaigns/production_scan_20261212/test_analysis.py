"""Tests of weighted anchor aggregation and chain-jackknife mechanics."""
import sys
from hashlib import sha256
import json
import tempfile
import unittest
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'dqcp_standalone'))
from analyze_checkpoints import curves, geometric_keys, fit, static_identity, verify_registration, STATIC_KEYS
from frontend.operators import widths

class Diagnostics(unittest.TestCase):
    def setUp(self):
        self.cfg=dict(n=8,g=1.,slices=10,dt=.1,pairs=[[4,4],[6,6],[4,5],[5,6]],relatives=[0])
        c=len(widths(8)); self.inputs=[]
        for j,w in enumerate((1.,2.,4.)):
            spin=np.ones((4,c),complex)*(j+2)
            one=np.ones((3,c),complex)*(j+1)*.1
            one_s=np.ones((3,1),complex)*(j+1)*.2
            two=np.ones((4,1,1),complex)*(j+3)
            row=dict(weight=w,spin=w*spin,spin_one=w*one,singlet_one=w*one_s,singlet_two=w*two)
            self.inputs.append(({'config':self.cfg},{},{b:row for b in ('B1','B2','B3')},{}))
    def test_connected_ratio_and_deletion(self):
        t,c=curves(self.inputs,'all')
        self.assertEqual(list(t),[0.,.1])
        self.assertEqual(c['singlet_0'].shape,(4,2))
        expected=(1*3+2*4+4*5)/7-((1*.2+2*.4+4*.6)/7)**2
        self.assertAlmostEqual(c['singlet_0'][0,1].real,expected)
        # First deleted chain: recompute both weighted ratio and one-point product.
        expected=(2*4+4*5)/6-((2*.4+4*.6)/6)**2
        self.assertAlmostEqual(c['singlet_0'][1,1].real,expected)
    def test_endpoint_geometry_translation(self):
        deep=dict(self.cfg,slices=14,pairs=[[a+2,b+2] for a,b in self.cfg['pairs']])
        self.assertEqual(geometric_keys(self.cfg),geometric_keys(deep))
        deep['pairs'][0][0]+=1
        self.assertNotEqual(geometric_keys(self.cfg),geometric_keys(deep))
    def test_fit_chain_errors_and_invalid(self):
        times=np.array([.1,.2,.3]); curve=np.array([np.exp(-v*times) for v in (2.,1.9,2.1,2.)],complex)
        fit_result,_=fit(times,curve,(.1,.3))
        self.assertEqual(fit_result['status'],'EMPIRICAL')
        self.assertAlmostEqual(fit_result['gap'],2.)
        self.assertGreater(fit_result['se'],0.)
        curve[1,1]=-1
        self.assertEqual(fit(times,curve,(.1,.3))[0]['status'],'NONPOSITIVE_OR_NONFINITE')

    def test_registration_missing_chain_and_failed_attempt(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d).resolve();point=root/'point';point.mkdir()
            cfg=dict(chain_id=0,warmup=40,block_length=10,measure_every=2)
            campaign=dict(release_sha256='r',binary_sha256='b',blas_sha256='l',
                          points={'point':dict(cfg=cfg,chains=[0,1],config_sha256='c')})
            raw=json.dumps(campaign).encode();(root/'campaign.json').write_bytes(raw)
            pin=sha256(raw).hexdigest(); inputs=[]
            for cid in (0,1):
                path=point/f'chain-{cid}';(path/'logs').mkdir(parents=True)
                (point/'audit').mkdir(exist_ok=True)
                attempt=f'{cid:032x}';source=dict(chain_id=cid,attempt=attempt,run_id=f'r{cid}',binary_sha256='b',blas_sha256='l')
                meta=dict(config=dict(cfg,chain_id=cid))
                log=dict(status='COMPLETE',exit_code=0,attempt_id=attempt,snapshot='r',config_sha256='c',
                         run_id=f'r{cid}',binary_sha256='b',blas_sha256='l',
                         slurm=dict(ARRAY_TASK_ID=str(cid),JOB_ID=str(100+cid)),
                         solver=dict(sweeps=100,measurements=30))
                (path/'logs'/f'{attempt}.json').write_text(json.dumps(log))
                (point/'audit'/f'{100+cid}.log').write_text('exit=0 utc=example\n')
                inputs.append((meta,source,None,None))
            self.assertEqual(verify_registration(point,inputs,pin)['status'],'REGISTERED_ATTEMPTS_SUCCEEDED')
            with self.assertRaisesRegex(ValueError,'chain set'):verify_registration(point,inputs[:1],pin)
            (point/'audit'/'101.log').write_text('exit=1 utc=example\n')
            with self.assertRaisesRegex(ValueError,'audit missing'):verify_registration(point,inputs,pin)
            with self.assertRaisesRegex(ValueError,'pin mismatch'):verify_registration(point,inputs,'0'*64)

    def test_static_table_identity(self):
        a={'arrays':{key:key for key in STATIC_KEYS}}
        b={'arrays':dict(a['arrays'],rho='different')}
        self.assertNotEqual(static_identity(a),static_identity(b))
        del b['arrays']['w0']
        with self.assertRaisesRegex(ValueError,'missing static'):static_identity(b)

if __name__=='__main__':unittest.main()
