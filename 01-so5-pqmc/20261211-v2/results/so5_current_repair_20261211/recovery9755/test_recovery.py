"""Synthetic I/O fixtures only. No simulated samples are added to production."""
from contextlib import ExitStack
from pathlib import Path
import json, tarfile, tempfile, unittest
from unittest.mock import patch
import numpy as np
import migrate as m
import finish as f


class RecoveryIO(unittest.TestCase):
    def setUp(self):
        stack=ExitStack()
        self.addCleanup(stack.close)
        root=Path(stack.enter_context(tempfile.TemporaryDirectory())).resolve()
        out=root/"recovery9755"
        src=root/"source_8924d773"
        ids={0,1,2,3,4,5,6,367}
        archive=m.HERE.parent/"source.tar.gz"
        replay=m.read(m.HERE/"fixed_replay.json")
        fixed=m.HERE/"stabilization_fixed.py"
        stack.enter_context(patch.object(m.verify_code, "__defaults__", (src,)))
        with tarfile.open(archive) as tar:
            for loc in (src,out/"checked"):
                tar.extractall(loc,filter="data")
        (out/"checked/dqcp_v2/stabilization.py").write_bytes(fixed.read_bytes())
        for mod in (m,f):
            for key,val in dict(HERE=out,OLD=root/"campaign",SRC=src,SHARDS=out/"shards",SNAP=out/"snapshot",
                                ALL=ids,MERGED=out/"merged",PATCHED=out/"checked").items():
                if hasattr(mod,key):
                    stack.enter_context(patch.object(mod,key,val))
        with np.load(Path(__file__).parent/"failure_00367.npz",allow_pickle=False) as z:
            base=json.loads(str(z['config']))
        m.write(out/"checks/fixed_replay.json",replay)
        self.orig={}
        for arm in m.ARMS:
            d=dict(base,arm=arm,task_id=base['task_id'].replace('_main','_'+arm))
            p=dict(d['plan'])
            if arm=="dt_half":
                p.update(dt=p['dt']/2, pairs=(np.array(p['pairs'])*2).tolist())
            if arm=="theta_deep":
                p.update(theta=p['theta']+2*10*p['dt'],pairs=(np.array(p['pairs'])+10).tolist())
            d.update(plan=p,dt=p["dt"],theta=p["theta"])
            self.orig[arm]=d
        self.make(m.SHARDS/"checked367","main",[367],fixed=True)
        self.make(m.SHARDS/"original367","main",[367])
        frozen={}
        for arm in m.ARMS:
            missing={"main":{367},"dt_half":{3,4,5},"theta_deep":set()}[arm]
            p=self.make(m.SNAP,arm,ids,missing=missing)
            frozen[arm]=m.sha(p)
        schedule={"0":[3],"3":[4],"4":[5]}
        for node, assigned in schedule.items():
            self.make(m.SHARDS/("half"+node),"dt_half",assigned)
        m.write(m.HERE/"dispatch.json",dict(frozen=frozen,nodes=schedule))

    def make(self,directory,arm,ids,missing=(),fixed=False):
        d=dict(self.orig[arm])
        if fixed:
            d["source_sha256"]=dict(d["source_sha256"],stabilization=m.FIX)
        p=m.path(directory,arm)
        raw=p.with_name(p.stem+"_raw")
        raw.mkdir(exist_ok=True,parents=True)
        records=[]
        b=d['block_length']
        for cid in sorted(set(ids)-set(missing)):
            cp=raw/f"chain_{cid:05d}.npz"
            z=dict(chain_ids=[cid],series_weight=np.ones((1,b*3)))
            pairs=np.array(d['plan']['pairs'])
            for i in range(1,4):
                prefix=f'B{i}_'
                z[prefix+'count']=[b]
                z[prefix+'weight_numerator']=[b]
                t=(pairs[:,1]-pairs[:,0])*d['dt']
                u=(cid % 7)-2.75
                z[prefix+'channel_current_J']=(1+0.002*u)*np.exp(-3.12*t+0.0001*u*t*t)[None]*b
            np.savez(cp,**z)
            records.append(dict(path=str(cp),sha256=m.sha(cp),chain_ids=[cid]))
        m.write(p,dict(d,planned_chain_ids=sorted(ids),completed_chain_ids=sorted(set(ids)-set(missing)),
            status='INCOMPLETE_FAILED_CHAINS' if missing else 'COMPLETED_CURRENT_ARM',
            checkpoint_files=records,failed_chain_errors={str(i):f'chain {i} failed during measure: DD projector residual' for i in missing}))
        return p

    def test_identical_replay_counted_once(self):
        f.main()
        report=m.read(f.MERGED/"reports"/(m.POINT+"_current.json"))
        self.assertEqual(report['recovery']['replay367'],'both_pass_identical')
        self.assertEqual(report['records']['main']['completed'],8)
        self.assertEqual(report['current']['status'],'PASS_CURRENT_CONTROLS')

    def test_mixed_not_certified(self):
        self.make(m.SHARDS/"original367","main",[367],missing=[367])
        f.main()
        report=m.read(f.MERGED/"reports"/(m.POINT+"_current.json"))
        self.assertEqual(report['role'],'recovery_diagnostic_mixed_validator')
        self.assertIsNone(report["current"]["E_J"])
        self.assertEqual(report['recovery']['arms']['main']['validator_recovery_ids'],[367])

    def test_rejects_overlap(self):
        p=m.HERE/'dispatch.json'
        d=m.read(p)
        d['nodes']['4']=[4]
        m.write(p,d)
        with self.assertRaisesRegex(ValueError,'wrong run|duplicate shard'):
            f.main()

    def test_rejects_tampered_payload(self):
        p=m.path(m.SHARDS/"checked367","main")
        Path(m.read(p)["checkpoint_files"][0]["path"]).write_bytes(b'invalid')
        with self.assertRaisesRegex(ValueError,'bad SHA'):
            f.main()


if __name__=="__main__":
    unittest.main()
