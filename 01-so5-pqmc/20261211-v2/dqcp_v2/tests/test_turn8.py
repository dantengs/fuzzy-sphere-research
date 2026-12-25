"""Archive merging and predeclared disjoint held-out fit tests."""
import tempfile,unittest,hashlib
from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose
from dqcp_v2.turn8_analysis import merge_archives,heldout_window
from dqcp_v2.analysis import fit_connected
from dqcp_v2.campaign_turn8_append import verify_resume


class Turn8Tests(unittest.TestCase):
    def test_resume_checks_hash_and_exact_completed_ids(self):
        with tempfile.TemporaryDirectory() as d:
            path=Path(d)/'saved.npz';np.savez(path,chain_ids=[48,49])
            fresh={'N':4,'source_sha256':'a','source_raw_sha256':'b','planned_new_ids':[48,49,50,51], 'configuration':{'seed':8}}
            doc={**fresh,'completed_new_ids':[48,49],
                 'checkpoint_files':[{'path':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'chain_ids':[48,49]}]}
            self.assertEqual(verify_resume(doc,fresh,range(48,52)),(48,49))
            bad={**doc,'completed_new_ids':[48,50]}
            with self.assertRaises(ValueError):verify_resume(bad,fresh,range(48,52))
            np.savez(path,chain_ids=[48,50])
            with self.assertRaises(ValueError):verify_resume(doc,fresh,range(48,52))

    def test_merge_keeps_ids_and_rejects_duplicates(self):
        with tempfile.TemporaryDirectory() as d:
            paths=[]
            for i,ids in enumerate(([0,1],[3,2])):
                p=Path(d)/f'{i}.npz';np.savez(p,chain_ids=ids,B1_count=[100,100],worst_max_condition_score=[1.,2.]);paths.append(p)
            m=merge_archives(paths);self.assertEqual(m['chain_ids'].tolist(),[0,1,2,3]);self.assertIn('worst_max_condition_scores',m)
            with self.assertRaises(ValueError):merge_archives([paths[0],paths[0]])

    def test_fresh_holdout_is_disjoint_and_requires_full_set(self):
        n=144;ids=np.arange(n);dt=.1;t=np.arange(10)*dt;pairs=tuple((0,i) for i in range(len(t)))
        scale=1.+ids*.001;mat=np.array([np.diag([np.exp(-.05*x),2*np.exp(-x),np.exp(-2*x)]) for x in t])
        arr={'chain_ids':ids}
        for b in ('B1','B2','B3'):
            arr[b+'_weight_numerator']=np.ones(n);arr[b+'_one_numerator']=np.zeros((n,len(t),3));arr[b+'_late_one_numerator']=np.zeros((n,len(t),3))
            arr[b+'_two_numerator']=scale[:,None,None,None]*mat[None]
            arr[b+'_channel_current_J']=scale[:,None]*np.exp(-.5*t)[None,:]
        r=heldout_window(arr,pairs,dt,(.4,.8),.1,.2)
        self.assertEqual(r['status'],'CONDITIONAL');self.assertEqual(r['train_ids'],list(range(96)));self.assertEqual(r['validation_ids'],list(range(96,144)))
        self.assertAlmostEqual(r['E_S'],1.,places=10);self.assertAlmostEqual(r['DeltaS_J'],4.,places=10)
        self.assertAlmostEqual(r['DeltaS_J_holdout'],4.,places=10)
        # Deliberately give the validation and training groups different J
        # slopes: the holdout ratio must use only the validation denominator.
        for b in ('B1','B2','B3'):
            arr[b+'_channel_current_J']=np.exp(-(0.3+ids*.003)[:,None]*t[None,:])
        r=heldout_window(arr,pairs,dt,(.4,.8),.1,.2)
        expected=fit_connected(t,arr['B1_channel_current_J'][96:].mean(axis=0),(.4,.8)).value
        self.assertAlmostEqual(r['E_J_holdout'],expected,places=12)
        self.assertAlmostEqual(r['DeltaS_J_holdout'],2*r['E_S']/expected,places=12)
        self.assertGreater(abs(r['E_J_holdout']-r['E_J']),.1)
        self.assertTrue(np.isfinite(r['DeltaS_J_holdout_se']))
        old={k:v[:80] for k,v in arr.items()};self.assertEqual(heldout_window(old,pairs,dt,(.4,.8),.1,.2)['status'],'UNRESOLVED_HOLDOUT_NOT_COLLECTED')

if __name__=='__main__':unittest.main()
