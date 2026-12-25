"""Unrelated random algebra only. No benchmark model or sampling."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, main
from unittest.mock import patch
import csv
import numpy as np
import convergence as mc
from convergence_table import collect, issues


class Synthetic(TestCase):
    def test_no_spurious_spin_mixing(self):
        rng = np.random.default_rng(149)
        channels = (np.eye(4).reshape(4,2,2), rng.normal(size=(4,2,2)), 0.)
        # Make any regression to uninitialized storage deterministic.
        with patch.object(mc, 'np', wraps=np) as arrays:
            arrays.empty.side_effect = np.ones
            for _ in range(2):
                for slab in mc.slabs(rng, 2, 2, channels, h=0., steps=4, dt=.03):
                    np.testing.assert_array_equal(slab[:, ::2, 1::2], 0)
                    np.testing.assert_array_equal(slab[:, 1::2, ::2], 0)

    def test_qr_restores_both_slater_phases_before_mixing(self):
        rng = np.random.default_rng(147)
        def complex_array(shape):
            return rng.normal(size=shape)+1j*rng.normal(size=shape)
        bare = complex_array((4,6,3))/3
        pairs = rng.normal(size=(3,3,3))
        field = complex_array((6,6))
        q = rng.normal(size=(4,4))
        slabs = np.eye(6)+.05*complex_array((16,6,6,6))
        x = bare
        for a in slabs:
            x = a[:,None]@x
        expected = np.exp(-.8)*mc.measure(*np.split(x,2),field,pairs,q)
        stabilized,bound,*_ = mc.stabilized(slabs,bare,field,pairs,q,-.8)
        np.testing.assert_allclose(stabilized,expected,atol=1e-10,rtol=2e-11)
        self.assertTrue((abs(stabilized)<=bound+1e-10).all())

    def test_rare_and_common_weights(self):
        weights = np.ones((mc.BLOCKS,mc.PAIRS))
        rng = np.random.default_rng(148)
        noise = rng.normal(size=weights.shape)*.01
        def estimate():
            x = np.zeros(weights.shape+(2,4,4),complex)
            x[:,:,0] = weights[:,:,None,None]*np.eye(4)
            x[:,:,1] = x[:,:,0]*(np.arange(1,5)+noise[:,:,None,None])
            avg = abs(x).mean(axis=1)
            return mc.summarize(x.mean(axis=1),avg,(abs(x)**2).mean(axis=1),
                                abs(x).max(axis=1),avg)
        regular = estimate()
        self.assertAlmostEqual(regular['ess'][0,0,0],weights.size)
        self.assertAlmostEqual(regular['se'][0],noise.mean(axis=1).std(ddof=1)/np.sqrt(mc.BLOCKS))
        weights[0,0] = 1e5
        flags = issues(estimate(),0)
        self.assertIn('largest',flags)
        self.assertIn('ess',flags)

    def test_missing_and_separate_repetitions(self):
        keys = {mc.indices(t) for t in range(mc.TASKS)}
        self.assertEqual(len(keys),270)
        self.assertIn((8,4,1,2),keys)
        x = np.tile(np.stack([np.eye(4),2*np.eye(4)]),(64,1,1,1)).astype(complex)
        a = abs(x)
        summary = mc.summarize(x,a,a*a,a,a)
        data = {group+'_'+k:v for group in mc.GROUPS for k,v in summary.items()}
        data.update(qr_condition=1.,log_factor_min=-1.,log_factor_max=1.)
        with TemporaryDirectory() as tmp, patch.multiple(mc,BATCH={3:1},sample=lambda *args:data):
            folder = Path(tmp)
            mc.run(3,0,folder,'synthetic')
            collect(3,folder)
            with (folder/'levels.csv').open() as f:
                rows = list(csv.DictReader(f))
            self.assertEqual(len(rows),270*3*4)
            self.assertEqual(float(rows[0]['energy']),2.)
            self.assertTrue(rows[-1]['issues'])
            with (folder/'changes.csv').open() as f:
                changes = list(csv.DictReader(f))
            self.assertEqual(changes[0]['status'],'ok')
            self.assertIn('missing',{row['status'] for row in changes})


if __name__ == '__main__':
    main()
