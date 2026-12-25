"""Synthetic-only fixtures. No physical builder, propagation or ED calls."""
import unittest
from pathlib import Path
import numpy as np

from cell import cell, config, canonical, parse, streams, CONTRACT
from summary import axes, derive, ROWS
from aggregate import calibrate, validate, release, digest, validation_plan, DX, DY


def registry(objects):
    return {k:digest(v) for k,v in objects.items()}


def fixture(split, n, p, optimum=4):
    x = cell(split,n,p)
    labels = axes(n)
    i,j = divmod(p,3)
    a,b = divmod(optimum,3)
    # Dummy ordered columns. Two linearly independent feature slopes.
    data = np.tile(np.arange(len(labels),dtype=float)+10,(ROWS,1))
    data[:,0] = 0
    data[:,labels.index('L0-/0')] = 1
    data[:,1] = 3+i+(n-2)*(i-a)*.125
    data[:,labels.index('L1-/0')] = 7+j+(n-2)*(j-b)*.125
    return dict(cell=x, config=config(x), axes=labels, issues=[],
                manifest=digest(x), predictions_sha256=digest([x]),
                primary={k:data.tolist() for k in ('energy','gap','ratio')})


def table(split=0,points=range(9),optimum=4):
    return {f'{n}/{p}':fixture(split,n,p,optimum) for n in (2,3) for p in points}


class GridTests(unittest.TestCase):
    def test_cell_binding(self):
        from hashlib import sha256
        self.assertEqual(sha256(Path(__file__).with_name('GRID_CONTRACT.md').read_bytes()).hexdigest(), CONTRACT)
        x = cell(0,2,4)
        self.assertEqual(parse(canonical(x)),x)
        for bad in (dict(x,n=True),dict(x,h_milli=1),dict(x,point=4.),dict(x,extra=1)):
            with self.assertRaises(ValueError):
                parse(canonical(bad))
        ids = [tuple(seed) for s in range(2) for n in (2,3) for p in range(9)
               for g in range(4) for seed in streams(cell(s,n,p),g)]
        self.assertEqual(len(set(ids)),2*2*9*4*8)

    def test_joint_ratios_and_ambiguity(self):
        for n in (2,3):
            names = axes(n)
            x = np.array(fixture(0,n,4)['primary']['energy'])
            noise = np.arange(ROWS)%2*.001
            x[:,0] += noise
            x[:,1] += noise
            rows,ratios,reason = derive([x]*4,names)
            self.assertIsNone(reason)
            self.assertLess(rows[0]['gap']['se'][1],1e-11)
            self.assertGreater(rows[0]['ratio']['se'][1],0)
            bad = x.copy()
            bad[-1,1] = -1
            self.assertIsNone(derive([bad,x,x,x],names)[1])
            bad = x.copy()
            bad[:,1] = -2
            rows,ratios,reason = derive([bad]*4,names)
            self.assertIsNone(ratios)
            self.assertIn('gap',rows[0])
            self.assertIsNone(derive([None,x,x,x],names)[1])

    def test_full_firewall(self):
        r = table()
        cal = calibrate(r,registry(r))
        self.assertEqual(cal['candidate'],4)
        self.assertAlmostEqual(cal['contrasts']['2/ratio/x']['value'][1],1/DX)
        self.assertAlmostEqual(cal['contrasts']['2/ratio/y']['value'][3],1/DY)
        self.assertAlmostEqual(cal['contrasts']['3/ratio/xy']['value'][1],0)
        lock = digest(cal)
        with self.assertRaises(ValueError):
            validation_plan(dict(cal,candidate=3),lock)
        v = table(1,[4])
        rep = validate(cal,lock,v,registry(v))
        self.assertFalse(rep['errors'])
        audits = {f'{s}/{k}':dict(cell=t['cell'],predictions=[t['cell']],status='passed',
                                   attestation=dict(mc=dict(manifest=t['manifest'])))
                  for s,records in enumerate((r,v)) for k,t in records.items()}
        self.assertTrue(release(cal,rep,digest(rep),audits,registry(audits))['interior_candidate_verified'])
        audits['1/2/4']['status'] = 'failed'
        self.assertFalse(release(cal,rep,digest(rep),audits,registry(audits))['replication_accepted'])
        with self.assertRaises(ValueError):
            release(cal,rep,'invalid',audits,{})

    def test_boundary_and_disagreement(self):
        r = table(optimum=0)
        cal = calibrate(r,registry(r))
        self.assertEqual(cal['validation'],[0,4])
        v = table(1,[0,4],0)
        v['2/4']['primary']['ratio'][0][1] += 1
        self.assertTrue(validate(cal,digest(cal),v,registry(v))['errors'])

    def test_incomplete_or_untrusted(self):
        r = table()
        reg = registry(r)
        del r['2/1']
        r['3/0']['cell']['point'] = 8
        r['3/7']['issues'].append('dummy failure')
        reg['3/7'] = digest(r['3/7'])
        t = calibrate(r,reg)
        self.assertEqual(len(t['errors']),3)
        self.assertIn('reason',t['contrasts']['2/energy/x'])
        self.assertIsNone(t['candidate'])

    def test_tie(self):
        r = table()
        for p in range(9):
            a = np.asarray(r[f'2/{p}']['primary']['ratio'])
            b = np.asarray(r[f'3/{p}']['primary']['ratio'])
            b[:,[1,6]] = a[:,[1,3]]
            r[f'3/{p}']['primary']['ratio'] = b.tolist()
        self.assertIsNone(calibrate(r,registry(r))['candidate'])
