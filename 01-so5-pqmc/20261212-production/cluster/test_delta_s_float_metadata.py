"""Every production geometry through exact JSON/checkpoint metadata checks."""
from __future__ import annotations
import copy
import json
import math
import unittest
import numpy as np
from cluster import delta_s_chain_data as raw
from cluster import delta_s_design as design
from so5_sphere_qmc.correlators import build_time_pairs
from so5_sphere_qmc.parallel import _expected_ckpt_meta, _validate_ckpt_meta


def chunk_for(task, stage):
    cfg = dict(task['cfg'], chunk_id=0, seed_entropy=123, chains=2,
               operators=design.operators(task['n']), higher_order=False)
    meta = _expected_ckpt_meta(cfg)
    meta.update(done_sweeps=stage, done_warmup=True)
    length, theta = cfg['slices'], cfg['theta']
    dt = float(theta/length)
    pairs, mapping = build_time_pairs(length, cfg['correlator_tau_steps'],
        n_anchors=cfg['n_anchors'], min_buffer=cfg['min_buffer'], anchor_grid_step=cfg['anchor_grid_step'])
    times = sorted({t for pair in pairs for t in pair})
    corr = dict(n=cfg['n'], theta=float(length*dt), slices=length, dt=dt,
        n_anchors=cfg['n_anchors'], min_buffer=cfg['min_buffer'], anchor_grid_step=cfg['anchor_grid_step'],
        count=stage, taus=[float(k*dt) for k in cfg['correlator_tau_steps']],
        tau_steps=cfg['correlator_tau_steps'], unique_times=times,
        step_map={str(k): v for k,v in mapping.items()}, singlet_labels=['V0','V2','V4'],
        keys_2pt=['singlet_S'], keys_1pt=['singlet_S'], keys_1pt_by_time=['singlet_S'])
    nt = len(corr['taus'])
    arrays = {'acc_corr_w_sum': np.full(2,float(stage)), 'acc_corr_w_exp': np.zeros(2,dtype=np.int64),
        'c2_singlet_S': np.full((2,nt,3,3),2.*stage),
        'c1t2_singlet_S': np.full((2,nt,3),float(stage)),
        'c1t1_singlet_S': np.full((2,nt,3),float(stage)),
        'c1bt_singlet_S': np.full((2,len(times),3),float(stage))}
    return {'meta':json.loads(json.dumps(meta)), 'corr_meta':json.loads(json.dumps(corr)), 'arrays':arrays}


def pack_for(chunk):
    item = dict(chunk, arrays={k:raw._encode(v, k=='acc_corr_w_exp') for k,v in chunk['arrays'].items()})
    pack = {'format':raw.FORMAT, 'chunks':[item]}
    pack['sha256'] = raw._digest(pack)
    return json.loads(json.dumps(pack))


class FloatMetadataTests(unittest.TestCase):
    def test_all70_and_exactly_six_roundtrip_differences(self):
        changed = set()
        for task in design.build_tasks():
            with self.subTest(task=task['task_id']):
                stages = [chunk_for(task,s) for s in (800,1600,2400)]
                for ch in stages:
                    before = json.dumps(ch['corr_meta'], sort_keys=True)
                    raw._validate_chunk(ch)
                    self.assertEqual(before,json.dumps(ch['corr_meta'],sort_keys=True))
                    expected = {k:v for k,v in ch['meta'].items() if k not in ('done_sweeps','done_warmup')}
                    _validate_ckpt_meta('synthetic_no_file_read.npz', ch['meta'], expected, ch['meta']['done_sweeps'])
                    for key in ('theta','g','step','bridge_weight','bridge_theta0'):
                        self.assertEqual(ch['meta'][key], task['cfg'][key])
                if stages[0]['meta']['theta'] != stages[0]['corr_meta']['theta']:
                    changed.add(task['task_id'])
                self.assertEqual(raw._corr_identity(stages[0]['corr_meta']),raw._corr_identity(stages[2]['corr_meta']))
                result = raw.subtract_cumulative(pack_for(stages[2]),pack_for(stages[0]))
                self.assertEqual(result['count'],1600)
                np.testing.assert_array_equal(result['means_2pt']['singlet_S'],2.)
        self.assertEqual(changed, {'ds_N32_g0.70','ds_N20_g0.30','ds_N08_g0.70',
            'ds_N16_g1.00','ds_N16_g4.00','ds_N20_g1.10'})

    def test_both_legal_theta_encodings_but_no_general_tolerance(self):
        for task in design.build_tasks():
            ch = chunk_for(task,800)
            theta = ch['meta']['theta']
            for allowed in (theta, float(ch['meta']['slices']*ch['corr_meta']['dt'])):
                ch['corr_meta']['theta'] = allowed
                raw._validate_chunk(ch)
            for wrong in (theta+1.e-12, theta+4*math.ulp(theta), float('nan'),float('inf')):
                bad = copy.deepcopy(ch)
                bad['corr_meta']['theta'] = wrong
                with self.subTest(task=task['task_id'],theta=wrong), self.assertRaises(ValueError):
                    raw._validate_chunk(bad)
            bad = copy.deepcopy(ch)
            bad['corr_meta']['dt'] = math.nextafter(bad['corr_meta']['dt'], math.inf)
            with self.assertRaisesRegex(ValueError,'dt'):
                raw._validate_chunk(bad)
            for key in ('slices','n','n_anchors','min_buffer','anchor_grid_step'):
                bad = copy.deepcopy(ch)
                bad['corr_meta'][key] += 1
                with self.assertRaisesRegex(ValueError,key):
                    raw._validate_chunk(bad)


if __name__ == '__main__':
    unittest.main()
