"""Independent gates and paired warmup prefixes for the isolated native experiment."""
import copy
import json
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
import numpy as np
from time import perf_counter
from threadpoolctl import threadpool_limits
import native_hooks as H
from spin_probe import SpinBatch, KEYS, check, digest, measure
from dqcp_v2 import model, propagator, cluster_stage1_campaign as campaign
from dqcp_v2.tests.test_turn5 import SharedHistoryTests

sa,st,co = H.sa,H.st,H.co
old = Path(sys.argv[1])
idx = int(sys.argv[2])
report = dict(job=os.environ['SLURM_JOB_ID'], inputs={}, tests={})
tests = report['tests']


def record(k,a,b,exact=False):
    a,b = np.asarray(a),np.asarray(b)
    if a.dtype.kind in 'biu':
        a,b = a.astype(float),b.astype(float)
    res = check(a,b)
    res['exact'] = bool(np.array_equal(a,b))
    tests[k] = res
    if not res['passed'] or (exact and not res['exact']):
        raise ValueError((k,res))


def compare_spin(n, rows):
    calc = SpinBatch(n,H.root/'libspin_probe.so')(rows)
    orig = [co.spin_channels_multiplet(n,*(row[k] for k in KEYS)) for row in rows]
    for k in ('components','two_point','early_one_point','late_one_point'):
        for ch in orig[0][k]:
            record('spin/'+k+'/'+ch, np.stack([r[k][ch] for r in orig]),np.stack([r[k][ch] for r in calc]))


def validate_dd():
    spec=json.loads((old/'precision/input.json').read_text())
    field = old/'precision/field.npy'
    assert digest(field)==spec['field_sha256']
    report['inputs']['dd_sha256'] = digest(field)
    p=propagator.QuadratureStrang2(4,1.,spec['dt'],backend='cpp')
    layers=p.layer(np.load(field))[:,None]
    pairs=spec['pairs']
    trial=model.trial_frames(4)[0][None]
    def evaluate(fn):
        with patch.object(st,'_qr_history',fn):
            w=sa.bridge_log_weights(layers,trial,bridge_weight=spec['bridge_weight'])
            return st.unequal_time_greens_qr_many(layers,trial,pairs),w
    a,wa=evaluate(H.reference_history)
    b,wb=evaluate(H.history)
    assert a['dd_promoted_chains']==b['dd_promoted_chains']==(0,)
    report['dd'] = [dict(condition=float(v['chain_max_condition'][0]),spread=float(v['chain_max_cut_logdet_spread'][0])) for v in (a,b)]
    for k in ('log_target','log_components','reweight'):
        record(k,wa[k],wb[k])
    for k in KEYS:
        record('DD/'+k,*[np.stack([r[k] for r in v['pairs']]) for v in (a,b)])
    compare_spin(4,b['pairs'])


def fock():
    def spin(n,*xs):
        return SpinBatch(n,H.root/'libspin_probe.so')([dict(zip(KEYS,xs))])[0]
    suite=unittest.TestSuite(SharedHistoryTests(k) for k in
        ('test_multiplet_fixed_field_full_fock','test_ell2_components_against_spin_factorized_fock'))
    with patch.object(co,'spin_channels_multiplet',spin),patch.object(st,'_qr_history',H.history):
        result=unittest.TextTestRunner(verbosity=2).run(suite)
    if not result.wasSuccessful() or result.skipped:
        raise AssertionError('Fock replay failed')
    report['fock_tests'] = result.testsRun


def prefix(n,r):
    ref=old/'release/full'/f'N{n}_r{r}'/'greens'
    meta=json.loads((ref/'timing.json').read_text())
    spec=campaign.STAGE1_SPECS[f'N{n}_g1.0']
    plan=campaign.build_point_plans(spec)['main']
    prop=propagator.QuadratureStrang2(n,1.,spec['dt'],backend='cpp')
    a=sa.SlicePCNSampler(prop,meta['slices'],meta['seed'],meta['task_id'],meta['chain_ids'],
                        warmup=meta['warmup'],collective_step=.25)
    b=copy.deepcopy(a)
    measures={'ref':[],'native':[]}
    for step in range(8):
        for mode in (['native','ref'] if step%2 else ['ref','native']):
            start=perf_counter()
            if mode=='ref':
                refmask=a.sweep()
            else:
                with patch.object(st,'_qr_history',H.history):
                    mask=H.sweep(b)
            measures[mode].append(perf_counter()-start)
        record(str(step)+'/accept',refmask,mask,True)
        for k in ('log_target','reweight','steps','collective_steps','layers','fields'):
            record(str(step)+'/'+k,getattr(a,k),getattr(b,k), k not in ('log_target','reweight'))
        if [r.bit_generator.state for r in a.rng]!=[r.bit_generator.state for r in b.rng]:
            raise AssertionError('RNG differs')
    report['sweep_s']=measures
    report['prefix_ratio']=float(np.median(measures['ref'])/np.median(measures['native']))
    pairs=plan['pairs']
    green=st.unequal_time_greens_qr_many
    x=green(a.layers,a.trial,pairs)
    with patch.object(st,'_qr_history',H.history):
        y=green(b.layers,b.trial,pairs)
    assert x['dd_promoted_chains']==y['dd_promoted_chains']
    for key in KEYS:
        record('prefix/'+key,*[np.stack([r[key] for r in v['pairs']]) for v in (x,y)])
    compare_spin(n,y['pairs'])
    print('prefix ratio',report['prefix_ratio'])
    measure(ref,H.root/'libspin_probe.so',Path(f'spin_{idx}.json'))


with threadpool_limits(limits=1):
    if idx==4:
        fock()
        validate_dd()
    else:
        prefix((8,12)[idx%2],idx//2)
report['max_scaled'] = max(v['max_scaled'] for v in tests.values())
print('PASS',report['max_scaled'])
Path(f'checks_{idx}.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
