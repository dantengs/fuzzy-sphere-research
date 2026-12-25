"""Check all DD events on the full trajectories after a concurrent DD validation update."""
import importlib.util
from pathlib import Path
import json,os,sys,unittest
from unittest.mock import patch
from time import perf_counter
import numpy as np
import native_hooks as H
from spin_probe import digest,SpinBatch,KEYS
from dqcp_v2 import model,stabilization as st,propagator,cluster_stage1_campaign as camp,_dd_linalg


def load(module,file):
    spec=importlib.util.spec_from_file_location('dqcp_v2.'+module,H.root/'live'/file)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


old,i=Path(sys.argv[1]),int(sys.argv[2])
new=load('revised','stabilization.py')
tests=load('newtests','test_dd_projector_residual.py')
with patch.object(tests,'stabilization',new):
    suite=unittest.defaultTestLoader.loadTestsFromModule(tests)
    result=unittest.TextTestRunner(verbosity=2).run(suite)
    assert result.wasSuccessful() and result.testsRun==2
if i<2:
    n=8
    group=old/'release/full/N8_r0/greens'
    with np.load(group/'checkpoint.npz') as ck, np.load(group/'trace.npz') as trace:
        sweep=int(ck['worst_max_condition_sweeps'][i])
        assert np.flatnonzero(trace['dd_flags'][:,i]).tolist()==[sweep//2-1]
        x=ck['worst_max_condition_fields'][i]
    spec=camp.STAGE1_SPECS['N8_g1.0']
    pairs=camp.build_point_plans(spec)['main']['pairs']
    chain=i
else:
    n=4
    spec=json.loads((old/'precision/input.json').read_text())
    x=np.load(old/'precision/field.npy')
    pairs=spec['pairs']
    sweep=43
    chain=24
prop=propagator.QuadratureStrang2(n,1.,spec['dt'],backend='cpp')
layers=prop.layer(x)[:,None]
trial=model.trial_frames(n)[0][None]
rows={}
for key,fn in [('current',st._qr_history),('native',H.history)]:
    with patch.object(st,'_qr_history',fn):
        before=st.unequal_time_greens_qr_many(layers,trial,pairs)
        record={}
        def validate(*args):
            start=perf_counter()
            with patch.object(_dd_linalg,'dd_matmul',wraps=_dd_linalg.dd_matmul) as mm:
                result=new._validate_dd_cuts(*args)
                record.update(cuts_rechecked=mm.call_count,residual=result[0],elapsed=perf_counter()-start)
            return result
        with patch.object(st,'_validate_dd_cuts',validate):
            after=st.unequal_time_greens_qr_many(layers,trial,pairs)
        assert before['dd_promoted_chains']==after['dd_promoted_chains']==(0,)
        assert np.array_equal(before['density'],after['density'])
        for a,b in zip(before['pairs'],after['pairs']):
            for k in KEYS:
                assert np.array_equal(a[k],b[k])
        rows[key]=record
data=dict(n=n,chain=chain,step=sweep,job=os.environ['SLURM_JOB_ID'],tests=2,green_inputs_exact=True,
          pairs=len(pairs),check=rows,sha256=digest(H.root/'live/stabilization.py'))
print(data)
(H.root/'live'/f'replay_{i}.json').write_text(json.dumps(data,indent=2)+'\n')
