"""Recompute split GEVP through the historical Stage-1 implementation."""
import argparse
import importlib.util
import json
from pathlib import Path
import numpy as np
from frontend import analysis
from frontend.operators import widths


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stage',type=Path);p.add_argument('folder',type=Path);p.add_argument('result',type=Path)
    a=p.parse_args()
    spec=importlib.util.spec_from_file_location('old_stage',a.stage)
    stage=importlib.util.module_from_spec(spec);spec.loader.exec_module(stage)
    result=json.loads(a.result.read_text()); plan=result['plan']
    ids=plan['train']+plan['valid']
    inputs=[analysis._load(a.folder/f'chain-{i}') for i in ids]
    cfg=inputs[0][0]['config']; pairs=np.array(cfg['pairs']); lags=sorted(set(pairs[:,1]-pairs[:,0]))
    def block(key): return np.stack([sum(row[b][key] for b in analysis.BLOCKS) for _,_,row,_ in inputs])
    w=block('weight'); one=block('singlet_one'); two=block('singlet_two')
    ci=[n for n,_ in widths(cfg['n'])].index('current_J'); spin=block('spin')[:,:,ci]
    times=np.array(lags)*cfg['dt']; channel=np.stack([spin[:,pairs[:,1]-pairs[:,0]==lag].mean(axis=1) for lag in lags],axis=1)
    jcurve=(stage.sums(channel)/stage.sums(w)[:,None]).real
    j=stage.fit(times,jcurve,plan['current_window'])
    p0=dict(pairs=cfg['pairs'],lags=lags,primary_ir_indices=[cfg['relatives'].index(k) for k in plan['modes']],
            training_t0=plan['t0'],training_td=plan['td'],singlet_fit_window=plan['singlet_window'])
    arrays=dict(weight_numerator=w,one_numerator=one,late_one_numerator=one,two_numerator=two)
    n=len(plan['train']); tr=stage.connected(arrays,np.arange(n),p0)
    va=stage.connected(arrays,np.arange(n,len(ids)),p0)
    if len(plan['valid'])!=n: raise ValueError('historical swapped helper expects equal-size halves')
    actual={'primary':stage.singlet(tr,va,times,p0,j),
            'swapped':stage.singlet(va,tr,times,p0,j,True)}
    diff={}
    for arm in actual:
        expected=result[arm]['estimates']
        diff[arm]={}
        for old,new in (('E_S','E_S'),('DeltaS_J','2E_S_over_E_J')):
            z=np.array(actual[arm][old]);q=np.array([expected[new]['value'],expected[new]['se']])
            diff[arm][old]=float(np.max(abs(z-q)))
            if not np.allclose(z,q,rtol=1e-11,atol=1e-11): raise AssertionError((arm,old,z,q))
    print(json.dumps(dict(stage_estimates=actual,max_absolute_differences=diff),indent=2))


if __name__=='__main__':main()
