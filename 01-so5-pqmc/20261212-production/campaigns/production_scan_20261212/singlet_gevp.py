"""Exploratory split-chain singlet GEVP and paired 2 E_S / E_J.

This independent analysis consumes completed v4 checkpoints, never changes
the solver, and does not establish equilibration or a lowest energy gap.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from frontend import analysis
from frontend.operators import widths
from analyze_checkpoints import verify_registration


def se_strat(values, strata):
    """Delete-one SE, each stratum centred on its own replicas."""
    return float(np.sqrt(sum((len(s)-1)/len(s)*np.sum((values[s]-np.mean(values[s]))**2)
                             for s in strata)))


def _rows(inputs, ids):
    lookup={item[1]['chain_id']:item for item in inputs}
    return [lookup[i] for i in ids]


def matrices(inputs, ids, modes):
    """Cross-chain product subtraction separately at each physical endpoint pair."""
    rows=_rows(inputs,ids); cfg=rows[0][0]['config']
    weights=np.array([sum(row[b]['weight'] for b in analysis.BLOCKS) for _,_,row,_ in rows])
    one=np.stack([sum(row[b]['singlet_one'] for b in analysis.BLOCKS) for _,_,row,_ in rows])
    two=np.stack([sum(row[b]['singlet_two'] for b in analysis.BLOCKS) for _,_,row,_ in rows])
    pairs=np.array(cfg['pairs']); _,indices=np.unique(pairs,return_inverse=True)
    early,late=indices.reshape(-1,2).T
    one=one[:,:,modes];two=two[:,:,modes,:][:,:,:,modes]
    a=one[:,late,:,None];b=one[:,early,None,:]
    w=weights.sum(); den=w*w-np.dot(weights,weights)
    if not np.isfinite(den) or den<=0: raise ValueError('invalid cross-chain denominator')
    cross=(a.sum(axis=0)*b.sum(axis=0)-(a*b).sum(axis=0))/den
    matrix=two.sum(axis=0)/w-cross
    lags=sorted(set(pairs[:,1]-pairs[:,0]))
    curves=np.stack([matrix[(pairs[:,1]-pairs[:,0])==lag].mean(axis=0) for lag in lags])
    return np.array(lags)*cfg['dt'],curves


def current(inputs, ids):
    rows=_rows(inputs,ids); cfg=rows[0][0]['config']
    ci=[n for n,_ in widths(cfg['n'])].index('current_J')
    weights=np.array([sum(row[b]['weight'] for b in analysis.BLOCKS) for _,_,row,_ in rows])
    x=np.stack([sum(row[b]['spin'][:,ci] for b in analysis.BLOCKS) for _,_,row,_ in rows]).sum(axis=0)/weights.sum()
    pairs=np.array(cfg['pairs']); lags=sorted(set(pairs[:,1]-pairs[:,0]))
    return np.array(lags)*cfg['dt'],np.array([x[(pairs[:,1]-pairs[:,0])==lag].mean() for lag in lags])


def fit(times, curve, window):
    mask=(times>=window[0]-1e-10)&(times<=window[1]+1e-10)&(times>0)
    t=times[mask]; x=curve[mask].real
    if len(t)<3 or not np.isfinite(x).all() or np.any(x<=0):
        raise ValueError('fit requires >=3 finite positive real values')
    centre=t-t.mean(); result=-float(np.dot(np.log(x),centre)/np.dot(centre,centre))
    if not math.isfinite(result) or result<=0: raise ValueError('nonpositive fitted gap')
    return result


def vector(times, mat, t0, td, max_condition):
    idx=[]
    for t in (t0,td):
        matches=np.flatnonzero(np.isclose(times,t,atol=1e-10,rtol=0))
        if len(matches)!=1: raise ValueError('GEVP time absent or ambiguous')
        idx.append(int(matches[0]))
    a,b=mat[idx[0]],mat[idx[1]]
    skew=float(max(np.linalg.norm(a-a.conj().T),np.linalg.norm(b-b.conj().T)))
    ah=(a+a.conj().T)*.5; bh=(b+b.conj().T)*.5
    eig=np.linalg.eigvalsh(ah); scale=float(np.max(abs(eig)))
    if not np.isfinite(eig).all() or eig[0]<=0 or scale/eig[0]>max_condition:
        raise ValueError('GEVP metric not positive definite or exceeds condition limit; eigenvalues='+str(eig.tolist()))
    eigenvalues,vectors=eigh(bh,ah)
    return vectors[:,-1],dict(metric_eigenvalues=eig.tolist(),metric_condition=float(scale/eig[0]),
                               eigenvalues=eigenvalues.tolist(),antihermitian_frobenius=skew)


def orientation(inputs, train, valid, modes, plan):
    allids=train+valid; replicas=[None]+allids
    estimates=[]; records=[]
    for removed in replicas:
        tr=[i for i in train if i!=removed]; va=[i for i in valid if i!=removed]
        whole=[i for i in allids if i!=removed]
        try:
            times,mt=matrices(inputs,tr,modes); times2,mv=matrices(inputs,va,modes)
            tj,j=current(inputs,whole)
            if not (np.array_equal(times,times2) and np.array_equal(times,tj)):
                raise ValueError('incompatible physical time grids')
            v,diag=vector(times,mt,plan['t0'],plan['td'],plan['max_metric_condition'])
            curve=np.einsum('i,tij,j->t',v.conj(),mv,v)
            es=fit(times,curve,plan['singlet_window']);ej=fit(times,j,plan['current_window'])
            estimates.append((es,ej,2*es/ej))
            records.append(dict(deleted_chain=removed,status='OK',metric=diag,
                                max_projected_imag=float(np.max(np.abs(curve.imag))),
                                E_S=es,E_J=ej,ratio=2*es/ej))
        except (ValueError,np.linalg.LinAlgError) as exc:
            estimates.append(None); records.append(dict(deleted_chain=removed,status='FAILED',error=str(exc)))
    if any(x is None for x in estimates):
        return dict(status='UNRESOLVED',reason='at least one central or delete-one analysis failed',replicas=records)
    x=np.asarray(estimates); n=len(train)
    strata=[np.arange(0,n),np.arange(n,n+len(valid))]
    return dict(status='EXPLORATORY',estimates={k:dict(value=float(x[0,i]),se=se_strat(x[1:,i],strata))
                for i,k in enumerate(('E_S','E_J','2E_S_over_E_J'))},replicas=records)


def run(folder, campaign_pin, plan, plan_pin):
    raw=Path(plan).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=plan_pin: raise ValueError('analysis plan pin mismatch')
    p=json.loads(raw); expected={'train','valid','modes','t0','td','singlet_window','current_window','max_metric_condition'}
    if set(p)!=expected: raise ValueError('unexpected or missing plan fields')
    train,valid=p['train'],p['valid']
    if (len(train)<4 or len(valid)<4 or any(type(i)!=int or i<0 for i in train+valid)
            or len(set(train+valid))!=len(train+valid)):
        raise ValueError('training and validation need disjoint registered chains, at least four each')
    if (not 0<p['t0']<p['td'] or not p['max_metric_condition']>1 or
            any(len(p[k])!=2 or not 0<p[k][0]<p[k][1] for k in ('singlet_window','current_window'))):
        raise ValueError('invalid GEVP times, windows or metric threshold')
    folder=Path(folder).resolve(strict=True)
    paths=[folder/f'chain-{i}' for i in train+valid]
    inputs=analysis._checked([analysis._load(path) for path in paths])
    registration=verify_registration(folder,inputs,campaign_pin)
    cfg=inputs[0][0]['config']
    if (not p['modes'] or len(set(p['modes']))!=len(p['modes']) or
            any(i not in cfg['relatives'] for i in p['modes'])):
        raise ValueError('requested singlet modes absent or repeated')
    modes=[cfg['relatives'].index(i) for i in p['modes']]
    result=dict(schema='dqcp-split-gevp-exploratory/1',status='NOT_LOCKABLE_EXPLORATORY',plan=p,
       plan_sha256=plan_pin,registration=registration,sources=[i[1] for i in inputs],
       primary=orientation(inputs,train,valid,modes,p),
       swapped=orientation(inputs,valid,train,modes,p),
       scope='Fixed split and windows; swapped orientation shares chains and is not an independent sample. No convergence or lowest-gap certification.',
       estimator='Per-pair cross-chain weighted product subtraction; then anchor average. Whole-chain stratified delete-one; retrain GEVP for each training deletion and refit paired 2 E_S/E_J for every deletion.')
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path);p.add_argument('campaign_pin');p.add_argument('plan',type=Path)
    p.add_argument('plan_pin');p.add_argument('output',type=Path)
    a=p.parse_args()
    if a.output.exists(): raise FileExistsError(a.output)
    result=run(a.folder,a.campaign_pin,a.plan,a.plan_pin)
    with a.output.open('x',encoding='utf8') as f: json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(dict(output=str(a.output),primary=result['primary']['status'],swapped=result['swapped']['status'])))


if __name__=='__main__': main()
