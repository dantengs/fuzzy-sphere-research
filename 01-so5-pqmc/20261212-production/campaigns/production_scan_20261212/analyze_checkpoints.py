"""Independent-chain diagnostics for full dqcp_standalone checkpoint directories.

Single- and multi-anchor curves; no adaptive selection or physical PASS verdict.
Requires the matching frozen release's src on PYTHONPATH.
"""
import argparse
from hashlib import sha256
import itertools
import json
import math
from pathlib import Path
import re

import numpy as np
from frontend import analysis
from frontend.archive import generation
from frontend.operators import widths
from frontend.statistics import connected

STATIC_KEYS=('bridges','op_row','op_value','rho','u_hat','w0','w_anti')


def static_identity(meta):
    arrays=meta['arrays']
    if any(k not in arrays for k in STATIC_KEYS):
        raise ValueError('missing static table identities')
    return {k:arrays[k] for k in STATIC_KEYS}


def verify_registration(folder, inputs, pin):
    """Check externally pinned campaign and the attempt that wrote each final generation."""
    folder=Path(folder).resolve(strict=True)
    campaign_file=folder.parent/'campaign.json'
    raw=campaign_file.read_bytes()
    if not re.fullmatch(r'[0-9a-f]{64}',pin) or sha256(raw).hexdigest()!=pin:
        raise ValueError('campaign pin mismatch')
    campaign=json.loads(raw)
    point=campaign['points'][folder.name]
    expected=point['chains']
    if not expected or len(set(expected))!=len(expected) or any(type(x)!=int or x<0 for x in expected):
        raise ValueError('invalid registered chain list')
    found={row[1]['chain_id'] for row in inputs}
    present={p.name for p in folder.glob('chain-*') if p.is_dir()}
    if found!=set(expected) or len(inputs)!=len(expected) or present!={f'chain-{i}' for i in expected}:
        raise ValueError('incomplete or unexpected chain set')
    for meta,source,_,_ in inputs:
        cid=source['chain_id'];path=folder/f'chain-{cid}'
        if path.resolve(strict=True)!=path:
            raise ValueError('redirected chain')
        if (meta['config']!=dict(point['cfg'],chain_id=cid) or
                any(source[k]!=campaign[k] for k in ('binary_sha256','blas_sha256'))):
            raise ValueError('chain does not match registered configuration or executable')
        attempt=source['attempt']
        if not re.fullmatch(r'[0-9a-f]{32}',attempt):
            raise ValueError('invalid generation attempt')
        log=json.loads((path/'logs'/(attempt+'.json')).read_text(encoding='utf8'))
        if (log['status']!='COMPLETE' or log['exit_code']!=0 or log['attempt_id']!=attempt or
                log['snapshot']!=campaign['release_sha256'] or log['config_sha256']!=point['config_sha256'] or
                any(log[k]!=source[k] for k in ('run_id','binary_sha256','blas_sha256')) or
                int(log['slurm']['ARRAY_TASK_ID'])!=cid or
                log['solver']['sweeps']!=meta['config']['warmup']+3*meta['config']['block_length']*meta['config']['measure_every'] or
                log['solver']['measurements']!=3*meta['config']['block_length']):
            raise ValueError('final-generation launch provenance failed')
        job=log['slurm']['JOB_ID']
        if not re.fullmatch(r'[0-9]+',job):
            raise ValueError('invalid job identifier')
        audit=(folder/'audit'/(job+'.log')).read_text(encoding='utf8')
        if re.findall(r'(?m)^exit=([0-9]+)(?:\s|$)',audit)!=['0']:
            raise ValueError('worker job success audit missing')
    return dict(campaign_sha256=pin,release_sha256=campaign['release_sha256'],point=folder.name,
                expected_chains=expected,status='REGISTERED_ATTEMPTS_SUCCEEDED')


def se(values):
    if len(values) < 3:
        return None
    v=np.asarray(values)
    return np.sqrt((len(v)-1)/len(v)*np.sum((v-v.mean(axis=0))**2,axis=0))


def geometric_keys(cfg):
    dt=cfg['dt']; L=cfg['slices']
    return [tuple(round((2*x-L)*dt/2,10) for x in p) for p in cfg['pairs']]


def curves(inputs, block):
    cfg=inputs[0][0]['config']; keys=('spin','spin_one','singlet_one','singlet_two')
    selected=analysis.BLOCKS if block=='all' else (block,)
    def sums(key):
        x=np.stack([sum(row[b][key] for b in selected) for _,_,row,_ in inputs])
        if len(inputs)>=3:
            return np.concatenate((x.sum(axis=0,keepdims=True),analysis._without_each(x)))
        return x.sum(axis=0,keepdims=True)
    w=sums('weight')
    vals={}
    for key in keys:
        x=sums(key)
        vals[key]=x/w.reshape((-1,)+(1,)*(x.ndim-1))
    sub=connected(vals,cfg)
    names=[x[0] for x in widths(cfg['n'])]
    out={name:vals['spin'][...,i] for i,name in enumerate(names)}
    out['phi_para']=sub['phi_para']
    for i,k in enumerate(cfg['relatives']): out[f'singlet_{k}']=sub['singlet'][...,i,i]
    dt=cfg['dt']; pairs=cfg['pairs']
    lags=sorted({b-a for a,b in pairs})
    grouped={name:np.stack([a[:,[i for i,(x,y) in enumerate(pairs) if y-x==lag]].mean(axis=1)
                             for lag in lags],axis=1) for name,a in out.items()}
    return np.array([lag*dt for lag in lags]),grouped


def fit(times, values, window):
    mask=(times >= window[0]-1e-10)&(times <= window[1]+1e-10)&(times>0)
    t=times[mask]; x=values[:,mask].real
    if len(t)<3: return dict(status='INSUFFICIENT_TIMES',gap=None,se=None),None
    if not np.isfinite(x).all() or np.any(x<=0):
        return dict(status='NONPOSITIVE_OR_NONFINITE',gap=None,se=None),None
    tc=t-t.mean(); gaps=-(np.log(x)@tc)/(tc@tc)
    error=se(gaps[1:])
    slopes=-np.diff(np.log(x),axis=1)/np.diff(t)
    slope_error=se(slopes[1:])
    contrast=slopes[:,-1]-slopes[:,0]
    contrast_error=se(contrast[1:])
    signal_error=se(x[1:])
    imag_error=se(values[:,mask].imag[1:])
    return dict(status='EMPIRICAL' if error is not None else 'INSUFFICIENT_CHAINS',
                gap=float(gaps[0]),se=None if error is None else float(error),
                times=t.tolist(),method='equal-weight log-linear; window supplied before analysis',
                signal=x[0].tolist(),signal_se=None if signal_error is None else signal_error.tolist(),
                imag=values[0,mask].imag.tolist(),imag_se=None if imag_error is None else imag_error.tolist(),
                adjacent_gaps=slopes[0].tolist(),adjacent_gaps_se=None if slope_error is None else slope_error.tolist(),
                last_minus_first=float(contrast[0]),
                last_minus_first_se=None if contrast_error is None else float(contrast_error)),gaps


def load_group(paths, windows, pin=None):
    inputs=analysis._checked([analysis._load(p) for p in paths])
    cfg=inputs[0][0]['config']; n=len(inputs)
    parent=Path(paths[0]).parent
    if any(Path(path).parent!=parent for path in paths):
        raise ValueError('chains must belong to one registered point')
    if not pin and n>1:
        raise ValueError('multiple chains require an externally pinned campaign')
    registration=(verify_registration(parent,inputs,pin) if pin else
                  dict(status='INCOMPLETE_OR_EXIT_UNVERIFIED'))
    row=dict(n_chains=n,config=cfg,versions=inputs[0][0]['versions'],
        sources=[x[1] for x in inputs], status=registration['status'],registration=registration,
        static_identity=static_identity(inputs[0][0]),
        numerical_certificate='UNRESOLVED_LONG_PRODUCT_CERTIFICATE',
        measurement_count_per_chain=3*cfg['block_length'])
    streams=[x[0]['arrays']['rng_state'] for x in inputs]
    diagnostics=[]; w_all=[]
    paths_by_run={json.loads((Path(p)/'input.json').read_text())['run_id']:p for p in paths}
    for meta,source,blocks,series in inputs:
        path=paths_by_run[source['run_id']]
        _,data=generation(Path(path))
        w=series['weight'];w_all.extend(w.tolist())
        numbers={}
        for key in ('condition','spread','qr_residual','projector_residual','dd','refined'):
            if key not in data: numbers[key]=None;continue
            arr=np.asarray(data[key])
            if not np.isfinite(arr).all(): raise ValueError('nonfinite diagnostic '+key)
            numbers[key]=dict(shape=list(arr.shape),max=float(arr.max()) if arr.size else None,
                              sum=float(arr.sum()) if key in ('dd','refined') else None)
        state=np.asarray(data['_state'])
        numbers['near_replays']=int(state[1]);numbers['reference_replays']=int(state[2])
        diagnostics.append(dict(source=source,mean_acceptance=float(series['accept'].mean()),
          weight_kish=analysis._kish(w),numerics=numbers))
    row['chains']=diagnostics
    row['weight_kish_pooled']=analysis._kish(np.array(w_all))
    row['split_rhat']={k:analysis._split_rhat([s[k].real for *_,s in inputs]) for k in ('energy','m2','weight')}
    row['autocorrelation']={}
    for k in ('energy','m2'):
        allweights=sum(float(r[b]['weight']) for _,_,r,_ in inputs for b in analysis.BLOCKS)
        avg=sum(r[b][k][0] for _,_,r,_ in inputs for b in analysis.BLOCKS)/allweights
        row['autocorrelation'][k]=[analysis._autocorrelation(s['weight']*(s[k].real-avg.real)) for *_,s in inputs]
    scalar_deletes={}
    row['scalar_blocks']={}
    for block in ('all','B1','B2','B3'):
        selected=analysis.BLOCKS if block=='all' else (block,)
        weight=np.array([sum(r[b]['weight'] for b in selected) for _,_,r,_ in inputs])
        row['scalar_blocks'][block]={}
        for key in ('energy','m2'):
            num=np.array([sum(r[b][key][0] for b in selected) for _,_,r,_ in inputs])
            val=num.sum()/weight.sum()
            loo=(analysis._without_each(num)/analysis._without_each(weight)) if n>=3 else None
            err=se(loo.real) if loo is not None else None
            scalar_deletes[block,key]=loo
            row['scalar_blocks'][block][key]=dict(real=float(val.real),imag=float(val.imag),
                                                   se=None if err is None else float(err))
    row['scalar_B3_minus_B1']={}
    for key in ('energy','m2'):
        delta=row['scalar_blocks']['B3'][key]['real']-row['scalar_blocks']['B1'][key]['real']
        a,b=scalar_deletes['B3',key],scalar_deletes['B1',key]
        err=None if a is None else se((a-b).real)
        row['scalar_B3_minus_B1'][key]=dict(delta=delta,se=None if err is None else float(err),
                                             status='EMPIRICAL_PAIRED' if err is not None else 'INSUFFICIENT_CHAINS')
    extracted={}; raw={}
    for block in ('all','B1','B2','B3'):
        times,data=curves(inputs,block)
        blockrow={}; raw[block]={}
        for channel,x in data.items():
            serr=se(x[1:].real)
            series=dict(real=x[0].real.tolist(),imag=x[0].imag.tolist(),
                se_real=None if serr is None else serr.tolist())
            fits={}
            for window in windows:
                name=f'{window[0]:g}:{window[1]:g}'
                fits[name],raw[block][channel,name]=fit(times,x,window)
            blockrow[channel]=dict(series=series,windows=fits)
        extracted[block]=blockrow
    row['times']=times.tolist();row['curves']=extracted
    drift={}
    for channel,name in raw['all']:
        x,y=raw['B3'][channel,name],raw['B1'][channel,name]
        key=f'{channel}|{name}'
        if x is None or y is None: drift[key]=dict(status='UNRESOLVED');continue
        d=x-y; e=se(d[1:])
        drift[key]=dict(delta=float(d[0]),se=None if e is None else float(e),
                        status='EMPIRICAL_PAIRED' if e is not None else 'INSUFFICIENT_CHAINS')
    row['B3_minus_B1_gap']=drift
    return row,streams


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--group',action='append',required=True,help='NAME=directory containing chain-* or chain directory')
    p.add_argument('--pin',action='append',default=[],help='NAME=externally recorded SHA256 of the corresponding campaign.json')
    p.add_argument('--window',action='append',default=[],help='positive tau interval START:END')
    p.add_argument('--output',required=True,type=Path)
    a=p.parse_args();windows=[]
    for w in a.window:
        lo,hi=map(float,w.split(':'))
        if not (math.isfinite(lo) and math.isfinite(hi) and 0 < lo < hi):raise ValueError('invalid window')
        windows.append((lo,hi))
    pins={}
    for spec in a.pin:
        name,pin=spec.split('=',1)
        if not name or name in pins:raise ValueError('duplicate/empty pin label')
        pins[name]=pin
    groups={}; allstreams=set()
    for spec in a.group:
        name,path=spec.split('=',1);folder=Path(path)
        if not name or name in groups:raise ValueError('duplicate/empty group')
        paths=sorted(folder.glob('chain-*')) if not (folder/'input.json').is_file() else [folder]
        if not paths:raise ValueError('group has no chains: '+str(folder))
        result,states=load_group(paths,windows,pins.get(name))
        if allstreams.intersection(states):raise ValueError('duplicate RNG state across groups')
        allstreams.update(states); groups[name]=result
    if set(pins)-set(groups):raise ValueError('pin supplied for unknown group')
    if len(groups)>1 and any(x['status']!='REGISTERED_ATTEMPTS_SUCCEEDED' for x in groups.values()):
        raise ValueError('group comparisons require externally pinned campaign and successful attempts for all groups')
    first=next(iter(groups.values()))
    for name,group in groups.items():
        cfg=group['config'];base=first['config']
        if any(cfg[k]!=base[k] for k in ('n','g','relatives','bridge_weight','bridge_theta0',
                                         'bridge_geometry','max_condition','max_residual','dd_threshold')) or group['versions']!=first['versions']:
            raise ValueError('incompatible physics or implementation: '+name)
        if sorted(geometric_keys(cfg))!=sorted(geometric_keys(base)):
            raise ValueError('physical centre-relative endpoint mismatch: '+name)
        if group['static_identity']!=first['static_identity']:
            raise ValueError('static table identity mismatch: '+name)
        if any(group['sources'][0][k]!=first['sources'][0][k] for k in ('binary_sha256','blas_sha256')):
            raise ValueError('different binaries or BLAS: '+name)
    comparisons={}
    for (na,ga),(nb,gb) in itertools.combinations(groups.items(),2):
        bychannel={}
        for key in ('energy','m2'):
            v=ga['scalar_blocks']['all'][key];z=gb['scalar_blocks']['all'][key]
            err=None if v['se'] is None or z['se'] is None else math.hypot(v['se'],z['se'])
            bychannel[key]=dict(delta=z['real']-v['real'],se=err,
                                status='INDEPENDENT_GROUPS' if err is not None else 'INSUFFICIENT_CHAINS')
        for ch,record in ga['curves']['all'].items():
            for window,v in record['windows'].items():
                z=gb['curves']['all'][ch]['windows'][window]
                if v['gap'] is None or z['gap'] is None:continue
                err=None if v['se'] is None or z['se'] is None else math.hypot(v['se'],z['se'])
                bychannel[f'{ch}|{window}']=dict(delta=z['gap']-v['gap'],se=err,
                     status='INDEPENDENT_GROUPS' if err is not None else 'INSUFFICIENT_CHAINS')
        comparisons[f'{nb}_minus_{na}']=bychannel
    result=dict(scope='Exploratory diagnostics; no thermalization, convergence or lowest-gap claim.',
      lockability='NOT_LOCKABLE_EXPLORATORY',
      groups=groups,comparisons=comparisons,
      comparison_scope='Independent PCG64 streams; same N,g,relatives, software and centred physical endpoint coordinates.',
      error_scope='Whole-chain jackknife; block gap differences use paired deletions; groups use independent SE quadrature.',
      limitations=['Kish ESS ignores serial correlation','Rhat is unweighted and empirical',
      'fixed windows do not establish spectral plateau','large-product numerical certificate unresolved',
      'only diagonal singlet correlators; no GEVP or correlated 2 E_S / E_J',
      'connected ratio uses same-chain product of means; no nonlinear finite-chain bias correction',
      'singlet connected subtraction differs from historical cross-chain estimator'])
    if a.output.exists():raise FileExistsError(a.output)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    print(json.dumps({'output':str(a.output),'groups':{k:v['n_chains'] for k,v in groups.items()}}))

if __name__=='__main__':main()
