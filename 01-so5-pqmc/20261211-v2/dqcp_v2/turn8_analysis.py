"""Read-only-in-input merging and weighted reanalysis of Turn 8 checkpoints."""
import hashlib,json
from pathlib import Path
import numpy as np
from . import analysis,correlators,validate_ed,high_precision,propagator,model
from .report_turn5 import exact_gaps


def merge_archives(paths,*,original_first=False):
    """Merge per-chain raw arrays, checking IDs, shapes, and stored counts."""
    if not paths:raise ValueError('no checkpoints')
    arrays=[];seen=set();keys=None
    for pos,path in enumerate(paths):
        z=np.load(path,allow_pickle=False);ids=tuple(map(int,z['chain_ids']))
        if len(ids)!=len(set(ids)) or seen.intersection(ids):raise ValueError('duplicate chain ID')
        seen.update(ids)
        current={}
        for key in z.files:
            if key=='final_step':continue
            mapped=key
            if key.startswith('worst_') and key.endswith('_score'):mapped=key+'s'
            if key.startswith('worst_') and key.endswith('_sweep'):mapped=key+'s'
            value=z[key]
            if value.ndim<1 or len(value)!=len(ids):raise ValueError(f'non-chain array {key}')
            current[mapped]=value
        if keys is None:keys=set(current)
        if set(current)!=keys:raise ValueError(f'checkpoint schema mismatch: {set(current)^keys}')
        arrays.append(current)
    merged={k:np.concatenate([a[k] for a in arrays],axis=0) for k in keys}
    order=np.argsort(merged['chain_ids']);merged={k:v[order] for k,v in merged.items()}
    if len(set(map(int,merged['chain_ids'])))!=len(merged['chain_ids']):raise ValueError('duplicate final IDs')
    return merged


def load_appended(n,*,allow_partial=True):
    source=Path(f'dqcp_v2/validation_turn7_n{n}.json');p=json.loads(source.read_text(encoding='utf8'))
    append_path=Path(f'dqcp_v2/validation_turn8_append_n{n}.json')
    d=json.loads(append_path.read_text(encoding='utf8')) if append_path.exists() else {'checkpoint_files':[],'status':'NOT_STARTED'}
    if d.get('source_sha256') and hashlib.sha256(source.read_bytes()).hexdigest()!=d['source_sha256']:raise ValueError('source metadata SHA mismatch')
    original=Path(p['raw_path'])
    if d.get('source_raw_sha256') and hashlib.sha256(original.read_bytes()).hexdigest()!=d['source_raw_sha256']:raise ValueError('original raw SHA mismatch')
    paths=[original]
    for row in d['checkpoint_files']:
        path=Path(row['path'])
        if hashlib.sha256(path.read_bytes()).hexdigest()!=row['sha256']:raise ValueError('append checkpoint SHA mismatch')
        paths.append(path)
    merged=merge_archives(paths,original_first=True);ids=tuple(map(int,merged['chain_ids']))
    if ids!=tuple(range(len(ids))) or len(ids)>144:raise ValueError('unexpected chain IDs')
    if len(ids)<144 and not allow_partial:raise ValueError('144 chains not complete')
    for block in ('B1','B2','B3'):
        if not np.all(merged[block+'_count']==100):raise ValueError('block length mismatch')
    return p,d,merged,paths


def analysis_parts(arr,pairs,dt):
    ids=tuple(map(int,arr['chain_ids']));pairs=tuple(map(tuple,pairs));keys=('weight_numerator','one_numerator','late_one_numerator','two_numerator')
    blocks={b:{k:arr[b+'_'+k] for k in keys} for b in ('B1','B2','B3')}
    raw={k:sum(blocks[b][k] for b in blocks) for k in keys}
    times=tuple(sorted({x for pair in pairs for x in pair}));lookup={t:i for i,t in enumerate(times)};indices=tuple((lookup[a],lookup[b]) for a,b in pairs)
    lags=tuple(sorted({b-a for a,b in pairs}));t=np.asarray(lags)*dt;masks=[np.asarray([b-a==lag for a,b in pairs]) for lag in lags]
    def group(m):return np.stack([m[...,mask,:,:].mean(axis=-3) for mask in masks],axis=-3)
    def conn(d):return correlators.connected_whole_chain(d['two_numerator'],d['one_numerator'],d['weight_numerator'],indices,
                    late_one_numerator=d['late_one_numerator'],deterministic_weights=False)
    return ids,blocks,raw,t,masks,group,conn


def channel_fits(arr,t,masks,window):
    n=len(arr['chain_ids']);w=sum(arr[b+'_weight_numerator'] for b in ('B1','B2','B3'));out={}
    for name in ('phi_perp','dphi','ddphi','current_J','dJ','tensor_T','dT'):
        num=sum(arr[b+'_channel_'+name] for b in ('B1','B2','B3')).real
        u=np.stack([num[:,mask].mean(axis=1) for mask in masks],axis=1);total=u.sum(axis=0);den=w.sum()
        central=total/den;loo=(total[None]-u)/(den-w)[:,None]
        try:
            fit=analysis.fit_connected(t,central,window);reps=[analysis.fit_connected(t,v,window).value for v in loo]
            snr=analysis.signal_to_noise_gate(t,central,loo,window,min_snr=2.)
            if fit.value is None or any(v is None for v in reps):raise ValueError('invalid whole-chain fit')
            reps=np.asarray(reps);se=float(np.sqrt((n-1)/n*np.sum((reps-reps.mean())**2)))
            out[name]={'status':'CONDITIONAL','value':fit.value,'se':se,'snr':snr,'loo':reps}
        except (ValueError,FloatingPointError,np.linalg.LinAlgError) as e:out[name]={'status':'UNRESOLVED_FIT','reason':str(e)}
    return out


def raw_window(arr,pairs,dt,window,op):
    ids,blocks,raw,t,masks,group,conn=analysis_parts(arr,pairs,dt);c=conn(raw);central=group(c['connected']);loo=group(c['loo']);n=len(ids)
    result={'scope':'full sample; window was selected using original 48 chains'}
    try:
        fit=analysis.fit_connected(t,central[:,op,op],window);reps=[analysis.fit_connected(t,x[:,op,op],window).value for x in loo]
        snr=analysis.signal_to_noise_gate(t,central[:,op,op],loo[:,:,op,op],window,min_snr=2.)
        if fit.value is None or any(v is None for v in reps):raise ValueError('raw fit or leave-one unresolved')
        reps=np.asarray(reps);se=float(np.sqrt((n-1)/n*np.sum((reps-reps.mean())**2)))
        j=channel_fits(arr,t,masks,window)['current_J'];result.update({'status':'CONDITIONAL','E_S':fit.value,'se':se,'snr':snr,'loo':reps})
        if j['status']=='CONDITIONAL':
            ratio=2*reps/j['loo'];result['DeltaS_J']=2*fit.value/j['value'];result['DeltaS_J_se']=float(np.sqrt((n-1)/n*np.sum((ratio-ratio.mean())**2)))
        else:result['DeltaS_J_status']='UNRESOLVED_J_FIT'
    except (ValueError,FloatingPointError,np.linalg.LinAlgError) as e:result.update({'status':'UNRESOLVED_FIT_OR_JACKKNIFE','reason':str(e)})
    return result


def heldout_window(arr,pairs,dt,window,t0,td,indices=(1,2),*,strict_turn8=True,split_boundary=None,expected_count=None):
    ids,blocks,raw,t,masks,group,conn=analysis_parts(arr,pairs,dt);n=len(ids)
    if strict_turn8:
        train_idx=np.array([i for i,k in enumerate(ids) if k<96]);valid_idx=np.array([i for i,k in enumerate(ids) if k>=96])
        complete=(ids==tuple(range(144)));scope='fresh IDs 96..143 reserved before sampling'
    elif split_boundary is not None:
        train_idx=np.array([i for i,k in enumerate(ids) if k<split_boundary]);valid_idx=np.array([i for i,k in enumerate(ids) if k>=split_boundary])
        complete=(expected_count is not None and ids==tuple(range(expected_count)));scope=f'predeclared ID split at {split_boundary}'
    else:
        split=n//2;train_idx=np.arange(split);valid_idx=np.arange(split,n);complete=False;scope='exploratory disjoint chain split'
    out={'status':'UNRESOLVED_HOLDOUT_NOT_COLLECTED','train_ids':[ids[i] for i in train_idx],
         'validation_ids':[ids[i] for i in valid_idx],'strict_holdout_complete':complete,'scope':scope}
    if len(train_idx)<4 or len(valid_idx)<4:return out
    sub=lambda ix:{k:v[ix] for k,v in raw.items()}
    sel=lambda a:np.take(np.take(a,indices,axis=-2),indices,axis=-1)
    tc=conn(sub(train_idx));vc=conn(sub(valid_idx));train=sel(group(tc['connected']));valid=sel(group(vc['connected']))
    ti=tuple(ids[i] for i in train_idx);vi=tuple(ids[i] for i in valid_idx)
    def fit(a,b,ai,bi):return analysis.heldout_gevp(t,a,b,train_ids=ai,validation_ids=bi,t0=t0,td=td,fit_window=window)
    try:
        v=fit(train,valid,ti,vi);rank=v.diagnostics.get('rank')
        out['central_status']=v.status;out['central_rank']=rank;out['central_diagnostics']=v.diagnostics
        if v.value is None or rank!=len(indices):raise ValueError('central fit or required rank unresolved')
        vec=np.asarray(v.diagnostics['vector_real'])+1j*np.asarray(v.diagnostics['vector_imag'])
        curve=np.einsum('i,tij,j->t',vec.conj(),valid,vec);vloo=sel(group(vc['loo']));curves=np.einsum('i,ctij,j->ct',vec.conj(),vloo,vec)
        snr=analysis.signal_to_noise_gate(t,curve,curves,window,min_snr=2.)
        tr=[];vr=[]
        for k,x in enumerate(tc['loo']):tr.append(fit(sel(group(x)),valid,ti[:k]+ti[k+1:],vi))
        for k,x in enumerate(vc['loo']):vr.append(fit(train,sel(group(x)),ti,vi[:k]+vi[k+1:]))
        if any(r.value is None or r.diagnostics.get('rank')!=rank for r in tr+vr):raise ValueError('retrained leave-one fit or rank unresolved')
        a=np.array([r.value for r in tr]);b=np.array([r.value for r in vr])
        variance=(len(a)-1)/len(a)*np.sum((a-a.mean())**2)+(len(b)-1)/len(b)*np.sum((b-b.mean())**2)
        out.update({'status':'CONDITIONAL' if complete or (not strict_turn8 and split_boundary is None) else 'UNRESOLVED_PARTIAL_HOLDOUT',
                    'E_S':v.value,'se':float(np.sqrt(variance)),'snr':snr,'model':v.diagnostics,'train_loo':a,'validation_loo':b})
        # The historical ratio uses J from all chains; its error uses the
        # same stratified deletions as the trained/held-out singlet fit.
        num=sum(arr[b+'_channel_current_J'] for b in ('B1','B2','B3')).real
        grouped=np.stack([num[:,mask].mean(axis=1) for mask in masks],axis=1);w=raw['weight_numerator'];total=grouped.sum(axis=0);den=w.sum()
        jf=analysis.fit_connected(t,total/den,window)
        jj=[analysis.fit_connected(t,(total-grouped[i])/(den-w[i]),window).value for i in list(train_idx)+list(valid_idx)]
        if jf.value is not None and all(x is not None for x in jj):
            rr=np.r_[2*a/np.asarray(jj[:len(a)]),2*b/np.asarray(jj[len(a):])];ra=rr[:len(a)];rb=rr[len(a):]
            vse=(len(ra)-1)/len(ra)*np.sum((ra-ra.mean())**2)+(len(rb)-1)/len(rb)*np.sum((rb-rb.mean())**2)
            out.update({'E_J':jf.value,'DeltaS_J':2*v.value/jf.value,'DeltaS_J_se':float(np.sqrt(vse))})
        # A second ratio uses J from the validation IDs only. Training
        # deletions leave J fixed; validation deletions use paired J replicas.
        vtotal=grouped[valid_idx].sum(axis=0);vden=w[valid_idx].sum()
        jvalid=analysis.fit_connected(t,vtotal/vden,window)
        jvalid_loo=[analysis.fit_connected(t,(vtotal-grouped[i])/(vden-w[i]),window).value for i in valid_idx]
        if jvalid.value is not None and all(x is not None for x in jvalid_loo):
            ra=2*a/jvalid.value;rb=2*b/np.asarray(jvalid_loo)
            vse=(len(ra)-1)/len(ra)*np.sum((ra-ra.mean())**2)+(len(rb)-1)/len(rb)*np.sum((rb-rb.mean())**2)
            out.update({'E_J_holdout':jvalid.value,'DeltaS_J_holdout':2*v.value/jvalid.value,
                        'DeltaS_J_holdout_se':float(np.sqrt(vse))})
        else:
            out['DeltaS_J_holdout_status']='UNRESOLVED_J_FIT'
    except (ValueError,FloatingPointError,np.linalg.LinAlgError) as e:out.update({'status':'UNRESOLVED_GEVP_OR_JACKKNIFE','reason':str(e)})
    return out


def weighted_means(arr):
    """Global ratio estimate and delete-one-chain errors, no Gaussian assumption."""
    w=sum(arr[b+'_weight_numerator'] for b in ('B1','B2','B3'));den=w.sum();n=len(w);out={}
    for name in ('energy','m2','S_L'):
        num=sum(arr[b+'_channel_'+name] for b in ('B1','B2','B3'));total=num.sum(axis=0);center=total/den
        dims=(n,)+(1,)*(num.ndim-1);loo=(total[None,...]-num)/(den-w).reshape(dims)
        se=np.sqrt((n-1)/n*np.sum((loo.real-loo.real.mean(axis=0))**2,axis=0))
        out[name]={'value':center.real,'imaginary':center.imag,'se':se}
    ww=arr['series_weight'];out['weight_diagnostics']={'kish_fraction':float(ww.sum()**2/(ww.size*np.sum(ww**2))),
        'minimum':float(ww.min()),'maximum':float(ww.max()),'acceptance':float(np.mean(arr['series_accept']))}
    autocorr={};drift={};block_means={}
    for k in ('energy','m2'):
        values=arr['series_'+k].real;mean=float(np.sum(ww*values)/ww.sum())
        autocorr[k]=validate_ed.integrated_autocorrelation(ww*(values-mean))
        autocorr[k]['scope']=autocorr[k].get('scope','insufficient series')+'; weighted influence and finite-chain centering'
        vals=[]
        for b in ('B1','B2','B3'):
            num=arr[b+'_channel_'+k].real;wb=arr[b+'_weight_numerator'];vals.append(num/wb)
            block_means[b+'_'+k]={'value':float(num.sum()/wb.sum()),'per_chain_min':float((num/wb).min()),
                                    'per_chain_max':float((num/wb).max())}
        d=analysis.paired_drift(vals[1][:,None],vals[2][:,None],np.ones(1))
        d13=analysis.paired_drift(vals[0][:,None],vals[2][:,None],np.ones(1))
        drift[k]={'B3_minus_B2':d.value,'se':d.error,'z':d.value/d.error if d.error else None,
                  'B3_minus_B1':d13.value,'B3_minus_B1_se':d13.error,'B3_minus_B1_z':d13.value/d13.error if d13.error else None,
                  'scope':'paired equal chain weights on block ratios; ratio bias remains'}
    out.update({'autocorrelation':autocorr,'drift':drift,'block_means':block_means})
    return out


def singlet_curves(arr,pairs,dt):
    ids,blocks,raw,t,masks,group,conn=analysis_parts(arr,pairs,dt);c=conn(raw);mean=group(c['connected']);loo=group(c['loo']);n=len(ids)
    r=loo.real;se=np.sqrt((n-1)/n*np.sum((r-r.mean(axis=0))**2,axis=0))
    return {'times':t,'value':mean.real,'imaginary':mean.imag,'se':se,'scope':'fixed equal-anchor weights; whole-chain weighted connected LOO'}


def worst_precision(arr,n,g,dt,pairs,*,bridge_weight=.25,geometry='orbital_rotating',theta0=.9):
    engine=propagator.Strang2Sym(n,g,dt);checks=[]
    for key in ('max_condition','max_cut_logdet_spread'):
        i=int(np.argmax(arr['worst_'+key+'_scores']));f=arr['worst_'+key+'_fields'][i];layers=np.stack([engine.layer(f[k][None])[0] for k in range(len(f))]);trial=model.trial_frames(n)[0];pair=max(pairs,key=lambda x:x[1]-x[0])
        physical=high_precision.decimal_check(layers,trial,int(pair[0]),int(pair[1]));bridge=high_precision.bridge_decimal_check(layers,trial,bridge_weight=bridge_weight,theta0=theta0,geometry=geometry)
        err=max(physical.get('max_abs_discrepancy',{}).values(),default=None);kappa=physical.get('max_condition')
        checks.append({'criterion':key,'chain_id':int(arr['chain_ids'][i]),'pair':pair,'physical':physical,'bridge':bridge,
                       'max_abs_error':err,'error_over_kappa':err/kappa if err is not None and kappa else None,
                       'ratio_scope':'empirical absolute entry discrepancy divided by QR diagnostic; not a forward-error bound'})
    return checks
