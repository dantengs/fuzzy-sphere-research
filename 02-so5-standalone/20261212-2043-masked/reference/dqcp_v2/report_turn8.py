"""Truthful partial-or-complete Turn 8 report from immutable chain archives."""
import json,hashlib,traceback
from pathlib import Path
import numpy as np
from . import analysis
from .campaign_turn5 import _json
from .report_turn5 import fmt,exact_gaps
from .turn8_analysis import load_appended,merge_archives,analysis_parts,channel_fits,raw_window,heldout_window,weighted_means,singlet_curves,worst_precision
from .turn8_gates import fit_readiness,raw_bonferroni,exact_window_consistency
from .turn8_dt_diagnostics import compare_dt_archives


def _fit_table(arr,pairs,dt,window,refs):
    ids,b,r,t,m,g,c=analysis_parts(arr,pairs,dt);fits=channel_fits(arr,t,m,window)
    for name,refname in (('phi_perp','phi'),('current_J','J'),('tensor_T','T')):
        q=fits[name];ed=refs.get(refname,{}).get('gap')
        q['ED_gap']=ed;q['z_vs_ED']=(q['value']-ed)/q['se'] if ed is not None and q.get('se') else None
        q['comparison_scope']='finite-dt/finite-Theta fit versus infinite-projection ED; conditional only'
        q.pop('loo',None)
    for name in fits:fits[name].pop('loo',None)
    return fits


def _subset(arr,mask):return {k:v[mask] for k,v in arr.items()}


def full_ed_family(arr,pairs,dt,exact,equal):
    """Restore original per-pair, per-matrix-element and equal-time family."""
    if len(pairs)!=40 or len({tuple(pair) for pair in pairs})!=40:
        raise ValueError('expected 40 distinct declared anchor pairs')
    ids,_,raw,_,_,_,conn=analysis_parts(arr,pairs,dt);c=conn(raw)
    family={'singlet':{'value':c['connected'].real,'se':c['se'],
                       'finite_theta_ED':np.asarray(exact['singlet_connected']).real}}
    n=len(ids);w=raw['weight_numerator'];den=w.sum()
    for name in ('phi_perp','dphi','ddphi','current_J','dJ','tensor_T','dT','phi_para'):
        num=sum(arr[b+'_channel_'+name] for b in ('B1','B2','B3'))
        total=num.sum(axis=0);mean=total/den;loo=(total[None,:]-num)/(den-w)[:,None]
        se=np.sqrt((n-1)/n*np.sum((loo.real-loo.real.mean(axis=0))**2,axis=0))
        family['channel_'+name]={'value':mean.real,'se':se,'finite_theta_ED':np.asarray(exact['channel_'+name]).real}
    for name in ('energy','m2','S_L'):
        family[name]={'value':equal[name]['value'],'se':equal[name]['se'],'finite_theta_ED':equal[name]['finite_theta_ED']}
    return family


def preserve_merged_archive(path,arr):
    """Reuse byte-identical archived merged data; reject inconsistent input."""
    if path.exists():
        with np.load(path,allow_pickle=False) as prior:
            if set(prior.files)!=set(arr) or any(not np.array_equal(prior[k],arr[k],equal_nan=True) for k in arr):
                raise ValueError(f'Existing archive differs from checkpoints: {path}')
    else:
        np.savez_compressed(path,**arr)


def paired_window_stability(a,b,budget,*,stratified=False):
    """Use common-chain deletion differences; never refit covariance weights."""
    if 'E_S' not in a or 'E_S' not in b:return {'status':'UNRESOLVED_FIT'}
    if not np.isfinite(budget) or budget<=0:return {'status':'UNRESOLVED_BUDGET'}
    try:
        if stratified:
            u=np.asarray(b['train_loo'])-np.asarray(a['train_loo']);v=np.asarray(b['validation_loo'])-np.asarray(a['validation_loo'])
            if len(u)<3 or len(v)<3 or not np.isfinite(u).all() or not np.isfinite(v).all():raise ValueError('invalid paired deletions')
            se=float(np.sqrt((len(u)-1)/len(u)*np.sum((u-u.mean())**2)+(len(v)-1)/len(v)*np.sum((v-v.mean())**2)))
        else:
            u=np.asarray(b['loo'])-np.asarray(a['loo'])
            if len(u)<3 or not np.isfinite(u).all():raise ValueError('invalid paired deletions')
            se=float(np.sqrt((len(u)-1)/len(u)*np.sum((u-u.mean())**2)))
        difference=float(b['E_S']-a['E_S']);bound=abs(difference)+2*se
        if not np.isfinite(bound):raise ValueError('nonfinite window comparison')
        return {'status':'CONDITIONAL_PASS' if bound<=budget else 'UNRESOLVED_WINDOW_DEPENDENCE',
                'difference':difference,'se':se,'bound':bound,'budget':budget,'scope':'paired same-chain deletions'}
    except (KeyError,ValueError,FloatingPointError):return {'status':'UNRESOLVED_JACKKNIFE'}


def compare_spectral_fits(a,b,budget,*,rank=None):
    """Do not compare a nominally conditional fit that failed SNR or rank."""
    ar=fit_readiness(a,rank=rank);br=fit_readiness(b,rank=rank)
    if ar['status']!='CONDITIONAL_PASS' or br['status']!='CONDITIONAL_PASS':
        return {'status':'UNRESOLVED_FIT_OR_SNR','base':ar,'control':br}
    x=a.get('E_S',a.get('value'));y=b.get('E_S',b.get('value'))
    return analysis.compare_control(x,y,a['se'],b['se'],budget=budget)


def _spectral_controls(n,arr,point,window,refs,primary):
    ids,_,_,t,masks,_,_=analysis_parts(arr,point['pairs'],point['dt']);base=channel_fits(arr,t,masks,window);out={}
    for label in ('half','shallow'):
        path=Path(f'dqcp_v2/validation_turn7_n{n}_{label}.json')
        if not path.exists():out[label]={'status':'UNRESOLVED_MISSING_CONTROL'};continue
        q=json.loads(path.read_text(encoding='utf8'))
        if 'summary' not in q:out[label]={'status':'UNRESOLVED_INCOMPLETE_CONTROL'};continue
        old=np.load(q['raw_path']);_,_,_,tt,mm,_,_=analysis_parts(old,q['pairs'],q['dt']);other=channel_fits(old,tt,mm,window);checks={}
        for name,refname in (('phi_perp','phi'),('current_J','J'),('tensor_T','T')):
            a=base[name];b=other[name];ed=refs.get(refname,{}).get('gap')
            checks[name]=compare_spectral_fits(a,b,.15*ed) if ed else {'status':'UNRESOLVED_MISSING_ED'}
        if n==4:other_s=raw_window(old,q['pairs'],q['dt'],window,1)
        else:other_s=heldout_window(old,q['pairs'],q['dt'],window,.0786,.1572,indices=(1,2),strict_turn8=False)
        ed=refs.get('S',{}).get('gap')
        checks['singlet']=compare_spectral_fits(primary,other_s,.15*ed,rank=2 if n==5 else None) if ed else {'status':'UNRESOLVED_MISSING_ED'}
        out[label]={'status':'CONDITIONAL_PASS' if all(v['status']=='CONDITIONAL_PASS' for v in checks.values()) else 'UNRESOLVED',
                    'channels':checks,'scope':'same predeclared window, independent lower-statistics control chains'}
    return out


def singlet_window_comparisons(fits,labels,budget,*,n):
    """Every pair of declared windows; a missing or invalid fit fails closed."""
    out={}
    key='raw_singlet' if n==4 else 'heldout_V2V4'
    for i in range(len(labels)):
        for j in range(i+1,len(labels)):
            a=fits.get(labels[i],{}).get(key,{});b=fits.get(labels[j],{}).get(key,{})
            ar=fit_readiness(a,rank=2 if n==5 else None);br=fit_readiness(b,rank=2 if n==5 else None)
            name=labels[i]+'__vs__'+labels[j]
            out[name]=paired_window_stability(a,b,budget,stratified=n==5) if ar['status']==br['status']=='CONDITIONAL_PASS' else {'status':'UNRESOLVED_FIT_OR_SNR','first':ar,'second':br}
    return out


def assess_primary_channel_windows(window_fits,labels,budget):
    """Apply readiness at every declared window before plateau or SNR pass."""
    channels=('phi_perp','current_J','tensor_T');readiness={};plateau={}
    for label in labels:
        readiness[label]={k:fit_readiness(window_fits.get(label,{}).get(k,{})) for k in channels}
    for k in channels:
        failures={label:readiness[label][k] for label in labels if readiness[label][k]['status']!='CONDITIONAL_PASS'}
        if failures:
            plateau[k]={'status':'UNRESOLVED_FIT_OR_SNR','windows':failures};continue
        a=window_fits[labels[0]][k];b=window_fits[labels[-1]][k]
        plateau[k]=paired_window_stability({'E_S':a['value'],'loo':a['loo']},{'E_S':b['value'],'loo':b['loo']},budget)
    good=bool(labels) and all(q['status']=='CONDITIONAL_PASS' for row in readiness.values() for q in row.values())
    return {'readiness':readiness,'plateau':plateau,'signal_ready':good}


def control_window_comparisons(n,definitions,ed):
    out={};labels=[d['label'] for d in definitions];budget=.2*ed['J']['gap']
    for label in ('half','shallow'):
        path=Path(f'dqcp_v2/validation_turn7_n{n}_{label}.json')
        if not path.exists():out[label]={'status':'UNRESOLVED_MISSING_CONTROL'};continue
        try:
            q=json.loads(path.read_text(encoding='utf8'))
            with np.load(q['raw_path'],allow_pickle=False) as archive: old={k:archive[k] for k in archive.files}
            fits={}
            for spec in definitions:
                if n==4:r=raw_window(old,q['pairs'],q['dt'],spec['window'],1)
                else:r=heldout_window(old,q['pairs'],q['dt'],spec['window'],spec['t0'],spec['td'],indices=(1,2),strict_turn8=False)
                fits[spec['label']]={('raw_singlet' if n==4 else 'heldout_V2V4'):r}
            pairs=singlet_window_comparisons(fits,labels,budget,n=n)
            _,_,_,t,masks,_,_=analysis_parts(old,q['pairs'],q['dt'])
            early=channel_fits(old,t,masks,definitions[0]['window']);late=channel_fits(old,t,masks,definitions[-1]['window'])
            channels={}
            for k in ('phi_perp','current_J','tensor_T'):
                a,b=early[k],late[k];ar,br=fit_readiness(a),fit_readiness(b)
                channels[k]=paired_window_stability({'E_S':a['value'],'loo':a['loo']},{'E_S':b['value'],'loo':b['loo']},budget) if ar['status']==br['status']=='CONDITIONAL_PASS' else {'status':'UNRESOLVED_FIT_OR_SNR','first':ar,'second':br}
            good=all(x['status']=='CONDITIONAL_PASS' for x in list(pairs.values())+list(channels.values()))
            out[label]={'status':'CONDITIONAL_PASS' if good else 'UNRESOLVED_CONTROL_PLATEAU','singlet_pairs':pairs,'channels':channels}
        except (KeyError,ValueError,OSError,np.linalg.LinAlgError) as e:
            out[label]={'status':'UNRESOLVED_CONTROL_ANALYSIS','reason':str(e)}
    return out


def evaluate_n45(n):
    p,d,arr,paths=load_appended(n);ids=tuple(map(int,arr['chain_ids']));full=(ids==tuple(range(144)))
    dest=Path(f'dqcp_v2/validation_turn8_n{n}_merged.npz');preserve_merged_archive(dest,arr)
    ed=exact_gaps(n,1.);equal=weighted_means(arr)
    for k in ('energy','m2','S_L'):
        equal[k]['finite_theta_ED']=p['summary']['equal'][k]['ed']
    curves=singlet_curves(arr,p['pairs'],p['dt'])
    with np.load(p['exact_path'],allow_pickle=False) as f: exact_grid={k:f[k] for k in f.files}
    exact=exact_grid['singlet_connected']
    lags=sorted({b-a for a,b in p['pairs']});pairs=p['pairs'];reference=np.stack([exact[[b-a==t for a,b in pairs]].mean(axis=0) for t in lags])
    curves['finite_theta_ED']=reference.real
    curves['z_conditional']=np.divide(curves['value']-reference.real,curves['se'],out=np.full_like(curves['se'],np.nan),where=curves['se']>0)
    diagonal=np.diagonal(curves['z_conditional'],axis1=-2,axis2=-1)
    curves['diagonal_max_abs_z']=float(np.nanmax(np.abs(diagonal))) if np.isfinite(diagonal).any() else None
    if n==4:
        definitions=[{'label':'V2_early','window':(.0724,.2896)}, {'label':'V2_later','window':(.1448,.3620)}]
    else:
        definitions=[{'label':'V2V4_early','window':(.2358,.4716),'t0':.0786,'td':.1572},
                     {'label':'V2V4_late_short','window':(.3144,.4716),'t0':.1572,'td':.2358},
                     {'label':'V2V4_late_long','window':(.3144,.5502),'t0':.1572,'td':.2358}]
    fits={};holdmask=np.array([i>=96 for i in ids])
    holdout_equal = weighted_means(_subset(arr, holdmask)) if holdmask.sum() >= 3 else None
    for spec in definitions:
        window=spec['window'];entry={'window':window,'channels':_fit_table(arr,p['pairs'],p['dt'],window,ed),
                                    'raw_singlet':raw_window(arr,p['pairs'],p['dt'],window,1 if n==4 else 2)}
        # These are descriptive fits on the reserved IDs only, with their own
        # whole-chain jackknife; they do not change any predeclared gate.
        if holdmask.sum() >= 3:
            entry['fresh_holdout_channels'] = _fit_table(
                _subset(arr, holdmask), p['pairs'], p['dt'], window, ed)
        if n==4:
            entry['fresh_holdout_raw']=raw_window(_subset(arr,holdmask),p['pairs'],p['dt'],window,1) if holdmask.sum()>=3 else {'status':'UNRESOLVED_HOLDOUT_NOT_COLLECTED'}
            if holdmask.sum()>=3:
                entry['fresh_holdout_raw']['scope']='new IDs >=96 only; predeclared holdout' if full else 'partial planned new holdout only'
                if not full and entry['fresh_holdout_raw']['status']=='CONDITIONAL':entry['fresh_holdout_raw']['status']='UNRESOLVED_PARTIAL_HOLDOUT'
        else:
            entry['heldout_V2V4']=heldout_window(arr,p['pairs'],p['dt'],window,spec['t0'],spec['td'],indices=(1,2))
            entry['heldout_full_basis_diagnostic']=heldout_window(arr,p['pairs'],p['dt'],window,spec['t0'],spec['td'],indices=(0,1,2))
        fits[spec['label']]=entry
    precision=worst_precision(arr,n,1.,p['dt'],p['pairs'])
    controls={}
    for label in ('half','shallow'):
        qpath=Path(f'dqcp_v2/validation_turn7_n{n}_{label}.json')
        if not qpath.exists():controls[label]={'status':'UNRESOLVED_MISSING_CONTROL'};continue
        q=json.loads(qpath.read_text(encoding='utf8'));out={}
        for name,budget in (('energy',.15),('m2',.08)):
            a=equal[name];b=q['summary']['equal'][name]
            out[name]=analysis.compare_control(float(a['value']),b['value'],float(a['se']),b['se'],budget=budget)
        controls[label]={'status':'CONDITIONAL_PASS' if all(x['status']=='CONDITIONAL_PASS' for x in out.values()) else 'UNRESOLVED',
                         'equal':out,'source':str(qpath)}
    labels=[d['label'] for d in definitions];primary=(fits[labels[0]]['raw_singlet'] if n==4 else fits[labels[0]]['heldout_V2V4'])
    spectral_controls=_spectral_controls(n,arr,p,definitions[0]['window'],ed,primary)
    for label in controls:
        controls[label]['spectral']=spectral_controls.get(label,{'status':'UNRESOLVED_MISSING_CONTROL'})
    control_plateau=control_window_comparisons(n,definitions,ed)
    try:bonferroni=raw_bonferroni(full_ed_family(arr,p['pairs'],p['dt'],exact_grid,equal),n=n,pair_count=len(p['pairs']))
    except (KeyError,ValueError,FloatingPointError) as e:bonferroni={'status':'UNRESOLVED_INCOMPLETE_FAMILY','reason':str(e)}
    ed_window=exact_window_consistency(curves['times'],reference,n,definitions,ed['S']['gap'])
    dt_diagnostics=compare_dt_archives(n,arr,p)
    singlet_plateau=singlet_window_comparisons(fits,labels,.2*ed['J']['gap'],n=n)
    if n==4:
        raw_signal=all(fit_readiness(fits[k]['raw_singlet'])['status']=='CONDITIONAL_PASS' for k in labels)
        holdout=all(fit_readiness(fits[k]['fresh_holdout_raw'])['status']=='CONDITIONAL_PASS' for k in labels)
    else:
        raw_signal=all(fit_readiness(fits[k]['heldout_V2V4'],rank=2)['status']=='CONDITIONAL_PASS' for k in labels)
        holdout=raw_signal
    ids0,_,_,t,masks,_,_=analysis_parts(arr,p['pairs'],p['dt'])
    window_channels={spec['label']:channel_fits(arr,t,masks,spec['window']) for spec in definitions}
    wa=window_channels[labels[0]]
    channel_checks=assess_primary_channel_windows(window_channels,labels,.2*ed['J']['gap'])
    channel_plateau=channel_checks['plateau']
    required=('phi_perp','dphi','ddphi','current_J','dJ','tensor_T','dT');gls={'status':'UNRESOLVED_CHANNEL_FITS'}
    if all(wa[k].get('status')=='CONDITIONAL' for k in required):
        spacings=np.array([wa['dphi']['value']-wa['phi_perp']['value'],wa['ddphi']['value']-wa['phi_perp']['value'],
            wa['dJ']['value']-wa['current_J']['value'],wa['dT']['value']-wa['tensor_T']['value']])
        reps=np.stack([wa['dphi']['loo']-wa['phi_perp']['loo'],wa['ddphi']['loo']-wa['phi_perp']['loo'],
                       wa['dJ']['loo']-wa['current_J']['loo'],wa['dT']['loo']-wa['tensor_T']['loo']],axis=1)
        v=reps-reps.mean(axis=0);cov=(len(ids0)-1)/len(ids0)*(v.T@v)
        try:
            z=analysis.descendant_gls(spacings,cov);gls={'status':z.status,'alpha':z.value,'se':z.error,'diagnostics':z.diagnostics,'spacings':spacings,'covariance':cov}
        except (ValueError,np.linalg.LinAlgError):gls={'status':'UNRESOLVED_COVARIANCE'}
    comparisons={}
    for name,refname in (('phi_perp','phi'),('current_J','J'),('tensor_T','T')):
        q=fits[labels[0]]['channels'][name];ref=ed[refname]['gap']
        if q.get('status')=='CONDITIONAL' and q.get('se') is not None:
            bound=abs(q['value']-ref)+2*q['se'];comparisons[name]={'status':'CONDITIONAL_PASS' if bound<=.15*ref else 'UNRESOLVED_ED_SPECTRUM','bound':bound,'budget':.15*ref}
        else:comparisons[name]={'status':'UNRESOLVED_FIT'}
    if 'E_S' in primary:
        ref=ed['S']['gap'];bound=abs(primary['E_S']-ref)+2*primary['se'];comparisons['singlet']={'status':'CONDITIONAL_PASS' if bound<=.15*ref else 'UNRESOLVED_ED_SPECTRUM','bound':bound,'budget':.15*ref}
    else:comparisons['singlet']={'status':'UNRESOLVED_FIT'}
    archived=json.loads(Path('dqcp_v2/validation_turn7_snapshot.json').read_text(encoding='utf8'))
    archived_point=next((q for q in archived.get('points',[]) if q.get('N')==n),{})
    quality=archived_point.get('controls_diagnostics',{})
    def control_usable(key):
        q=quality.get(key,{})
        return bool(q.get('ess',0)>.85 and q.get('high_precision',{}).get('status')=='EMPIRICALLY_VERIFIED_HIGH_PREC'
                    and q.get('bridge_high_precision',{}).get('status')=='EMPIRICALLY_VERIFIED_HIGH_PREC'
                    and all(z.get('status')=='CONDITIONAL' for z in q.get('autocorrelation',{}).values()) and len(q.get('autocorrelation',{}))==2)
    gate={'sample_count':full,'fresh_holdout':full and holdout,'control_dt':controls.get('half',{}).get('status')=='CONDITIONAL_PASS',
          'control_theta':controls.get('shallow',{}).get('status')=='CONDITIONAL_PASS',
          'spectral_controls':all(v.get('status')=='CONDITIONAL_PASS' for v in spectral_controls.values()),
          'window_plateau':all(v['status']=='CONDITIONAL_PASS' for v in singlet_plateau.values()) and all(v['status']=='CONDITIONAL_PASS' for v in channel_plateau.values()),
          'raw_bonferroni':bonferroni['status']=='CONDITIONAL_PASS',
          'ed_pedestal_check':ed_window['status']=='CONDITIONAL_PASS',
          'control_plateau':all(v['status']=='CONDITIONAL_PASS' for v in control_plateau.values()),
          'signal_to_noise':raw_signal and channel_checks['signal_ready'],
          'spectral_ED':all(v['status']=='CONDITIONAL_PASS' for v in comparisons.values()),
          'descendant_GLS':gls['status']=='CONDITIONAL_PASS',
          'control_quality':control_usable('dt_half') and control_usable('shallow'),
          'weight_ess':equal['weight_diagnostics']['kish_fraction']>.85,
          'autocorrelation':all(v['status']=='CONDITIONAL' for v in equal['autocorrelation'].values()),
          'drift':all(v['z'] is not None and abs(v['z'])<2.5 for v in equal['drift'].values()),
          'physical_precision':all(q['physical']['status']=='EMPIRICALLY_VERIFIED_HIGH_PREC' for q in precision),
          'bridge_precision':all(q['bridge']['status']=='EMPIRICALLY_VERIFIED_HIGH_PREC' for q in precision)}
    status='PASS' if all(gate.values()) else 'UNRESOLVED_REQUIRED_GATES'
    return {'N':n,'g':1.,'status':status,'chains':len(ids),'chain_ids':ids,'requested_chains':144,
        'new_chains':len(ids)-48,'append_status':d.get('status'),'dt':p['dt'],'theta':p['theta'],'pairs':p['pairs'],
        'measurements_per_chain':300,'warmup':300,'seed':p['seed'],'task_id':f'turn7_N{n}_g1_deep',
        'ED_reference':ed,'equal':equal,'fresh_holdout_equal':holdout_equal,'singlet_curves':curves,'windows':fits,'numerics':precision,'controls':controls,
        'spectral_controls':spectral_controls,'control_quality_diagnostics':quality,'window_stability':{'singlet_pairs':singlet_plateau,'channels':channel_plateau,'channel_window_readiness':channel_checks['readiness']},'control_plateau':control_plateau,'raw_bonferroni':bonferroni,'ed_pedestal_check':ed_window,'dt_diagnostics':dt_diagnostics,'spectral_ED_checks':comparisons,'descendant_GLS':gls,
        'gates':gate,'merged_raw_path':str(dest),'merged_raw_sha256':hashlib.sha256(dest.read_bytes()).hexdigest(),
        'source_paths':[str(x) for x in paths],
        'scope':'windows selected on old chains; final spectral, plateau and convergence gates not yet established'}


def evaluate_n8():
    docs=[]
    for name in ('dqcp_v2/validation_turn8_n8.json','dqcp_v2/validation_turn8_n8_b.json'):
        p=Path(name)
        if p.exists():docs.append(json.loads(p.read_text(encoding='utf8')))
    if not docs:return {'N':8,'status':'UNRESOLVED_NOT_STARTED'}
    paths=[Path(row['path']) for d in docs for row in d['checkpoint_files']]
    if not paths:return {'N':8,'status':'UNRESOLVED_NO_CHECKPOINTS','ED_reference':docs[0]['ED_reference']}
    arr=merge_archives(paths);ids=tuple(map(int,arr['chain_ids']));p=docs[0]
    q=Path('dqcp_v2/validation_turn8_n8_merged.npz')
    preserve_merged_archive(q,arr)
    fits=_fit_table(arr,p['pairs'],p['dt'],p['fit_window'],{k:{'gap':p['ED_reference']['operators'][k]['gap']} for k in ('phi','J','T','S')})
    held=heldout_window(arr,p['pairs'],p['dt'],p['fit_window'],p['training_t0'],p['training_td'],indices=(1,2),strict_turn8=False,split_boundary=16,expected_count=32)
    full=heldout_window(arr,p['pairs'],p['dt'],p['fit_window'],p['training_t0'],p['training_td'],indices=(0,1,2),strict_turn8=False,split_boundary=16,expected_count=32)
    raw=raw_window(arr,p['pairs'],p['dt'],p['fit_window'],2);raw['scope']='exploratory N=8 fixed window; finite Theta/dt uncontrolled'
    precision=worst_precision(arr,8,1.,p['dt'],p['pairs'])
    return {'N':8,'g':1.,'status':'UNRESOLVED_EXPLORATORY_INCOMPLETE_CONTROLS','chains':len(ids),'chain_ids':ids,
            'planned_chains':32,'warmup':p['warmup'],'measurements_per_chain':3*p['block_length'],'dt':p['dt'],'theta':p['theta'],
            'ED_reference':p['ED_reference'],'pairs':p['pairs'],'equal':weighted_means(arr),'channels':fits,
            'singlet_curves':singlet_curves(arr,p['pairs'],p['dt']),'raw_singlet':raw,'heldout_V2V4':held,'heldout_full_basis_diagnostic':full,'numerics':precision,
            'merged_raw_path':str(q),'merged_raw_sha256':hashlib.sha256(q.read_bytes()).hexdigest(),
            'scope':'finite Theta and dt, insufficient independent controls and short runs; ED spectral gaps are infinite projection'}


def main():
    doc={'schema':'dqcp-v2-turn8-v1','status':'UNRESOLVED','window_spec':'dqcp_v2/TURN8_WINDOW_SPEC.md',
         'turn7_archive':'dqcp_v2/validation_turn7_snapshot.json','points':[]}
    for n in (4,5):
        try:doc['points'].append(evaluate_n45(n))
        except Exception as e:doc['points'].append({'N':n,'status':'UNRESOLVED_ANALYSIS_ERROR','error':str(e),'traceback':traceback.format_exc()})
    try:doc['N8']=evaluate_n8()
    except Exception as e:doc['N8']={'N':8,'status':'UNRESOLVED_ANALYSIS_ERROR','error':str(e),'traceback':traceback.format_exc()}
    Path('dqcp_v2/validation_final.json').write_text(json.dumps(_json(doc),indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf8')
    lines=['# Turn 8：追加独立链与同耦合 ED 对照','',
       '**总体：UNRESOLVED。** 本报告可记录部分检查点；只有明确完成 144 链和 96–143 新验证链才能称为完整追加。'
       '窗口由旧 48 链和 ED 启发，全样本结果不是盲验证。独立 holdout 的说明见 `TURN8_WINDOW_SPEC.md`。','',
       'HS 通道顺序对称，但同通道多模不对易导致高斯平均传播子局部误差一般为 O(dt²)、全局误差为 O(dt)。存档中早期假设二阶整体收敛的外推无效。','',
       '| N | 已完成/目标链数 | 新链 | E ± SE | ED E(Θ) | m² ± SE | ED m²(Θ) | 权重 ESS | 状态 |',
       '|---:|---:|---:|---:|---:|---:|---:|---:|---|']
    for p in doc['points']:
        if 'equal' not in p:lines.append(f"| {p['N']} | — | — | — | — | — | — | — | {p['status']} |");continue
        e=p['equal']['energy'];m=p['equal']['m2'];lines.append(f"| {p['N']} | {p['chains']}/144 | {p['new_chains']} | {fmt(e['value'])} ± {fmt(e['se'])} | {fmt(e['finite_theta_ED'])} | {fmt(m['value'])} ± {fmt(m['se'])} | {fmt(m['finite_theta_ED'])} | {fmt(p['equal']['weight_diagnostics']['kish_fraction'])} | {p['status']} |")
    for p in doc['points']:
        if 'windows' not in p:continue
        lines+=['',f"## N={p['N']}：固定窗口与控制",'',f"链 ID 完整范围为 {p['chain_ids'][0]}–{p['chain_ids'][-1]}；新增文件和 SHA-256 在 JSON 中。",'']
        for name,w in p['windows'].items():
            r=w['raw_singlet'];lines.append(f"- **{name}**, τ={w['window']}: raw `{r['status']}`, E_S={fmt(r.get('E_S'))} ± {fmt(r.get('se'))}, ΔS(J)={fmt(r.get('DeltaS_J'))} ± {fmt(r.get('DeltaS_J_se'))}, SNR=`{r.get('snr',{}).get('status','UNRESOLVED')}`；全样本窗口有预选偏差。")
            for k in ('phi_perp','current_J','tensor_T'):
                c=w['channels'][k];lines.append(f"  {k}: {fmt(c.get('value'))} ± {fmt(c.get('se'))}, ED={fmt(c.get('ED_gap'))}, z={fmt(c.get('z_vs_ED'))}；条件性比较。")
                if 'fresh_holdout_channels' in w:
                    h=w['fresh_holdout_channels'][k]
                    lines.append(f"  holdout {k}: {fmt(h.get('value'))} ± {fmt(h.get('se'))}, ED={fmt(h.get('ED_gap'))}, z={fmt(h.get('z_vs_ED'))}, status={h.get('status')}。")
            for k in ('fresh_holdout_raw','heldout_V2V4','heldout_full_basis_diagnostic'):
                if k not in w:continue
                h=w[k];lines.append(f"  {k}: `{h['status']}`, E_S={fmt(h.get('E_S'))} ± {fmt(h.get('se'))}, ΔS(J)={fmt(h.get('DeltaS_J'))} ± {fmt(h.get('DeltaS_J_se'))}, SNR=`{h.get('snr',{}).get('status','UNRESOLVED')}`, central rank={h.get('central_rank','—')}。")
                if k.startswith('heldout_') and h.get('E_S') is not None:
                    lines.append(f"  ΔS(J) 全样本 J={fmt(h.get('DeltaS_J'))} ± {fmt(h.get('DeltaS_J_se'))}；仅验证链 J={fmt(h.get('DeltaS_J_holdout'))} ± {fmt(h.get('DeltaS_J_holdout_se'))}，验证链 E_J={fmt(h.get('E_J_holdout'))}。")
        lines.append(f"- 门控 `{p['gates']}`；谱步长/Θ 和配对窗口稳定性均按本轮固定窗口重新计算，失败或缺失保持未解决。")
        lines += ['', '| 原定门控 | 真值 |', '|---|---|']
        for gate_name, gate_value in p['gates'].items():
            lines.append(f'| `{gate_name}` | {gate_value} |')
        lines.append(f"\n- 等时 dt/Θ 对照及误差预算：`{p['controls']}`。")
        lines.append(f"- 同窗口谱 dt/Θ 对照：`{p['spectral_controls']}`。")
        lines.append(f"- 控制组各窗口稳定性：`{p['control_plateau']}`。")
        lines.append(f"- 原始曲线 Bonferroni：`{p['raw_bonferroni']}`。")
        lines.append(f"- 有限 Θ ED 主基底窗内一致性：`{p['ed_pedestal_check']}`；包含拟合和逐点有效能隙，不能证明底台严格为零。")
        lines.append(f"- dt 与 dt/2 等时量和连续时间 ED：`{p['dt_diagnostics'].get('equal')}`；逐滞后单态及其他通道对照见 JSON 的 `dt_diagnostics`。其中 2×(粗步长−细步长) 仅为假设一阶渐近区成立的有噪声估算，并非精确高斯平均传播子的实测偏差。")
        dd=p['dt_diagnostics']
        if 'singlet' in dd:
            lines += ['', '| τ | 通道 | dt 粗值 ± SE | dt/2 细值 ± SE | 连续时间 ED | 粗−细 ± SE |', '|---:|---|---:|---:|---:|---:|']
            rows=[(f"V{x['operator']}",x) for x in dd['singlet']]
            for channel in ('phi_perp','current_J','tensor_T'):
                rows.extend((channel,x) for x in dd['channels'][channel])
            for label,x in rows:
                lines.append(f"| {fmt(x['tau'])} | {label} | {fmt(x['coarse'])} ± {fmt(x['coarse_se'])} | {fmt(x['fine'])} ± {fmt(x['fine_se'])} | {fmt(x['continuous_ed'])} | {fmt(x['coarse_minus_fine'])} ± {fmt(x['difference_se'])} |")
            lines.append('')
        lines.append(f"- 配对窗口稳定性：`{p['window_stability']}`；谱 ED 精度预算：`{p['spectral_ED_checks']}`。")
        lines.append(f"- 后代 GLS：`{p['descendant_GLS']}`。")
        lines.append(f"- 主样本自相关：`{p['equal']['autocorrelation']}`；固定公共权重配对漂移：`{p['equal']['drift']}`。")
        lines.append(f"- 原控制组质量诊断：`{p['control_quality_diagnostics']}`。")
        if p['fresh_holdout_equal'] is not None:
            held = p['fresh_holdout_equal']
            lines.append(f"\n- 独立链 96–143 等时量：E={fmt(held['energy']['value'])} ± {fmt(held['energy']['se'])}，m²={fmt(held['m2']['value'])} ± {fmt(held['m2']['se'])}；与全样本重叠，二者不可视为独立结果。")
        for z in p['numerics']:
            lines.append(f"- 最坏路径 {z['criterion']}, 链 {z['chain_id']}：物理 `{z['physical']['status']}`，最大误差 {fmt(z['max_abs_error'])}，条件数 {fmt(z['physical'].get('max_condition'))}，err/κ={fmt(z['error_over_kappa'])}；该比值不是严格误差界。")
        lines+=['','| L | S_L QMC ± SE | 有限 Θ ED |','|---:|---:|---:|']
        sl=p['equal']['S_L']
        for ell,(v,se,ref) in enumerate(zip(sl['value'],sl['se'],sl['finite_theta_ED'])):lines.append(f"| {ell} | {fmt(v)} ± {fmt(se)} | {fmt(ref)} |")
        lines+=['','| τ | 单态对角 | QMC ± SE | 有限 Θ ED | z |','|---:|---|---:|---:|---:|']
        c=p['singlet_curves'];rels=[r for r in (0,2,4) if r<p['N']]
        for i,t in enumerate(c['times']):
            for j,rel in enumerate(rels):
                lines.append(f"| {fmt(t)} | V{rel} | {fmt(c['value'][i][j][j])} ± {fmt(c['se'][i][j][j])} | {fmt(c['finite_theta_ED'][i][j][j])} | {fmt(c['z_conditional'][i][j][j])} |")
        lines.append('')
    p=doc['N8'];lines+=['','## N=8, g=1 的资源受限探索','']
    if 'equal' not in p:lines.append(f"状态 `{p['status']}`；本轮未形成可分析样本。")
    else:
        lines.append(f"- 已完成 {p['chains']}/32 链，warmup={p['warmup']}、测量/链={p['measurements_per_chain']}，dt={p['dt']}，Θ={p['theta']}；`{p['status']}`。")
        lines.append(f"- 外部同 g ED 表 SHA-256: `{p['ED_reference']['sha256']}`；参考是无限投影谱，不能替代有限 Θ 曲线。")
        ref=p['ED_reference']['operators'];lines.append(f"- ED 单态参考 E_S={fmt(ref['S']['gap'])}，ΔS(J)={fmt(2*ref['S']['gap']/ref['J']['gap'])}。")
        e=p['equal'];lines.append(f"- 重加权 ESS={fmt(e['weight_diagnostics']['kish_fraction'])}；自相关 E/m² 分别为 `{e['autocorrelation']['energy']['status']}` / `{e['autocorrelation']['m2']['status']}`，E 的 B3−B1 z={fmt(e['drift']['energy']['B3_minus_B1_z'])}。")
        for k in ('phi_perp','current_J','tensor_T'):
            c=p['channels'][k];lines.append(f"- {k}: {fmt(c.get('value'))} ± {fmt(c.get('se'))}，ED {fmt(c.get('ED_gap'))}，z={fmt(c.get('z_vs_ED'))}；条件性早窗拟合。")
        for k in ('raw_singlet','heldout_V2V4','heldout_full_basis_diagnostic'):
            c=p[k];lines.append(f"- {k}: `{c['status']}`，E_S={fmt(c.get('E_S'))} ± {fmt(c.get('se'))}，ΔS(J)={fmt(c.get('DeltaS_J'))} ± {fmt(c.get('DeltaS_J_se'))}，central rank={c.get('central_rank','—')}。")
        for z in p['numerics']:
            lines.append(f"- N=8 最坏路径 {z['criterion']} 链 {z['chain_id']}：物理 `{z['physical']['status']}`，最大误差 {fmt(z['max_abs_error'])}，κ={fmt(z['physical'].get('max_condition'))}，err/κ={fmt(z['error_over_kappa'])}。")
    lines+=['','## 保留的限制','',
            '- 新链数量和验证集完整性以 JSON 中实际链 ID 为准；未完成时不声称 144 链。',
            '- 两个预选窗口的差异是相关的敏感性检查，不能事后挑选最接近 ED 的结果。',
            '- 数值误差与条件数之比是经验诊断，不是物理误差上界；1e-10 原门槛不变。',
            '- N=8 为短链探索，缺少独立 dt/Θ 控制和充分自相关证据。',
            '- 旧 Turn 7 报告和 JSON 分别保存在 `VALIDATION_TURN7.md` 与 `validation_turn7_snapshot.json`。']
    Path('dqcp_v2/VALIDATION_FINAL.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
    print('report',[(p['N'],p.get('chains'),p['status']) for p in doc['points']],'N8',doc['N8'].get('chains'),flush=True)

if __name__=='__main__':main()
