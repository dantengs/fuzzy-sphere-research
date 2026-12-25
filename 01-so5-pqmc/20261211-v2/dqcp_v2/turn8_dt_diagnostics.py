"""Finite-dt empirical comparisons, explicitly not exact Gaussian transfers."""
import json
from pathlib import Path
import numpy as np
from .turn8_analysis import analysis_parts, singlet_curves, weighted_means


def _channel_curve(arr,pairs,dt,name):
    ids,_,_,times,masks,_,_=analysis_parts(arr,pairs,dt)
    w=sum(arr[b+'_weight_numerator'] for b in ('B1','B2','B3'))
    num=sum(arr[b+'_channel_'+name] for b in ('B1','B2','B3')).real
    u=np.stack([num[:,mask].mean(axis=1) for mask in masks],axis=1)
    total=u.sum(axis=0);den=w.sum();v=total/den
    loo=(total-u)/(den-w)[:,None]
    se=np.sqrt((len(ids)-1)/len(ids)*np.sum((loo-loo.mean(axis=0))**2,axis=0))
    return times,v,se


def compare_dt_archives(n, coarse, point):
    p=Path(f'dqcp_v2/validation_turn7_n{n}_half.json')
    if not p.exists():return {'status':'UNRESOLVED_MISSING_CONTROL'}
    q=json.loads(p.read_text(encoding='utf8'))
    if not np.isclose(q['dt']*2,point['dt']) or not np.isclose(q['theta'],point['theta']):
        return {'status':'UNRESOLVED_GEOMETRY_MISMATCH'}
    with np.load(q['raw_path'],allow_pickle=False) as z: fine={k:z[k] for k in z.files}
    with np.load(point['exact_path'],allow_pickle=False) as z: exact={k:z[k] for k in z.files}
    coarse_equal=weighted_means(coarse);fine_equal=weighted_means(fine)
    def item(a,ase,b,bse,ed):
        diff=float(a-b);se=float(np.hypot(ase,bse))
        return {'coarse':float(a),'coarse_se':float(ase),'fine':float(b),'fine_se':float(bse),
                'continuous_ed':float(ed),'coarse_minus_fine':diff,'difference_se':se,
                'conditional_linear_coarse_bias':2*diff,'conditional_linear_coarse_bias_se':2*se}
    equal={k:item(coarse_equal[k]['value'],coarse_equal[k]['se'],fine_equal[k]['value'],fine_equal[k]['se'],point['summary']['equal'][k]['ed']) for k in ('energy','m2')}
    c=singlet_curves(coarse,point['pairs'],point['dt']);f=singlet_curves(fine,q['pairs'],q['dt'])
    times=np.asarray(c['times']);ft=np.asarray(f['times']);
    if len(times)!=len(ft) or not np.allclose(times,ft,rtol=0,atol=1e-12):return {'status':'UNRESOLVED_LAG_MISMATCH'}
    masks=analysis_parts(coarse,point['pairs'],point['dt'])[4]
    ref=np.stack([exact['singlet_connected'][mask].mean(axis=0).real for mask in masks])
    singlet=[]
    for ti,t in enumerate(times):
        for k in range(ref.shape[1]):
            v=item(c['value'][ti][k][k],c['se'][ti][k][k],f['value'][ti][k][k],f['se'][ti][k][k],ref[ti,k,k])
            singlet.append({'tau':float(t),'operator':int((0,2,4)[k]),**v})
    channels={}
    for name in ('phi_perp','dphi','ddphi','current_J','dJ','tensor_T','dT'):
        _,v,se=_channel_curve(coarse,point['pairs'],point['dt'],name)
        _,fv,fse=_channel_curve(fine,q['pairs'],q['dt'],name)
        ref=np.array([exact['channel_'+name][mask].mean().real for mask in masks])
        channels[name]=[{'tau':float(t),**item(a,aa,b,bb,r)} for t,a,aa,b,bb,r in zip(times,v,se,fv,fse,ref)]
    return {'status':'UNRESOLVED_NO_EXACT_GAUSSIAN_TRANSFER','coarse_dt':point['dt'],'fine_dt':q['dt'],'theta':point['theta'],
            'equal':equal,'singlet':singlet,'channels':channels,
            'scope':'Independent noisy archives. 2*(coarse-fine) estimates coarse bias only if leading O(dt) scaling holds; no exact discrete-time Gaussian transfer or rigorous bias bound is available.'}
