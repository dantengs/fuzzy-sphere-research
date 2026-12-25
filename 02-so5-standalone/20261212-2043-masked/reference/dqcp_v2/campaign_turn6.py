"""Bounded slice-pCN / two-bridge PQMC versus finite-Theta ED campaign."""
import argparse,json,time,traceback
from pathlib import Path
import numpy as np
from scipy.stats import norm
from . import geometry,validate_ed,analysis
from .campaign_turn5 import _json,pilot_ej
from .report_turn5 import exact_gaps


def four_anchor_pairs(slices,lags,scale):
    start=(slices-max(lags))//2-10*scale
    raw=[]
    for lag in lags:
        for a in (start,start+6*scale):raw.extend(((a,a+lag),(slices-a-lag,slices-a)))
    pairs=tuple(sorted(set(raw)))
    if len(pairs)!=4*len(lags) or min(a for a,b in pairs)<0 or max(b for a,b in pairs)>slices:raise ValueError('invalid four-anchor geometry')
    if any((slices-b,slices-a) not in pairs for a,b in pairs):raise ValueError('reflection missing')
    return pairs


def plateau_diagnostics(result,pairs,dt,ej):
    """Two predeclared late windows and paired whole-chain uncertainty."""
    n=len(result['series']['weight']);blocks=result['blocks'];lags=sorted({b-a for a,b in pairs});t=np.array(lags)*dt
    if len(t)<8:return {'status':'UNRESOLVED_TOO_FEW_LAGS'}
    w1=(float(t[-8]),float(t[-5]));w2=(float(t[-4]),float(t[-1]));masks=[np.array([b-a==lag for a,b in pairs]) for lag in lags]
    def group(v):return np.stack([v[...,m].mean(axis=-1) for m in masks],axis=-1)
    count=sum(blocks[b]['weight_numerator'] for b in ('B1','B2','B3'));out={}
    def assess(name,central,reps):
        try:
            fit1=analysis.fit_connected(t,central,w1);fit2=analysis.fit_connected(t,central,w2)
            r1=[analysis.fit_connected(t,x,w1).value for x in reps];r2=[analysis.fit_connected(t,x,w2).value for x in reps]
            if fit1.value is None or fit2.value is None or any(x is None for x in r1+r2):raise ValueError('unresolved fit')
            d=np.asarray(r2)-np.asarray(r1);se=float(np.sqrt((n-1)/n*np.sum((d-d.mean())**2)))
            difference=float(fit2.value-fit1.value);budget=.2*ej;bound=abs(difference)+2*se
            return {'status':'CONDITIONAL_PASS' if bound<=budget else 'UNRESOLVED_PLATEAU',
                    'gap_early':fit1.value,'gap_late':fit2.value,'difference':difference,'se_difference':se,
                    'bound':bound,'budget':budget,'windows':[w1,w2]}
        except (ValueError,FloatingPointError,np.linalg.LinAlgError):return {'status':'UNRESOLVED_FIT','windows':[w1,w2]}
    for name in ('phi_perp','current_J','tensor_T'):
        raw=sum(blocks[b]['channel_'+name] for b in ('B1','B2','B3')).real
        vals=group(raw);total=vals.sum(axis=0);den=count.sum()
        central=total/den;loo=(total[None,:]-vals)/(den-count)[:,None]
        out[name]=assess(name,central,loo)
    corr=result['connected'];rel=len(result['exact_grid']['relative'])-1
    central=group(corr['connected'][:,rel,rel].real)
    reps=group(corr['loo'][:,:,rel,rel].real)
    out['singlet']=assess('singlet',central,reps)
    return {'status':'CONDITIONAL_PASS' if all(v['status']=='CONDITIONAL_PASS' for v in out.values()) else 'UNRESOLVED_PLATEAUX',
            'channels':out,'scope':'two fixed windows; covariance from paired whole-chain deletions'}


def compare_ed(summary):
    arrays=[np.ravel(np.asarray(v['z_conditional'],float)) for v in summary['channels'].values()]
    arrays.append(np.ravel(np.asarray(summary['singlet']['z_conditional'],float)))
    for v in summary['equal'].values():arrays.append(np.ravel(np.asarray(v['z_conditional'],float)))
    z=np.concatenate(arrays);finite=z[np.isfinite(z)]
    if len(finite)!=len(z):return {'status':'UNRESOLVED_NONFINITE','count':len(z)}
    threshold=float(norm.isf(.01/(2*len(z))));maximum=float(np.max(np.abs(z)))
    return {'status':'CONDITIONAL_PASS' if maximum<=threshold else 'UNRESOLVED_ED_TENSION',
            'max_abs_z':maximum,'bonferroni_threshold':threshold,'count':len(z),
            'scope':'marginal z, conservative family-wise alpha=.01; no test of full covariance or dt bias'}


def execute(n,g,kind,args,outdir):
    start=time.perf_counter();ej,weight=pilot_ej(n,g);base_dt=round(.18/ej,4)
    scale=2 if kind=='dt_half' else 1;dt=base_dt/2 if scale==2 else base_dt
    slices=160 if kind in ('dt_half','theta_double') else 80
    plan=geometry.plan_times(base_dt,ej,0.,x_max=2.25,extra_x=.25,lag_stride=3,exterior_time=base_dt*10,n_anchors=4)
    lags=tuple(v*scale for v in plan.lag_steps);pairs=four_anchor_pairs(slices,lags,scale)
    times=np.array(plan.lag_steps)*base_dt;t0=float(times[2]);td=float(times[4]);window=(float(times[5]),float(times[-1]))
    task=f'turn6_N{n}_g{g:g}_{kind}';ids=tuple(range(args.chains));point_dir=outdir/task
    result=validate_ed.run_singlet_smoke(n=n,g=g,dt=dt,slices=slices,chain_ids=ids,root_seed=args.seed,
        task_id=task,pairs=pairs,block_length=args.block,warmup=args.warmup,step=.35,processes=args.processes,
        output_dir=point_dir,spotcheck=True,all_channels=True,fit_window=window,operator_index=2 if n==5 else 1,
        training_chain_ids=ids[:len(ids)//2],gevp_times=(t0,td),sampler='slice_pcn',bridge_weight=.25,
        bridge_theta0=.9,bridge_geometry='orbital_rotating',measure_every=args.measure_every)
    summary=validate_ed.summarize_validation_run(result,pairs,dt,fit_window=window)
    for v in summary['autocorrelation'].values():
        if v['tau_int'] is not None:v['tau_int_sweeps']=v['tau_int']*args.measure_every
        v['sample_interval_sweeps']=args.measure_every
    plateau=plateau_diagnostics(result,pairs,dt,ej);edgate=compare_ed(summary)
    exact=result['exact_grid'];np.savez_compressed(point_dir/'exact_grid.npz',singlet_raw=exact['singlet_raw'],
        singlet_connected=exact['singlet_connected'],singlet_early=exact['singlet_early'],singlet_late=exact['singlet_late'],
        **{'channel_'+k:v for k,v in exact['channels_raw'].items()})
    return {'N':n,'g':g,'kind':kind,'dt':dt,'theta':dt*slices,'slices':slices,'chains':args.chains,
            'warmup':args.warmup,'block_length':args.block,'measure_every':args.measure_every,'seed':args.seed,
            'pairs':pairs,'pilot_ej':ej,'pilot_weight':weight,'lag_x':[float(l*dt*ej/2) for l in lags],
            'fit_window_tau':window,'gevp_t0_tau':t0,'gevp_td_tau':td,'elapsed_s':time.perf_counter()-start,
            'sampler':'slice_pcn','bridge_weight':.25,'bridge_theta0':.9,'bridge_geometry':'orbital_rotating',
            'summary':summary,'plateau_gate':plateau,'ed_gate':edgate,'high_precision':result['high_precision'],
            'raw_path':str(point_dir/'raw_blocks.npz'),'exact_path':str(point_dir/'exact_grid.npz'),
            'status':'UNRESOLVED_MISSING_DT_THETA_CONTROLS'}


def controls(base,fine,deep):
    limits={}
    for k,budget in (('energy',.15),('m2',.08)):
        a=base['summary']['equal'][k];b=fine['summary']['equal'][k];c=deep['summary']['equal'][k]
        limits[k]={'dt':analysis.compare_control(a['value'],b['value'],a['se'],b['se'],budget=budget),
                   'theta':analysis.compare_control(a['value'],c['value'],a['se'],c['se'],budget=budget)}
    allpoints=(base,fine,deep);sg=base['summary']['singlet_diagnostics']
    flags={'dt':all(v['dt']['status']=='CONDITIONAL_PASS' for v in limits.values()),
           'theta':all(v['theta']['status']=='CONDITIONAL_PASS' for v in limits.values()),
           'ess':all(x['summary']['reweight_ess_fraction']>.85 for x in allpoints),
           'numerics':all(x['high_precision']['status']=='EMPIRICALLY_VERIFIED_HIGH_PREC' for x in allpoints),
           'plateau':base['plateau_gate']['status']=='CONDITIONAL_PASS',
           'ed_curves':base['ed_gate']['status']=='CONDITIONAL_PASS',
           'gevp':sg['gevp']['status']=='CONDITIONAL',
           'descendant_gls':base['summary']['descendant_gls']['status']=='CONDITIONAL_PASS',
           'autocorrelation':all(x['status']=='CONDITIONAL' for x in base['summary']['autocorrelation'].values()),
           'drift':all(v['z'] is not None and abs(v['z'])<2.5 and v['B3_minus_B1']['z'] is not None and abs(v['B3_minus_B1']['z'])<2.5 for v in base['summary']['drift'].values()),
           'spectral_ed_gate':'UNRESOLVED_NOT_YET_INTEGRATED'}
    return {'status':'UNRESOLVED_REQUIRED_GATES','flags':flags,'equal_observable_controls':limits,
            'scope':'Gaussian transfer is generally global O(dt); two spacings do not verify asymptotic scaling; spectral ED gate remains unimplemented'}


def main():
    p=argparse.ArgumentParser();p.add_argument('--chains',type=int,default=16);p.add_argument('--processes',type=int,default=16)
    p.add_argument('--warmup',type=int,default=180);p.add_argument('--block',type=int,default=30);p.add_argument('--measure-every',type=int,default=2)
    p.add_argument('--sizes',nargs='+',type=int,default=(4,5));p.add_argument('--couplings',nargs='+',type=float,default=(.3,1.,3.,4.))
    p.add_argument('--controls-g',type=float,default=1.);p.add_argument('--seed',type=int,default=20261209)
    p.add_argument('--output',type=Path,default=Path('dqcp_v2/validation_turn6_work.json'));args=p.parse_args()
    if args.chains<6 or args.chains%2 or args.warmup<1 or args.block<1 or args.measure_every<1:raise ValueError('invalid controls')
    outdir=args.output.parent/(args.output.stem+'_raw');outdir.mkdir(parents=True,exist_ok=True)
    doc={'schema':'dqcp-v2-turn6-v1','status':'RUNNING','predeclared':{'chains':args.chains,'warmup':args.warmup,
          'block_length':args.block,'measurement_interval':args.measure_every,'processes':args.processes,'seed':args.seed,
          'sampler':'slice_pcn','bridge_weight':.25,'bridge_theta0':.9,'bridge_geometry':'orbital_rotating',
          'anchors':4,'lag_stride':3,'ess_min':.85,'drift_z_max':2.5,'plateau_budget_EJ':.2,
          'dt_theta_energy_budget':.15,'dt_theta_m2_budget':.08,'ed_familywise_alpha':.01},'points':[],'controls':[]}
    def save():args.output.write_text(json.dumps(_json(doc),indent=2,allow_nan=False)+'\n',encoding='utf8')
    save()
    for n in args.sizes:
        for g in args.couplings:
            done={}
            for kind in (('base','dt_half','theta_double') if g==args.controls_g else ('base',)):
                print(f'START N={n} g={g} {kind}',flush=True)
                try:
                    row=execute(n,g,kind,args,outdir);done[kind]=row;doc['points'].append(row)
                    print(f"DONE N={n} g={g} {kind} elapsed={row['elapsed_s']:.1f}",flush=True)
                except Exception as exc:
                    doc['points'].append({'N':n,'g':g,'kind':kind,'status':'UNRESOLVED_EXCEPTION','error':str(exc),'traceback':traceback.format_exc()})
                    print('FAILED',n,g,kind,exc,flush=True)
                save()
            if all(k in done for k in ('base','dt_half','theta_double')):
                doc['controls'].append({'N':n,'g':g,**controls(done['base'],done['dt_half'],done['theta_double'])});save()
    doc['status']='UNRESOLVED_REQUIRED_GATES';save();print('FINISHED',flush=True)

if __name__=='__main__':main()
