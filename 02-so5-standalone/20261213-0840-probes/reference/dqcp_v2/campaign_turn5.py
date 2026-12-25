"""Bounded, predeclared N=4,5 PQMC-vs-finite-Theta ED validation campaign."""
import argparse,json,time,traceback
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import eigsh
from . import ed,operators,geometry,validate_ed,analysis


def _json(x):
    if isinstance(x,np.ndarray):return _json(x.tolist())
    if isinstance(x,np.generic):return _json(x.item())
    if isinstance(x,complex):return {'real':_json(x.real),'imag':_json(x.imag)}
    if isinstance(x,float) and not np.isfinite(x):return None
    if isinstance(x,dict):return {str(k):_json(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [_json(v) for v in x]
    return x


def pilot_ej(n,g):
    source,h=ed.hamiltonian(n,g,0);e,v=eigsh(h,k=1,which='SA',v0=np.ones(len(source)))
    target,ht=ed.hamiltonian(n,g,1,lz=0);k=min(24,len(target)-1)
    w,u=eigsh(ht,k=k,which='SA',v0=np.ones(len(target)));order=np.argsort(w);w=w[order];u=u[:,order]
    _,a=operators.one_body_channel(n,'current_J');o=ed.one_body_matrix(source,target,a)
    weights=np.abs(u.conj().T@(o@v[:,0]))**2;idx=np.flatnonzero(weights>max(float(weights.max())*1e-9,1e-12))
    if not len(idx):raise RuntimeError('ED current pilot unresolved')
    return float(w[idx[0]]-e[0]),float(weights[idx[0]])


def pairs_for(slices,lags):
    start=(slices-max(lags))//2-10*(slices//80 if slices<=160 else 2)
    if start<1:raise ValueError('insufficient outer buffer')
    pairs=tuple(sorted({p for lag in lags for p in ((start,start+lag),(slices-start-lag,slices-start))}))
    if any((slices-j,slices-i) not in pairs for i,j in pairs):raise AssertionError('reflection failed')
    return pairs


def execute_point(n,g,kind,*,chains,warmup,block,processes,seed,outdir):
    start=time.perf_counter();ej,weight=pilot_ej(n,g);base_dt=round(.18/ej,4)
    dt=base_dt/2 if kind=='dt_half' else base_dt
    slices=160 if kind in ('dt_half','theta_double') else 80
    scale=2 if kind=='dt_half' else 1
    plan=geometry.plan_times(base_dt,ej,0.,x_max=2.25,extra_x=.25,lag_stride=5,exterior_time=base_dt*10,n_anchors=2)
    lags=tuple(k*scale for k in plan.lag_steps);pairs=pairs_for(slices,lags)
    times=np.array(plan.lag_steps)*base_dt
    if len(times)<6:raise RuntimeError('physical pilot has too few lag points')
    t0=float(times[1]);td=float(times[2]);window=(float(times[3]),float(times[-1]))
    task=f'turn5_N{n}_g{g:g}_{kind}';ids=tuple(range(chains))
    point_dir=outdir/task
    result=validate_ed.run_singlet_smoke(n=n,g=g,dt=dt,slices=slices,chain_ids=ids,root_seed=seed,
        task_id=task,pairs=pairs,block_length=block,warmup=warmup,step=.18,processes=processes,output_dir=point_dir,
        all_channels=True,spotcheck=True,fit_window=window,operator_index=(2 if n>=5 else 1),
        training_chain_ids=ids[:chains//2],gevp_times=(t0,td))
    summary=validate_ed.summarize_validation_run(result,pairs,dt,fit_window=window)
    # Retain exact anchor arrays alongside raw chain sums for independent reanalysis.
    exact=result['exact_grid'];np.savez_compressed(point_dir/'exact_grid.npz',singlet_raw=exact['singlet_raw'],
        singlet_connected=exact['singlet_connected'],singlet_early=exact['singlet_early'],singlet_late=exact['singlet_late'],
        **{'channel_'+k:v for k,v in exact['channels_raw'].items()})
    return {'N':n,'g':g,'kind':kind,'dt':dt,'theta':slices*dt,'slices':slices,'chains':chains,'warmup':warmup,
            'block_length':block,'seed':seed,'pairs':pairs,'pilot_ej':ej,'pilot_weight':weight,
            'pilot_source':'independent same-g ED; exploratory finite-N timing only',
            'lag_x':[float(l*dt*ej/2) for l in lags], 'fit_window_tau':window,'gevp_t0_tau':t0,'gevp_td_tau':td,
            'elapsed_s':time.perf_counter()-start,'summary':summary,'high_precision':result['high_precision'],
            'raw_path':str(point_dir/'raw_blocks.npz'),'exact_path':str(point_dir/'exact_grid.npz'),
            'status':'UNRESOLVED_MISSING_FULL_CONTROLS'}


def evaluate_controls(base,fine,deep):
    """Fixed-budget controls; do not infer convergence from two spacings."""
    checks={}
    for key,budget in (('energy',.15),('m2',.08)):
        a=base['summary']['equal'][key];b=fine['summary']['equal'][key];c=deep['summary']['equal'][key]
        dt=analysis.compare_control(a['value'],b['value'],a['se'],b['se'],budget=budget)
        th=analysis.compare_control(a['value'],c['value'],a['se'],c['se'],budget=budget)
        checks[key]={'dt_control':dt,'theta_control':th}
    flags={'dt':all(v['dt_control']['status']=='CONDITIONAL_PASS' for v in checks.values()),
           'theta':all(v['theta_control']['status']=='CONDITIONAL_PASS' for v in checks.values()),
           'drift':all(v['z'] is not None and abs(v['z'])<2.5 for v in base['summary']['drift'].values()),
           'autocorrelation':all(v['status']=='CONDITIONAL' for v in base['summary']['autocorrelation'].values()),
           'high_precision':base['high_precision']['status']=='EMPIRICALLY_VERIFIED_HIGH_PREC',
           'all_channel_plateaux':False,'finite_theta_extrapolation':False,'whole_path_error_bound':False}
    return {'status':'PASS' if all(flags.values()) else 'UNRESOLVED_REQUIRED_GATES',
            'flags':flags,'equal_observable_controls':checks,
            'budget_declared_before_sampling':{'energy_abs':.15,'m2_abs':.08,'control_z':2.,'drift_z':2.5}}


def main():
    p=argparse.ArgumentParser();p.add_argument('--chains',type=int,default=32);p.add_argument('--warmup',type=int,default=80)
    p.add_argument('--block',type=int,default=30);p.add_argument('--processes',type=int,default=16)
    p.add_argument('--sizes',nargs='+',type=int,default=(4,5));p.add_argument('--couplings',nargs='+',type=float,default=(.3,1.,3.,4.))
    p.add_argument('--controls-g',type=float,default=1.);p.add_argument('--seed',type=int,default=20261208)
    p.add_argument('--output',type=Path,default=Path('dqcp_v2/validation_ed_n4_n5.json'))
    args=p.parse_args()
    if args.chains<6 or args.chains%2 or args.block<1 or args.warmup<1:raise ValueError('invalid chain or block controls')
    outdir=args.output.parent/(args.output.stem+'_raw');outdir.mkdir(parents=True,exist_ok=True)
    doc={'schema':'dqcp-v2-turn5-v1','status':'RUNNING','predeclared':{'chains':args.chains,'warmup':args.warmup,
         'block_length':args.block,'processes':args.processes,'sizes':args.sizes,'couplings':args.couplings,
         'controls_g':args.controls_g,'seed':args.seed,'dt_formula':'round(0.18/EJ_ED,4)',
         'fit':'physical pilot x: delayed t0 at first positive lag, td at second, fit after td',
         'control_budgets':{'energy_abs':.15,'m2_abs':.08,'z':2,'drift_z':2.5}},'points':[],'controls':[]}
    def save():args.output.write_text(json.dumps(_json(doc),indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8')
    save()
    for n in args.sizes:
        for g in args.couplings:
            kinds=('base','dt_half','theta_double') if g==args.controls_g else ('base',)
            completed={}
            for kind in kinds:
                print(f'START N={n} g={g} {kind}',flush=True)
                try:
                    row=execute_point(n,g,kind,chains=args.chains,warmup=args.warmup,block=args.block,
                                      processes=args.processes,seed=args.seed,outdir=outdir)
                    completed[kind]=row;doc['points'].append(row)
                    print(f"DONE N={n} g={g} {kind} elapsed={row['elapsed_s']:.1f}s",flush=True)
                except Exception as exc:
                    row={'N':n,'g':g,'kind':kind,'status':'UNRESOLVED_EXCEPTION','error':str(exc),'traceback':traceback.format_exc()}
                    doc['points'].append(row);print(f'FAILED {n} {g} {kind}: {exc}',flush=True)
                save()
            if all(k in completed for k in ('base','dt_half','theta_double')):
                doc['controls'].append({'N':n,'g':g,**evaluate_controls(completed['base'],completed['dt_half'],completed['theta_double'])});save()
    doc['status']='UNRESOLVED_REQUIRED_GATES';save();print('FINISHED',flush=True)

if __name__=='__main__':main()
