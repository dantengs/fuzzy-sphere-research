"""Focused deep-projection ED audit with checkpointed independent chains."""
import argparse,json,time,traceback
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from . import geometry,validate_ed,parallel
from .campaign_turn5 import _json,pilot_ej
from .campaign_turn6 import four_anchor_pairs,plateau_diagnostics,compare_ed


def checkpoint(run,path):
    chains=run['chains'];data={'chain_ids':np.asarray(run['chain_ids']),
        'final_fields':np.stack([c['final_fields'] for c in chains]),
        'final_step':np.array([c['final_step'] for c in chains])}
    for block in ('B1','B2','B3'):
        for key in ('weight_numerator','one_numerator','late_one_numerator','two_numerator','count'):
            data[block+'_'+key]=np.concatenate([c['blocks'][block][key] for c in chains])
        for key in chains[0]['channel_raw_sums'][block]:
            data[block+'_channel_'+key]=np.concatenate([c['channel_raw_sums'][block][key] for c in chains])
    for key in ('energy','m2','accept','weight'):data['series_'+key]=np.stack([c['series'][key] for c in chains])
    for k in ('max_condition','max_cut_logdet_spread'):
        for name in ('fields','score','sweep'):data[f'worst_{k}_{name}']=np.stack([c['worst_paths'][k][name] for c in chains])
    np.savez_compressed(path,**data)


def exact_basis_check(grid,pairs,dt,subspace,t0,td):
    lags=tuple(sorted({b-a for a,b in pairs}));times=np.array(lags)*dt
    mat=np.stack([np.mean(grid['singlet_connected'][[b-a==d for a,b in pairs]],axis=0) for d in lags])
    mat=np.take(np.take(mat,subspace,axis=-2),subspace,axis=-1)
    i=int(np.flatnonzero(np.isclose(times,t0,rtol=0,atol=1e-12))[0]);j=int(np.flatnonzero(np.isclose(times,td,rtol=0,atol=1e-12))[0])
    try:
        values,vectors=eigh((mat[j]+mat[j].conj().T)/2,(mat[i]+mat[i].conj().T)/2)
        v=vectors[:,-1];curve=np.einsum('i,tij,j->t',v.conj(),mat,v).real
        effective=np.log(curve[:-1]/curve[1:])/np.diff(times)
        return {'status':'AVAILABLE_EXACT_FINITE_THETA','training_t0':t0,'training_td':td,
                'eigenvalues':values,'times':times,'projected_curve':curve,'effective_gaps':effective,
                'scope':'same exact ED matrix used for both training and validation; deterministic reference only'}
    except (ValueError,np.linalg.LinAlgError) as e:return {'status':'UNRESOLVED_EXACT_METRIC','reason':str(e)}


def main():
    p=argparse.ArgumentParser();p.add_argument('--n',type=int,choices=(4,5),required=True)
    p.add_argument('--chains',type=int,default=48);p.add_argument('--batch',type=int,default=16)
    p.add_argument('--processes',type=int,default=16);p.add_argument('--warmup',type=int,default=300)
    p.add_argument('--block',type=int,default=100);p.add_argument('--seed',type=int,default=20261210)
    p.add_argument('--variant',choices=('deep','deep_half','shallow'),default='deep')
    p.add_argument('--output',type=Path,required=True);args=p.parse_args()
    if args.chains<8 or args.chains%2 or args.batch<1 or args.warmup<1 or args.block<1:raise ValueError('invalid controls')
    n=args.n;g=1.;ej,ej_weight=pilot_ej(n,g);base_dt=round(.18/ej,4)
    scale=2 if args.variant=='deep_half' else 1;dt=base_dt/scale
    slices={'deep':160,'deep_half':320,'shallow':80}[args.variant]
    lags=tuple(x*scale for x in range(0,19,2));pairs=four_anchor_pairs(slices,lags,scale);times=np.array(lags)*dt
    t0=float(times[2]);td=float(times[3]);window=(float(times[4]),float(times[8]));ids=tuple(range(args.chains));task=f'turn7_N{n}_g1_{args.variant}'
    outdir=args.output.parent/(args.output.stem+'_raw');outdir.mkdir(parents=True,exist_ok=True)
    doc={'status':'RUNNING','N':n,'g':g,'variant':args.variant,'dt':dt,'theta':dt*slices,'slices':slices,'pilot_ej':ej,'pilot_weight':ej_weight,
         'chains':args.chains,'batch':args.batch,'warmup':args.warmup,'block_length':args.block,'measure_every':1,
         'bridge_weight':.25,'bridge_theta0':.9,'bridge_geometry':'orbital_rotating','seed':args.seed,
         'pairs':pairs,'lag_x':(times*ej/2),'training_t0':t0,'training_td':td,'fit_window':window,
         'predeclared_gates':{'ess_min':.85,'ed_alpha_familywise':.01,'drift_z_max':2.5,'plateau_budget_EJ':.2,
           'dt_energy_abs_budget':.15,'dt_m2_abs_budget':.08,'gevp_required_rank':2 if n==5 else 1,
           'signal_to_noise_min':2.,'finite_sample_ratio':'conditional','training_and_validation':'disjoint chain IDs'},
         'checkpoint_files':[],'batches_complete':0,'start_monotonic':time.perf_counter()}
    def save():args.output.write_text(json.dumps(_json(doc),indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf8')
    save();start=time.perf_counter();all_chains=[]
    try:
        for begin in range(0,len(ids),args.batch):
            batch=ids[begin:begin+args.batch];print('START N',n,'chains',batch[0],'-',batch[-1],flush=True)
            run=parallel.run_singlet_chains(n=n,g=g,dt=dt,slices=slices,chain_ids=batch,root_seed=args.seed,
                task_id=task,pairs=pairs,block_length=args.block,warmup=args.warmup,step=.35,
                processes=min(args.processes,len(batch)),all_channels=True,sampler='slice_pcn',bridge_weight=.25,measure_every=1)
            path=outdir/f'checkpoint_{begin:04d}_{begin+len(batch)-1:04d}.npz';checkpoint(run,path)
            all_chains.extend(run['chains']);doc['checkpoint_files'].append(str(path));doc['batches_complete']+=1;doc['elapsed_s']=time.perf_counter()-start;save()
            print('DONE N',n,'completed_chains',len(all_chains),'elapsed',round(doc['elapsed_s'],1),flush=True)
        precomputed={'chain_ids':ids,'chains':all_chains,'status':'UNRESOLVED_LONG_PRODUCT_CERTIFICATE'}
        result=validate_ed.run_singlet_smoke(n=n,g=g,dt=dt,slices=slices,chain_ids=ids,root_seed=args.seed,task_id=task,
            pairs=pairs,block_length=args.block,warmup=args.warmup,step=.35,processes=args.processes,output_dir=outdir,
            all_channels=True,fit_window=window,operator_index=2 if n==5 else 1,training_chain_ids=ids[:len(ids)//2],
            gevp_times=(t0,td),sampler='slice_pcn',bridge_weight=.25,_precomputed_run=precomputed)
        main_idx=(1,2) if n==5 else (1,);full_idx=tuple(range(3 if n==5 else 2))
        kwargs=dict(fit_window=window,operator_index=2 if n==5 else 1,training_chain_ids=ids[:len(ids)//2],
                    gevp_times=(t0,td),deterministic_weights=False,include_diff=True)
        main=validate_ed.singlet_diagnostics(result['blocks'],ids,pairs,dt,gevp_indices=main_idx,required_gevp_rank=len(main_idx),**kwargs)
        full=validate_ed.singlet_diagnostics(result['blocks'],ids,pairs,dt,gevp_indices=full_idx,required_gevp_rank=len(full_idx),**kwargs)
        summary=validate_ed.summarize_validation_run(result,pairs,dt,fit_window=window)
        exact=result['exact_grid'];np.savez_compressed(outdir/'exact_grid.npz',singlet_raw=exact['singlet_raw'],
            singlet_connected=exact['singlet_connected'],singlet_early=exact['singlet_early'],singlet_late=exact['singlet_late'],
            **{'channel_'+k:v for k,v in exact['channels_raw'].items()})
        doc.update({'status':'UNRESOLVED_REQUIRED_CONTROLS','summary':summary,'main_subspace':main,'full_subspace_diagnostic':full,
                    'ed_main_subspace':exact_basis_check(exact,pairs,dt,main_idx,t0,td),
                    'ed_full_subspace':exact_basis_check(exact,pairs,dt,full_idx,t0,td),
                    'plateau_gate':plateau_diagnostics(result,pairs,dt,ej),'ed_curve_gate':compare_ed(summary),
                    'high_precision':result['high_precision'],'raw_path':result['raw_file'],'exact_path':str(outdir/'exact_grid.npz'),
                    'elapsed_s':time.perf_counter()-start});save();print('FINISHED N',n,flush=True)
    except Exception as exc:
        doc.update({'status':'UNRESOLVED_EXCEPTION','error':str(exc),'traceback':traceback.format_exc(),'elapsed_s':time.perf_counter()-start});save();print('FAILED N',n,str(exc),flush=True);raise

if __name__=='__main__':main()
