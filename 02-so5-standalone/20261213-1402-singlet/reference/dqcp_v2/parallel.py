"""Spawned chain batches with deterministic streams and raw observable sums."""
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import os
import numpy as np
from .propagator import Strang2Sym,make_propagator
from .sampler import PCNSampler,SlicePCNSampler,ThreeBlockAccumulator
from .correlators import measure_spin_singlets,measure_spin_all
from .native.runtime import compute_provenance, resolve_measurement, resolve_sampler


def _batch_worker(job):
    from threadpoolctl import threadpool_limits
    with threadpool_limits(limits=1):
        cids=tuple(job['chain_ids'])
        b_len=len(cids)
        measurement_backend=resolve_measurement(job.get('measurement_backend'),
                                                supported=not job['all_channels'] or job['n'] >= 2)
        p=make_propagator(job.get('propagator_kind','strang2_sym'),job['n'],job['g'],job['dt'],**(job.get('propagator_kwargs') or {}))
        if job['sampler']=='slice_pcn':
            s=SlicePCNSampler(p,job['slices'],job['root_seed'],job['task_id'],cids,
                     step=job['step'],warmup=job['warmup'],bridge_weight=job['bridge_weight'],
                     bridge_theta0=job['bridge_theta0'],bridge_geometry=job['bridge_geometry'],
                     collective_step=job.get('collective_step',0.0),
                     init_mode=job.get('init_mode','gaussian'),
                     sampler_backend=job.get('sampler_backend'))
            sampler_backend=s.sampler_backend
        else:
            sampler_backend=resolve_sampler(job.get('sampler_backend'),supported=False)
            s=PCNSampler(p,job['slices'],job['root_seed'],job['task_id'],cids,
                         step=job['step'],warmup=job['warmup'],
                         init_mode=job.get('init_mode','gaussian'))
        backend=compute_provenance(sampler_backend,measurement_backend)
        tensor_refinements=0
        for _ in range(job['warmup']):s.sweep()
        accumulator=None;last_measurement=None;extras={}
        worst=[{} for _ in range(b_len)]
        series=[{'energy':[],'m2':[],'accept':[],'weight':[]} for _ in range(b_len)]
        accept_interval=[[] for _ in range(b_len)]
        for sweep in range(3*job['block_length']*job['measure_every']):
            accepted=s.sweep()
            for ci in range(b_len):
                accept_interval[ci].append(float(np.mean(accepted[ci])))
            if (sweep+1)%job['measure_every']:continue
            for ci in range(b_len):
                series[ci]['accept'].append(float(np.mean(accept_interval[ci])))
                accept_interval[ci]=[]
            measurement=sweep//job['measure_every']
            weight=s.reweight.copy() if job['sampler']=='slice_pcn' else np.ones(b_len)
            for ci in range(b_len):
                series[ci]['weight'].append(float(weight[ci]))
            layers=s.layers if job['sampler']=='slice_pcn' else np.stack([p.layer(s.fields[:,i,:]) for i in range(job['slices'])])
            if job['all_channels']:
                all_results=measure_spin_all(layers,job['pairs'],job['g'],relatives=job.get('relatives'),
                                             measurement_backend=measurement_backend)
                if measurement_backend=='cpp':
                    tensor_refinements+=int(all_results['tensor_refinements'])
                m=all_results['singlet']
                block=f'B{measurement//job["block_length"]+1}'
                values={name:np.stack([row['two_point'][name] for row in all_results['spin_channels']],axis=1)
                        for name in all_results['spin_channels'][0]['two_point']}
                time_idx={t:i for i,t in enumerate(m['unique_times'])}
                for name in all_results['spin_channels'][0]['two_point']:
                    endpoint=np.full((b_len,len(time_idx)),np.nan+0j)
                    for (t1,t2),row in zip(job['pairs'],all_results['spin_channels']):
                        for t,v in ((t1,row['early_one_point'][name]),(t2,row['late_one_point'][name])):
                            old=endpoint[:,time_idx[t]];seen=np.isfinite(old)
                            if np.any(seen & (np.abs(old-v)>1e-10*np.maximum(1.,np.abs(v)))):
                                raise FloatingPointError('scalar endpoint inconsistent across anchors')
                            endpoint[:,time_idx[t]]=v
                    values[name+'_1pt_by_time']=endpoint
                for key in ('energy','m2'):values[key]=all_results['equal_time'][key]
                for ci in range(b_len):
                    for key in ('energy','m2'):series[ci][key].append(complex(values[key][ci]))
                values['S_L']=np.stack(all_results['equal_time']['S_L'],axis=1)
                if block not in extras:extras[block]={key:np.zeros_like(value) for key,value in values.items()}
                for key,value in values.items():extras[block][key]+=weight.reshape((len(weight),)+(1,)*(value.ndim-1))*value
            else:
                m=measure_spin_singlets(layers,job['pairs'],relatives=job.get('relatives'),
                                        measurement_backend=measurement_backend)
            last_measurement=m
            for criterion in ('max_condition','max_cut_logdet_spread'):
                c_scores=m['chain_'+criterion]
                for ci in range(b_len):
                    score=float(c_scores[ci])
                    if criterion not in worst[ci] or score>worst[ci][criterion]['score']:
                        worst[ci][criterion]={'score':score,'fields':s.fields[ci].copy(),'sweep':sweep+1}
            if accumulator is None:
                accumulator=ThreeBlockAccumulator(cids,len(m['unique_times']),
                                                   len(job['pairs']),len(m['relative']),job['block_length'])
            accumulator.add(weight,m['one_point'],m['two_point'])
        exported=accumulator.export()['blocks']
        out_chains=[]
        for ci,cid in enumerate(cids):
            c_blocks={
                bname:{k:(v[ci:ci+1].copy() if isinstance(v,np.ndarray) else (cid,)) for k,v in bdict.items()}
                for bname,bdict in exported.items()
            }
            c_extras={
                bname:{k:v[ci:ci+1].copy() for k,v in bdict.items()}
                for bname,bdict in extras.items()
            } if extras else {}
            out_chains.append({
                'chain_id':cid,'blocks':c_blocks,
                'final_fields':s.fields[ci].copy(),'final_step':float(s.steps[ci]),
                'unique_times':last_measurement['unique_times'],'pair_indices':last_measurement['pair_indices'],
                'relative':last_measurement['relative'],'numerical_status':s.status,
                'channel_raw_sums':c_extras,'worst_paths':worst[ci],
                'series':{key:np.asarray(value) for key,value in series[ci].items()}
            })
        counts={'reference_replays':int(getattr(s,'reference_replays',0)),
                'near_replays':int(getattr(s,'near_replays',0)),
                'tensor_refinements':tensor_refinements}
        return out_chains,backend,counts


def _chain_worker(job):
    single_job=dict(job)
    single_job['chain_ids']=(job['chain_id'],)
    chains,_,_=_batch_worker(single_job)
    return chains[0]


def run_singlet_chains(*,n,g,dt,slices,chain_ids,root_seed,task_id,pairs,
                       block_length,warmup=0,step=.3,processes=1,all_channels=False,
                       sampler='whole_path',bridge_weight=0.,bridge_theta0=.9,bridge_geometry='orbital_rotating',measure_every=1,
                       propagator_kind='strang2_sym',propagator_kwargs=None,relatives=None,collective_step=0.0,
                       chains_per_worker=1,init_mode='gaussian',sampler_backend=None,measurement_backend=None):
    """Return chain-ordered B1/B2/B3 raw sums; no normalized subtraction.

    Chain-level RNG streams and diagnostics are invariant under process count
    and chains_per_worker batching (use chains_per_worker='auto' to amortize
    vectorized linear algebra across chains assigned to each worker).
    """
    ids=tuple(chain_ids)
    if not ids or len(set(ids))!=len(ids) or processes<1 or block_length<1 or not isinstance(measure_every,int) or measure_every<1:raise ValueError('invalid execution controls')
    if sampler not in ('whole_path','slice_pcn') or (sampler=='whole_path' and bridge_weight!=0):raise ValueError('invalid sampler/bridge selection')
    if chains_per_worker=='auto':
        cpw=max(1,(len(ids)+processes-1)//processes)
    elif isinstance(chains_per_worker,bool) or not isinstance(chains_per_worker,int) or chains_per_worker<1:
        raise ValueError('chains_per_worker must be positive int or "auto"')
    else:
        cpw=chains_per_worker
    batches=[ids[i:i+cpw] for i in range(0,len(ids),cpw)]
    jobs=[{'n':n,'g':g,'dt':dt,'slices':slices,'chain_ids':batch,'root_seed':root_seed,
           'task_id':task_id,'pairs':tuple(tuple(p) for p in pairs),'block_length':block_length,
           'warmup':warmup,'step':step,'all_channels':all_channels,'sampler':sampler,'bridge_weight':bridge_weight,
           'bridge_theta0':bridge_theta0,'bridge_geometry':bridge_geometry,'measure_every':measure_every,
           'propagator_kind':propagator_kind,'propagator_kwargs':dict(propagator_kwargs or {}),
           'sampler_backend':sampler_backend,'measurement_backend':measurement_backend,
           'relatives':relatives,'collective_step':collective_step,'init_mode':init_mode} for batch in batches]
    envkeys=('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS')
    before={k:os.environ.get(k) for k in envkeys}
    try:
        for k in envkeys:os.environ[k]='1'
        if processes==1:
            nested=[_batch_worker(job) for job in jobs]
        else:
            with ProcessPoolExecutor(max_workers=min(processes,len(jobs)),mp_context=multiprocessing.get_context('spawn')) as pool:
                nested=list(pool.map(_batch_worker,jobs))
    finally:
        for k,v in before.items():
            if v is None:os.environ.pop(k,None)
            else:os.environ[k]=v
    # Replay counts refer to full sweeps of a batch, including warmup. Do not
    # duplicate them for each chain when unpacking the per-chain raw arrays.
    groups,backends,counts=zip(*nested)
    if any(backend!=backends[0] for backend in backends[1:]):
        raise RuntimeError('inconsistent sampler or measurement backends across workers')
    execution_backend=dict(backends[0])
    execution_backend.update({key:sum(row[key] for row in counts) for key in counts[0]})
    flat=[item for group in groups for item in group]
    by_id={r['chain_id']:r for r in flat};result=[by_id[c] for c in ids]
    return {'status':'UNRESOLVED_LONG_PRODUCT_CERTIFICATE','chain_ids':ids,'chains':result,
            'propagator_kind':propagator_kind,'execution_backend':execution_backend,
            'scope':('M-averaged spectroscopy and singlets' if all_channels else 'singlet only')+
                    '; no dt/Theta/plateau controls or production certificate'}
