"""Only scheduling. Delegate independent calls to Carbon's original functions in separate workers."""
import os, sys, functools, json, time, hashlib, importlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
for n in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[n]='1'
base=Path(__file__).resolve().parent
sys.path.insert(0,str(Path.cwd()))
sys.path.append(str(base.parent/'literature_review_2612_27410'/'python_deps'))
import phase2_bootstrap_vs_slowflow_and_singlet as p
import phase2_fix_input
import pandas as pd
def unmodified_inputs():
    return p.extract_paper2_inputs(Path('raw'))
def job(j,mode,pars,stamp):
    start=time.perf_counter()
    output=base/'tasks'/f'{stamp}_{j:02d}_{mode}.json'
    if output.is_file():
        return json.loads(output.read_text(encoding='utf8'))
    if mode=='spectrum':
        result=p.analyze_singlet_sequence_prior_free(pars)
    else:
        f=pd.read_csv('so5_fig2a_Q78_38_table.csv')
        fn={'flow':p.run_task2a_global_and_holdout,'profile':p.scan_omega_profile_bs,'local':p.test_local_fss_and_beta_slope_at_bs}[mode]
        result=fn(f,*pars)
    d={'task':j,'mode':mode,'elapsed':time.perf_counter()-start,'output':result}
    out=json.dumps(d,ensure_ascii=False,indent=2,default=lambda x:x.item())
    output.write_text(out,encoding='utf8')
    return d
def main():
    (base/'tasks').mkdir(exist_ok=True)
    inputs=unmodified_inputs()
    rows=inputs['singlet_sequence']
    assert [r['N_orb'] for r in rows]==list(range(5,13))
    cs=inputs['bootstrap_candidates']
    c=cs['Lambda23_gt4_eq18_primary']
    key=c['Delta_phi'],c['Delta_s']
    jobs=[('flow',(*key,25)),('flow',(*key,13)),('flow',(*key,49)),('flow',(*key,25,None,7)),('flow',(*key,13,97)),
          ('spectrum',rows),('profile',(*key,25)),('local',(*key,400))]
    for v in cs.values():
        k='flow',(v['Delta_phi'],v['Delta_s'],25)
        if k not in jobs: jobs.append(k)
    dig=hashlib.sha256(Path(p.__file__).read_bytes()+Path('so5_fig2a_Q78_38_table.csv').read_bytes()+json.dumps(jobs,sort_keys=True).encode()).hexdigest()[:12]
    print(dig,'jobs',len(jobs),flush=True)
    t0=time.perf_counter()
    results={}
    with ProcessPoolExecutor(max_workers=min(10,len(jobs))) as pool:
        futures=[pool.submit(job,i,m,a,dig) for i,(m,a) in enumerate(jobs)]
        for fut in as_completed(futures):
            v=fut.result()
            results[v['task']]=v['output']
            print(v['task'],v['mode'],round(v['elapsed'],2),'s',len(results),'of',len(jobs),flush=True)
    def gather(f,dphi,ds,n_min=25,holdout_max=None,theta_min_idx=0):
        idx=jobs.index(('flow',(dphi,ds,n_min,holdout_max,theta_min_idx)) if theta_min_idx else ('flow',(dphi,ds,n_min,holdout_max)) if holdout_max else ('flow',(dphi,ds,n_min)))
        return results[idx]
    p.extract_paper2_inputs=lambda *a:inputs
    p.run_task2a_global_and_holdout=gather
    p.analyze_singlet_sequence_prior_free=lambda *a,**kw:results[5]
    p.scan_omega_profile_bs=lambda *a,**kw:results[6]
    p.test_local_fss_and_beta_slope_at_bs=lambda *a,**kw:results[7]
    print('elapsed',time.perf_counter()-t0,flush=True)
    p.main()
if __name__=='__main__':main()
