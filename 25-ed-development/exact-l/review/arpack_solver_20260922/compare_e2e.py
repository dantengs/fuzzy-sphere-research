"""Compare the declared SO(5) target channels, not unequal all-irrep outputs."""
import argparse, datetime, hashlib, json, math
try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib
from pathlib import Path

TARGETS={'scalar':0,'stress':0,'descendant':0,'vector':2}
METRICS={'vacuum_energy':3e-7,'alpha':1e-6,'delta_s':1e-5,
         'ope_original':1e-5,'ope_raw_projected':1e-5,
         'ope_expanded_target':1e-5,'ope_expanded_source':1e-5,
         'raw_calibration':1e-5,'fitted_calibration':1e-5}

def physics(a,b):
    checks=[]
    def gate(name,ok,**details):
        checks.append(dict(name=name,pass_gate=bool(ok),**details))
    gate('model',a.get('model')==b.get('model')=='dqcp')
    gate('particle_size',a.get('N')==b.get('N')==10)
    gate('coupling',float(a['theta'])==float(b['theta'])==-0.9437)
    for key in ('energy_scale_convention','ope_convention'):
        gate(key,a.get(key)==b.get(key),baseline=a.get(key),candidate=b.get(key))
    for name,c in TARGETS.items():
        def selected(s):
            st=s['states'][name]
            arrays=[st[k] for k in ('energies','C2','C2_residuals','absolute_residuals')]
            if len({len(v) for v in arrays})!=1: raise ValueError('state array shape mismatch')
            return sorted((e,cr,hr) for e,q,cr,hr in zip(*arrays) if abs(q-c)<2e-5)
        aa,bb=selected(a),selected(b)
        gate(name+'_target_count',len(aa)==len(bb),baseline=len(aa),candidate=len(bb))
        diffs=[abs(x[0]-y[0]) for x,y in zip(aa,bb)]
        gate(name+'_energies',len(aa)==len(bb) and max(diffs,default=math.inf)<=3e-7,
             max_difference=max(diffs,default=None),tolerance=3e-7)
        for tag,rows in [('baseline',aa),('candidate',bb)]:
            gate(name+'_'+tag+'_H_residual',bool(rows) and max(x[2] for x in rows)<=2e-7)
            gate(name+'_'+tag+'_C2_residual',bool(rows) and max(x[1] for x in rows)<=2e-5)
        gate(name+'_candidate_only_declared_irrep',len(bb)==len(b['states'][name]['energies']))
    for key,tol in METRICS.items():
        delta=abs(float(a[key])-float(b[key])) if key in a and key in b else math.inf
        gate(key,math.isfinite(delta) and delta<=tol,baseline=a.get(key),candidate=b.get(key),
             difference=delta if math.isfinite(delta) else None,tolerance=tol)
    for key in ('raw_K2_eigenvalues','raw_projected_gaps'):
        aa,bb=sorted(a.get(key,[])),sorted(b.get(key,[]))
        delta=max((abs(x-y) for x,y in zip(aa,bb)),default=math.inf)
        gate(key,len(aa)==len(bb) and delta<=1e-5,baseline_count=len(aa),candidate_count=len(bb),
             max_difference=delta if math.isfinite(delta) else None,tolerance=1e-5)
    # The exact 0.25 cutoff is part of the same physical projection prescription.
    gate('K2_threshold',a.get('K2_threshold')==b.get('K2_threshold')==0.25)
    return dict(status='PASS_TARGET_PHYSICS_COMPARISON' if all(x['pass_gate'] for x in checks) else 'FAIL',
                scope='Matching C2=0 scalar/stress/descendant and C2=2 vector windows only; baseline other irreps excluded. Delta_T=3 is calibration, not independent agreement.',checks=checks)

def resources(directory):
    entries=[]
    for p in sorted(Path(directory).rglob('resources.json')):
        d=json.loads(p.read_text())
        if d.get('status')!='complete' or d.get('exitcode')!=0: continue
        wall=d['wall_seconds'];cpu=d['child_cpu_seconds']
        rss=d.get('children_rusage_after',{}).get('maxrss_raw')
        if rss is not None and d.get('ru_maxrss_units')=='KiB': rss*=1024
        else: rss=None
        entries.append(dict(stage=p.parent.name,path=str(p),wall_seconds=wall,cpu_seconds=cpu,
            average_cores=cpu/wall,allocated_cores=d['allocated_cores'],
            sampled_tree_peak_bytes=d.get('peak_sampled_aggregate_rss_bytes'),child_hwm_bytes=rss,
            start=d.get('started_utc'),finish=d.get('finished_utc')))
    return dict(stages=entries,node_hours=sum(x['wall_seconds'] for x in entries)/3600,
                busy_core_hours=sum(x['cpu_seconds'] for x in entries)/3600,
                max_child_hwm_bytes=max((x['child_hwm_bytes'] or 0 for x in entries),default=0),
                scope='Sum includes every successful stage supplied, including preparation, prediction, windows and analysis. Max individual process HWM is not simultaneous multi-node memory. Missing/failed stages must be reported separately.')

def main():
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('candidate');p.add_argument('output')
    p.add_argument('--baseline-resources');p.add_argument('--candidate-resources')
    p.add_argument('--cold-build-ledger');a=p.parse_args()
    aa=Path(a.baseline);bb=Path(a.candidate)
    report=physics(tomllib.loads(aa.read_text()),tomllib.loads(bb.read_text()))
    report['inputs']={str(x):hashlib.sha256(x.read_bytes()).hexdigest() for x in [aa,bb]}
    if a.baseline_resources: report['baseline_resources']=resources(a.baseline_resources)
    if a.candidate_resources: report['candidate_resources']=resources(a.candidate_resources)
    if a.cold_build_ledger:
        ledger=Path(a.cold_build_ledger)
        report['cold_build_ledger']=json.loads(ledger.read_text(encoding='utf-8'))
        report['inputs'][str(ledger)]=hashlib.sha256(ledger.read_bytes()).hexdigest()
        report['performance_scope']='Candidate stage resources measure target reuse. The attached cold ledger records additional construction; missing group costs or final CPU remain unavailable, never zero.'
    Path(a.output).write_text(json.dumps(report,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print(report['status'])
    raise SystemExit(0 if report['status'].startswith('PASS') else 1)
if __name__=='__main__':main()
