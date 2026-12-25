"""Deterministic, read-only accounting of Job3068 point and stage receipts."""
from __future__ import annotations
import csv,hashlib,json,tomllib,statistics
from collections import defaultdict
from pathlib import Path

HERE=Path(__file__).resolve().parent
STAGES=HERE.parent/'receipts'/'perf_stages.tsv'
POINTS=HERE/'job3068_points.json'
def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def aggregate(rows):
    fields=('eig_wall_seconds','H_callback_seconds','noncallback_seconds','H_callback_calls')
    d={k:sum(r[k] for r in rows) for k in fields}
    d.update(count=len(rows),H_callback_fraction=d['H_callback_seconds']/d['eig_wall_seconds'],
             mean_callback_ms=1000*d['H_callback_seconds']/d['H_callback_calls'])
    return d
def main():
    source=json.loads(POINTS.read_text(encoding='utf-8-sig'));rows=[]
    for entry in source['points']:
        raw=entry['toml'].encode();assert hashlib.sha256(raw).hexdigest()==entry['sha256']
        point=tomllib.loads(entry['toml'])
        for name,t in point['targets'].items():
            assert t['H_callback_calls']==t['numops']
            row=dict(path=entry['path'],point_sha256=entry['sha256'],g=point['g'],tag=point['tag'],
                solver=point['solver'],target=name,dimension=t['dimension'],workers=t['action_workers'],
                requested=t['requested'],returned=t['returned'],eig_wall_seconds=t['eigsolve_wall_seconds'],
                H_callback_seconds=t['H_callback_seconds'],H_callback_calls=t['H_callback_calls'],
                noncallback_seconds=t['eigsolve_noncallback_seconds'])
            assert abs(row['eig_wall_seconds']-row['H_callback_seconds']-row['noncallback_seconds'])<1e-9
            rows.append(row)
    stages=list(csv.DictReader(STAGES.open(encoding='utf-8-sig'),delimiter='\t'))
    eig=[r for r in stages if r['label'].startswith('eig_')]
    pair=[r for r in stages if r['label'].startswith('pair_')]
    def summed(rs):
        d={k:sum(float(r[k]) for r in rs) for k in ('wall_seconds','process_cpu_seconds','gc_seconds','allocated_bytes')}
        d.update(count=len(rs),busy_cores=d['process_cpu_seconds']/d['wall_seconds'],allocated_GiB=d['allocated_bytes']/2**30,
                 gc_fraction=d['gc_seconds']/d['wall_seconds'])
        return d
    result=dict(inputs={'points':digest(POINTS),'stages':digest(STAGES)},remote_root=source['root'],
        all_eigensolvers=aggregate(rows),by_target={},by_solver={},eig_stage=summed(eig),pair_stage=summed(pair),
        rows=rows,cautions=[
          'H_callback includes output allocation, schedule setup, scratch, contractions, task scheduling, BLAS policy changes and GC encountered inside callbacks.',
          'Noncallback includes orthogonalization/restart/Ritz/output handling, compilation, stage bookkeeping and GC; it is not a direct pure-orthogonalization timer.',
          'GC overlaps callback/noncallback wall; do not add it again. Cumulative allocations are not peak live memory.',
          'Point eig wall and perf stage wall have different timing boundaries; retain both rather than silently replacing.',
          'prepare_all is inclusive of pair/space/composite children; never sum them as disjoint time.'])
    for field in ('target','solver'):
        groups=defaultdict(list)
        for row in rows:groups[row[field]].append(row)
        result['by_'+field]={k:aggregate(v) for k,v in sorted(groups.items())}
    result['point_minus_stage_eig_seconds']=result['all_eigensolvers']['eig_wall_seconds']-result['eig_stage']['wall_seconds']
    proxy={}
    for name in sorted(result['by_target']):
        rr=[r for r in rows if r['target']==name]
        assert all(r['returned']==8 for r in rr)
        vv=[s for s in stages if s['label'].startswith('validate_H_') and '_'+name+'_' in s['label']]
        # Each validation norm(H*v-E*v) adds two D-vectors beyond H's result.
        # This is an explicit allocation proxy, not a measured eig callback timer.
        per=[float(s['allocated_bytes'])/8 for s in vv]
        extra=16*rr[0]['dimension'];calls=sum(r['H_callback_calls'] for r in rr)
        proxy[name]=dict(validation_allocated_bytes_per_state_mean=statistics.mean(per),
            validation_allocated_bytes_per_state_range=[min(per),max(per)],
            assumed_validation_only_vector_bytes=extra,
            estimated_callback_bytes_per_call=statistics.mean(per)-extra,
            estimated_eig_callback_GiB=(statistics.mean(per)-extra)*calls/2**30)
    proxy_total=sum(p['estimated_eig_callback_GiB'] for p in proxy.values())
    result['allocation_proxy']=dict(by_target=proxy,estimated_H_callback_GiB=proxy_total,
        estimated_H_fraction_of_eig_allocations=proxy_total/result['eig_stage']['allocated_GiB'],
        warning='Inference from repeated validation stages; includes unremoved container/JIT overhead and action scheduling variability; not direct per-callback allocation measurement.')
    result['fresh_H_output_lower_bound_GiB']=sum(8*r['dimension']*r['H_callback_calls'] for r in rows)/2**30
    profile=HERE/'profile_n8_results.toml'
    if profile.exists():
        d=tomllib.loads(profile.read_text());ap=d['action_profile']
        sample_bytes=sum(r['sampled_bytes'] for r in ap)
        hot=sum(r['sampled_bytes'] for r in ap if any(f'comp_operator.jl:{i}' in r['frame'] for i in (247,248)))
        assert len(ap)<40 # profile output cap: action sample is complete, eig top40 is truncated
        result['local_N8_profile']=dict(receipt_sha256=digest(profile),dimension=d['dimension'],threads=d['threads'],
            H_callback_allocation_fraction=d['H_callback_allocated_bytes']/d['eigsolve']['allocated_bytes'],
            H_callback_wall_fraction=d['H_callback_wall_seconds']/d['eigsolve']['wall_seconds'],
            action_sample_bytes=sample_bytes,inner_loop_sample_bytes=hot,inner_loop_sample_fraction=hot/sample_bytes,
            warning='Single frozen ground block, local four-thread Windows probe; statistical allocation-site attribution, not a N10 CPU speedup measurement.')
    (HERE/'allocation_accounting.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    with (HERE/'point_accounting.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    print(json.dumps({k:result[k] for k in ('all_eigensolvers','by_target','by_solver','eig_stage','point_minus_stage_eig_seconds')},indent=2))
if __name__=='__main__':main()
