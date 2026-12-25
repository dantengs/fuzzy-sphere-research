"""Full-array local gate for the isolated comp-only allocation candidate."""
import hashlib,json,statistics,tomllib
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    dirs=[HERE/'baseline_n8_shared',HERE/'candidate_n8_shared']
    docs=[tomllib.loads((d/'profile_n8_results.toml').read_text(encoding='utf-8')) for d in dirs]
    a,b=docs;assert a['N']==b['N']==8 and a['dimension']==b['dimension']
    assert a['segment_sha256']==b['segment_sha256']
    assert a['output_freshness_and_previous_result_preserved'] and b['output_freshness_and_previous_result_preserved']
    n=a['dimension'];images=[]
    for seed in (20261005,20261006):
        xs=[np.fromfile(d/f'x_{seed}.f64',dtype='<f8') for d in dirs]
        assert np.array_equal(*xs) and xs[0].size==n
        for label in ('Hx','Cx'):
            vs=[np.fromfile(d/f'{label}_{seed}.f64',dtype='<f8') for d in dirs]
            assert all(v.size==n and np.isfinite(v).all() for v in vs)
            err=float(np.linalg.norm(vs[0]-vs[1]));scale=max(1.,float(np.linalg.norm(vs[0])))
            assert err<=1e-12*scale
            images.append(dict(seed=seed,operator=label,absolute_error=err,scaled_error=err/scale,
                baseline_sha256=sha(dirs[0]/f'{label}_{seed}.f64'),candidate_sha256=sha(dirs[1]/f'{label}_{seed}.f64')))
    spectra=[]
    for solver in ('locked','ordinary'):
        es=[np.array(d[solver+'_energies']) for d in docs];assert np.all(np.diff(es[0])>=0) and np.all(np.diff(es[1])>=0)
        k=min(map(len,es));err=float(np.max(abs(es[0][:k]-es[1][:k])));assert err<=1e-7
        vs=[np.fromfile(d/(solver+'_vectors.f64'),dtype='<f8').reshape((n,len(e)),order='F') for d,e in zip(dirs,es)]
        ceiling=min(e[-1] for e in es)-1e-6;ids=[np.flatnonzero(e<ceiling) for e in es]
        assert len(ids[0])==len(ids[1])>0
        s=np.linalg.svd(vs[0][:,ids[0]].T@vs[1][:,ids[1]],compute_uv=False)
        overlap_error=float(np.max(abs(s-1)));assert overlap_error<1e-7
        spectra.append(dict(solver=solver,energy_error=err,common_closed_states=len(ids[0]),singular_overlap_error=overlap_error))
    timings=[]
    for name,d in zip(('baseline','candidate'),docs):
        timings.append(dict(variant=name,median_H_action_bytes=statistics.median(x['allocated_bytes'] for x in d['actions']),
            median_H_action_wall_seconds=statistics.median(x['wall_seconds'] for x in d['actions']),
            median_nonGC_H_action_wall_seconds=statistics.median(x['wall_seconds'] for x in d['actions'] if x['gc_seconds']==0),
            eig_allocated_bytes=d['eigsolve']['allocated_bytes'],eig_wall_seconds=d['eigsolve']['wall_seconds'],
            eig_gc_seconds=d['eigsolve']['gc_seconds'],H_callback_bytes=d['H_callback_allocated_bytes'],H_calls=d['H_callback_calls']))
    x,y=timings
    result=dict(status='local_N8_ground_comp_only_gate_passed',images=images,spectra=spectra,timings=timings,
        action_allocation_reduction_fraction=1-y['median_H_action_bytes']/x['median_H_action_bytes'],
        action_median_wall_speedup=x['median_H_action_wall_seconds']/y['median_H_action_wall_seconds'],
        eig_allocation_reduction_fraction=1-y['eig_allocated_bytes']/x['eig_allocated_bytes'],
        eig_wall_speedup_single_pair=x['eig_wall_seconds']/y['eig_wall_seconds'],
        receipts={str(d.name):sha(d/'profile_n8_results.toml') for d in dirs},
        limitations=['One ground block only, N8 Windows four-thread local runs; not whole N8/N10 production acceptance.',
            '21 warmed H actions each but only one timed eigsolve per variant; timings are not order-balanced or universal speedup claims.',
            'Candidate preserves original seg_operator and changes only comp_operator; it is separate from segment-tiling candidate.'])
    (HERE/'candidate_n8_gate.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
