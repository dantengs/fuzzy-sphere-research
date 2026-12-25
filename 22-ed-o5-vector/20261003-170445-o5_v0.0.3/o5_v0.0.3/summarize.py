"""Summarize only measured stages; never turn partial checkpoints into success."""
from pathlib import Path
import hashlib,json,tomllib
ROOT=Path(__file__).resolve().parent
rows=[]
for n,mode in ((6,'spectrum'),(8,'spectrum'),(9,'operator'),(10,'operator')):
    path=ROOT/'results'/f'n{n}_{mode}.toml'
    supervision=path.with_suffix('.supervisor.json')
    if not path.exists() or not supervision.exists():continue
    result=tomllib.loads(path.read_text(encoding='utf8'))
    monitor=json.loads(supervision.read_text(encoding='utf8'))
    complete=monitor['status']=='complete' and result['status']=='complete'
    samples=monitor.get('samples',[])
    row=dict(Norb=n,mode=mode,status='complete' if complete else monitor['status'],
        completed_stages={k:v['seconds'] for k,v in result['stages'].items()},
        active_or_last_stage=result['active_stage'],dimension=result.get('dimension'),
        segment_max_parent_dims=result.get('segment_max_parent_dims'),
        process_wall_seconds=monitor['elapsed_seconds'] if monitor['status']!='running' else None,
        peak_rss_gib=max(result['latest_memory']['peak_rss_bytes'],max((s['peak_rss_bytes'] for s in samples),default=0))/2**30,
        sampled_peak_private_gib=max((s['private_bytes'] for s in samples),default=0)/2**30,
        sampled_peak_pagefile_gib=max((s['peak_pagefile_bytes']/2**30 for s in samples if 'peak_pagefile_bytes' in s),default=None),
        worker_receipt_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        supervisor_receipt_sha256=hashlib.sha256(supervision.read_bytes()).hexdigest())
    if complete:
        row.update(elapsed_seconds_after_imports=result['elapsed_seconds_after_imports'],
                   matvec_seconds=result.get('matvec_seconds'),operator_memory=result.get('operator_memory'))
    if 'solver_runs' in result:
        row['solver_runs']={k:dict(solver_seconds=v['solver_seconds'],numops=v['numops'],
            energies_first12=v['energies'][:12],max_frozen_residual=max(v['frozen_residuals_first12']),
            orthogonality_error=v['orthogonality_error']) for k,v in result['solver_runs'].items()}
        row['lowest12_stability_error']=result.get('lowest12_stability_error')
    rows.append(row)
(ROOT/'results/summary.json').write_text(json.dumps(rows,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
print(json.dumps([{k:r.get(k) for k in ('Norb','status','dimension','process_wall_seconds','peak_rss_gib','matvec_seconds')} for r in rows],indent=2))
