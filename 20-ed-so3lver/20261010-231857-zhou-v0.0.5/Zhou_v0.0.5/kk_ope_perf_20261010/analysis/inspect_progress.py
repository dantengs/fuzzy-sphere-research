"""One-shot read-only summary of the bounded benchmark campaign."""
import json
from pathlib import Path
root=Path('/nfs/work/researcher/Zhou005_KKOPE_Perf_20261010')
for node,job in [('epyc',3260),('xeon',3261)]:
    out={'node':node,'job':job}
    telemetry=root/'telemetry'/f'{node}-{job}'/'latest.json'
    if telemetry.exists():
        d=json.loads(telemetry.read_text());out['monitor_status']=d.get('status');out['exit_code']=d.get('exit_code')
    for n in (8,10):
        base=root/'results'/node/f'N{n}'
        receipt=base/'ABBA.json'
        if receipt.exists():
            d=json.loads(receipt.read_text())
            out[f'N{n}']={'status':d['status'],'warm_compute_speedups':[d[k]['timings']['warm']['matched_core_total']['speedup'] for k in ('forward','reverse')],
                          'warm_with_GC_speedups':[d[k]['timings']['warm']['matched_core_plus_cleanup_GC']['speedup'] for k in ('forward','reverse')]}
        else:
            done=[p.parent.name for p in base.glob('*/result.toml')]
            logs=sorted(base.glob('*.log'),key=lambda p:p.stat().st_mtime)
            out[f'N{n}']={'finished_trials':done,'latest_log':logs[-1].name if logs else None,'last_line':logs[-1].read_text(errors='replace').splitlines()[-1:] if logs else []}
    p=root/'results'/node/'N10/thread_policies.json'
    out['finished_policy_trials']=[p.parent.name for p in (root/'results'/node/'N10').glob('policy_*/result.toml')]
    if p.exists():
        d=json.loads(p.read_text());out['policies']={'status':d['status'],'best':d['best_observed_policy']}
    print(json.dumps(out))
