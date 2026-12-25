"""Summarize existing isolated-process benchmark receipts without rerunning."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import json
from statistics import median
from collections import defaultdict
from reduced_model import atomic_json


def main():
    folder=Path(__file__).parent/'results/benchmarks'
    records=[];groups=defaultdict(list)
    for path in sorted(folder.glob('n*_trial*.json')):
        r=json.loads(path.read_text())
        # Clarify a descriptive field from early receipts; measured values stay fixed.
        b=r.get('basis',{})
        if 'persistent_selected_arrays_bytes' in b:
            b['counted_basis_arrays_payload_bytes']=b.pop('persistent_selected_arrays_bytes')
            b['counted_arrays_scope']='L2,C2,embedding; not a live-memory or RSS measurement'
            atomic_json(path,r)
        r['trial']=int(path.stem.rsplit('trial',1)[1])
        r['receipt']=path.name
        records.append(r);groups[r['Norb'],r['backend'],r['cache_mib']].append(r)
    result=[]
    for (n,backend,cache),runs in sorted(groups.items()):
        done=[r for r in runs if r['status']=='complete']
        row=dict(Norb=n,backend=backend,cache_mib=cache,trials=len(runs),complete=len(done))
        if done:
            row.update(median_seconds=median(r['total_seconds'] for r in done),
                       min_seconds=min(r['total_seconds'] for r in done),max_seconds=max(r['total_seconds'] for r in done),
                       stage_medians={k:median(r['stage_seconds'][k] for r in done) for k in ('basis','operator','solve')},
                       median_peak_rss_MiB=median(r['stage_memory']['final']['peak_rss_bytes']/2**20 for r in done),
                       peak_rss_range_MiB=[min(r['stage_memory']['final']['peak_rss_bytes']/2**20 for r in done),
                                           max(r['stage_memory']['final']['peak_rss_bytes']/2**20 for r in done)],
                       max_energy_error=max(r['max_energy_error'] for r in done))
        else:
            row.update(status='bounded_timeout',operator_limit_seconds=runs[0]['seconds_limit'],
                       observed_total_seconds=[r['total_seconds'] for r in runs],
                       peak_rss_MiB=[r['stage_memory']['final']['peak_rss_bytes']/2**20 for r in runs])
        result.append(row)
    atomic_json(folder/'final_summary.json',dict(protocol='same model/target, serial fresh processes, one-thread BLAS env',
               groups=result,notes=['Censored runs never enter completed-runtime medians.',
                'N4 parent route includes parent-basis generation and L2/C2 projections.',
                'All N6 compared routes solve the same already-reduced 22-dimensional target.',
                'Single-trial cache variation is exploratory.']))
    atomic_json(folder/'all_runs_final.json',dict(runs=records))
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
