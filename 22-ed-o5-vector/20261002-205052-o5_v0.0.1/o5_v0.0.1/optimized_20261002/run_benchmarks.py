"""Serial fresh-process comparisons; only complete runs enter medians."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import os
import json
import subprocess
import statistics
import platform
from reduced_model import atomic_json


def main():
    root=Path(__file__).parent
    out=root/'results'/'benchmarks'
    out.mkdir(parents=True,exist_ok=True)
    # Identical target singlet L0, couplings, precisions and BLAS environment.
    cases=[(4,b,16,120,3) for b in ('parent','sparse','contraction','canonical')]
    cases += [(6,'sparse',16,120,3),(6,'contraction',16,30,1),
              (6,'batched',16,120,3),(6,'canonical',16,120,3),
              (6,'canonical',4,120,3)]
    records=[]
    env=dict(os.environ,PYTHONUTF8='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    for n,backend,cache,limit,repeats in cases:
        for trial in range(1,repeats+1):
            path=out/f'n{n}_{backend}_cache{cache}_trial{trial}.json'
            print('START',path.stem,flush=True)
            cmd=[sys.executable,str(root/'benchmark_worker.py'),'--n',str(n),
                 '--backend',backend,'--cache-mib',str(cache),'--seconds',str(limit),
                 '--representative','highest','--output',str(path)]
            completed=subprocess.run(cmd,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                                     text=True,encoding='utf-8',errors='replace',timeout=limit+60)
            (out/(path.stem+'.log')).write_text(completed.stdout,encoding='utf-8')
            if completed.returncode!=0:raise RuntimeError(completed.stdout)
            record=json.loads(path.read_text());record['trial']=trial
            records.append(record)
            print(completed.stdout.strip(),flush=True)
            atomic_json(out/'all_runs.json',dict(platform=platform.platform(),processor=platform.processor(),
                       protocol='serial fresh processes; same N,L,R,p,H; single-thread BLAS env; no profiler',runs=records))
    groups=[]
    for n,backend,cache,limit,repeats in cases:
        subset=[r for r in records if r['Norb']==n and r['backend']==backend and r['cache_mib']==cache]
        done=[r for r in subset if r['status']=='complete']
        group=dict(Norb=n,backend=backend,cache_mib=cache,trials=len(subset),complete=len(done))
        if done:
            group.update(median_seconds=statistics.median(r['total_seconds'] for r in done),
                         median_basis_seconds=statistics.median(r['stage_seconds']['basis'] for r in done),
                         median_operator_seconds=statistics.median(r['stage_seconds']['operator'] for r in done),
                         median_solve_seconds=statistics.median(r['stage_seconds']['solve'] for r in done),
                         min_seconds=min(r['total_seconds'] for r in done),max_seconds=max(r['total_seconds'] for r in done),
                         median_peak_rss_MiB=statistics.median(r['stage_memory']['final']['peak_rss_bytes']/2**20 for r in done),
                         max_peak_rss_MiB=max(r['stage_memory']['final']['peak_rss_bytes']/2**20 for r in done),
                         max_energy_error=max(r['max_energy_error'] for r in done))
        else:
            group.update(status='bounded_timeout',time_limit_seconds=limit,
                         observed_total_seconds=[r['total_seconds'] for r in subset],
                         peak_rss_MiB=[r['stage_memory']['final']['peak_rss_bytes']/2**20 for r in subset])
        groups.append(group)
    atomic_json(out/'summary.json',dict(groups=groups,notes=[
        'Only N4 runs the dense parent-space projection reference.',
        'N6 sparse and contraction backends already target the same 22-dimensional irreducible block.',
        'Timeouts are censored outcomes, not completed runtimes.',
        '1-trial cache alternatives are exploratory, not repeated estimates.']))
    print(json.dumps(groups,indent=2),flush=True)


if __name__=='__main__':main()
