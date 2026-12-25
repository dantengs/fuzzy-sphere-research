"""Synthetic, reference-free disk accounting and raw subtraction microbenchmark.

Does not run sampling, read campaign observations, load native libraries or submit jobs.
Reported timings exclude JSON file I/O, GEVP fitting and full report generation.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
from time import perf_counter
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
from cluster import delta_s_chain_data as raw
from cluster.delta_s_design import build_tasks, FOCUS9
from so5_sphere_qmc.correlators import build_time_pairs
from so5_sphere_qmc.resources import process_memory_info


def synthetic_pack(task, stage):
    cfg = task['cfg']
    n, theta, length = cfg['n'], cfg['theta'], cfg['slices']
    dt = theta/length
    pairs, mapping = build_time_pairs(length, cfg['correlator_tau_steps'],
        n_anchors=cfg['n_anchors'], min_buffer=cfg['min_buffer'],
        anchor_grid_step=cfg['anchor_grid_step'])
    times = sorted({t for pair in pairs for t in pair})
    lags = cfg['correlator_tau_steps']
    corr = dict(n=n, theta=float(length*dt), slices=length, dt=dt,
        n_anchors=cfg['n_anchors'], min_buffer=cfg['min_buffer'],
        anchor_grid_step=cfg['anchor_grid_step'],
        taus=[float(d*dt) for d in lags], tau_steps=lags, unique_times=times,
        step_map={str(k):list(v) for k,v in mapping.items()}, singlet_labels=['V0','V2','V4'],
        count=stage, keys_2pt=sorted(FOCUS9), keys_1pt=['phi_para','singlet_S'],
        keys_1pt_by_time=['phi_para','singlet_S'])
    chunks = []
    workers, chains = min(cfg['workers'],cfg['chains']), cfg['chains']
    for cid in range(workers):
        nc = chains//workers+int(cid < chains%workers)
        rng = np.random.default_rng(cid+701)
        arrays = {'acc_corr_w_sum':np.full(nc,float(stage)),
                  'acc_corr_w_exp':np.zeros(nc,dtype=np.int64)}
        for key in corr['keys_2pt']:
            shape = (nc,len(lags)) + ((3,3) if key=='singlet_S' else ())
            arrays['c2_'+key] = rng.normal(size=shape)*stage
        for prefix,count in [('c1t2_',len(lags)),('c1t1_',len(lags)),('c1bt_',len(times))]:
            for key in corr['keys_1pt']:
                shape=(nc,count)+((3,) if key=='singlet_S' else ())
                arrays[prefix+key]=rng.normal(size=shape)*stage
        meta=dict(chunk_id=cid,seed_entropy=cid+701,chains=nc,done_sweeps=stage,
            measure_every=1,n=n,g=cfg['g'],theta=theta,slices=length,
            n_anchors=cfg['n_anchors'],min_buffer=cfg['min_buffer'],
            anchor_grid_step=cfg['anchor_grid_step'],correlator_tau_steps=lags)
        chunks.append({'meta':meta,'corr_meta':corr,
            'arrays':{k:raw._encode(v,k=='acc_corr_w_exp') for k,v in arrays.items()}})
    pack={'format':raw.FORMAT,'chunks':chunks,'exactness':'synthetic recorded binary64 benchmark'}
    pack['sha256']=raw._digest(pack)
    return pack


def disk_accounting(tasks):
    fields=sum(256*t['cfg']['slices']*t['geometry']['n_fields']*8 for t in tasks)
    corr=sum(256*(len(t['cfg']['correlator_tau_steps'])*25+
                       4*t['geometry']['endpoint_count'])*8 for t in tasks)
    hist=len(tasks)*256*2400*3*8  # No compression/rebin saving assumed.
    # 1 MiB per chain for moments, UTF-32 exact-integer strings, ZIP headers,
    # JSON metadata and RNG state. Explicit reserve, not a universal bound on
    # arbitrary exponent widths; pathological exponent ranges need inspection.
    auxiliary=len(tasks)*256*1024**2
    # Compressed binary payload can be slightly larger than input and base64
    # multiplies by4/3. Add 2 MiB per-chain/stage for exact strings, summary and
    # repeated chunk metadata (far larger than representative smoke records).
    cumulative=3*(corr*1.01*4/3 + len(tasks)*256*2*1024**2)
    steady=fields+corr+hist+auxiliary+cumulative
    return dict(field_bytes_exact=fields,correlator_bytes_exact=corr,
        history_unrebinned_bound_bytes=hist,checkpoint_auxiliary_reserve_bytes=auxiliary,
        three_cumulative_json_reserve_bytes=cumulative,
        steady_reservation_bytes=steady,
        all_tasks_simultaneous_atomic_replace_reservation_bytes=2*steady,
        assumptions='No compression savings; auxiliary/string reserves are engineering allowances, not arbitrary-exponent mathematical bounds. Does not include logs, manual backups or orphan temporary files.')


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--limit',type=int,default=70)
    args=parser.parse_args(argv)
    tasks=build_tasks()
    records=[]
    for task in tasks[:args.limit]:
        started=perf_counter()
        early,late=synthetic_pack(task,800),synthetic_pack(task,2400)
        preparation=perf_counter()-started
        started=perf_counter()
        result=raw.subtract_cumulative(late,early)
        elapsed=perf_counter()-started
        records.append(dict(task_id=task['task_id'],n=task['n'],g=task['g'],
            pack_prepare_seconds=preparation,subtract_seconds=elapsed,
            serialized_cumulative_bytes=len(json.dumps(late,separators=(',',':'))),
            normalized_array_bytes=sum(a.nbytes for group in ('means_2pt','means_1pt_t2','means_1pt_t1','means_1pt_by_time') for a in result[group].values()),
            process_memory=process_memory_info()))
        print(task['task_id'],round(elapsed,3),flush=True)
        del early,late,result
    report=dict(schema=1,synthetic_only=True,ed_used=False,disk=disk_accounting(tasks),
        benchmark=records,measured_subtraction_total_seconds=sum(r['subtract_seconds'] for r in records),
        limitations=['One subtraction per task,256chains,focus9shapes,actualworkerchunklayout.',
            'Current analyzer repeats3 full validations and5 windows; factor8 projection is not a measured end-to-end time.',
            'Synthetic moderate exponents; extreme exponent spreads and filesystem latency can cost more.',
            'No cluster hardware, remote outputs or native sampling were accessed.'])
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n',encoding='utf-8')


if __name__=='__main__':
    main()
