import json,tomllib
from pathlib import Path
root=Path('/nfs/work/researcher/Zhou005_KKOPE_Perf_20261010/results')
for node in ('epyc','xeon'):
    for trial in ('A1','B1'):
        path=root/node/'N10'/trial/'result.toml'
        if not path.exists():continue
        d=tomllib.loads(path.read_text());ps=[p for p in d['phases'] if p['label'].startswith('warm_')]
        cats={k:sum(p['wall_seconds'] for p in ps if k in p['label'] and 'validation' not in p['label'] and 'cross_random' not in p['label'])
              for k in ('terms_generation','BuildSegOperators','BuildCompOperator','action','projection','Gramdot','_GC')}
        print(json.dumps({'node':node,'trial':trial,'warm_stage_seconds':cats,'HWM_GiB':max(p['hwm_after_kib'] for p in d['phases'])/1024**2}))
