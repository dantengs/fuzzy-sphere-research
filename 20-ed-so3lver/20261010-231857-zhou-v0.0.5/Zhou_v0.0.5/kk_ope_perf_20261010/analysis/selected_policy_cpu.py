import json,tomllib
from pathlib import Path
root=Path(__file__).resolve().parents[1]
base=root/'receipts/cluster/results'
categories=('terms_generation','BuildSegOperators','BuildCompOperator','action','projection','Gramdot')
rows=[]
for node,tags in [('epyc',['A1','A2','B1','B2','policy_8_16','policy_8_32']),('xeon',['A1','A2','B1','B2','policy_4_32','policy_8_16'])]:
    for tag in tags:
        phases=tomllib.loads((base/node/'N10'/tag/'result.toml').read_text())['phases']
        selected=[p for p in phases if p['label'].startswith('warm_') and
                  ((any(c in p['label'] for c in categories) and 'cross_random' not in p['label'] and 'validation' not in p['label']) or p['label'].endswith('_GC'))]
        wall=sum(p['wall_seconds'] for p in selected);cpu=sum(p['cpu_seconds'] for p in selected)
        rows.append(dict(node=node,trial=tag,wall_seconds=wall,cpu_seconds=cpu,average_busy_cores=cpu/wall))
result=dict(scope='N10 warm matched core plus explicit cleanup GC, not whole process',rows=rows)
(root/'analysis/cluster_summary/selected_policy_cpu.json').write_text(json.dumps(result,indent=2)+'\n')
for r in rows:print(r['node'],r['trial'],f"wall={r['wall_seconds']:.3f} CPU={r['cpu_seconds']:.3f} busy={r['average_busy_cores']:.3f}")
