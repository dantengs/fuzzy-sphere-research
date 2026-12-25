"""Compare independently computed estimates to previous pilot reports, then ED."""
import csv, json, math, hashlib, pathlib
here=pathlib.Path(__file__).parent
old=pathlib.Path(r'E:\AntigravityFiles\DQCP_PQMC\campaigns')
with (here/'groups.csv').open(encoding='utf-8-sig') as f:
    rows=list(csv.DictReader(f))
snap=json.loads((here/'snapshot.json').read_bytes())['groups']
lookup={v['cfg']['task_id']:k for k,v in snap.items()}
indexed={r['group']:r for r in rows}
report=old/'production_scan_20261212'/'analysis_reports'
paths=list(report.glob('n8*8groups*.json'))+list((old/'thermal_control_20261212').glob('*_comparison.json'))
audit=[]
for p in paths:
    raw=p.read_bytes()
    report=json.loads(raw)
    diffs=[]
    missing=0
    for v in report['groups'].values():
        name=lookup[v['config']['task_id']]
        row=indexed[name]
        for k in ('energy','m2'):
            x=v['scalar_blocks']['all'][k]
            diffs.extend([abs(x['real']-float(row[k])),abs(x['se']-float(row[k+'_se']))])
        for k in ('phi_perp','current_J','tensor_T','dphi','ddphi','dJ','dT'):
            for t,key in [('0.48:0.8','_a'),('0.6:1','_b')]:
                x=v['curves']['all'][k]['windows'][t]
                if x['gap'] is None:
                    assert row[k+key]==''
                    missing+=1
                else:
                    diffs.extend([abs(x['gap']-float(row[k+key])),abs(x['se']-float(row[k+key+'_se']))])
    audit.append(dict(path=str(p),sha256=hashlib.sha256(raw).hexdigest(),checked=len(diffs),unresolved=missing,max_abs=max(diffs)))
print('previous files',len(audit),'numeric checks',sum(x['checked'] for x in audit),'max abs',max(x['max_abs'] for x in audit))
(here/'prior_check.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
ed=json.loads((here/'ed.json').read_bytes())
outputs=[]
for r in rows:
    if r['g']!='1.0' or r['theta']!='23.04' or r['warmup']!='1600': continue
    for k in ['energy','m2','phi_perp','current_J','tensor_T','dphi','ddphi','dJ','dT']:
        key=k if k in ('energy','m2') else k+'_a'
        ref=ed['values'][r['N']][k]
        x=float(r[key]) if r[key] else None
        se=float(r[key+'_se']) if x is not None else None
        outputs.append(dict(N=r['N'],init=r['init'],quantity=k,measured=x,SE=se,ED_reference=ref,z=(x-ref)/se if se else None))
with (here/'ed_comparison.csv').open('w',encoding='utf-8-sig',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(outputs[0]))
    writer.writeheader()
    writer.writerows(outputs)
print([(r['N'],r['init'],r['quantity'],round(r['z'],2) if r['z'] else None) for r in outputs if r['quantity'] in ('energy','m2','phi_perp','current_J','tensor_T')])
