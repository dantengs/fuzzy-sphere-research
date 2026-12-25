"""Local consistency and synthetic checks. No network, no raw export."""
import csv,json,hashlib
from pathlib import Path
import numpy as np
from compare_estimators import fit_two,heldout

base=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_bytes())
def lines(p):return [json.loads(x) for x in p.read_text(encoding='utf-8-sig').splitlines()]
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
# Deterministic, two-state test for the offline fitting code, not a physics sample.
t=np.arange(26)*.04
x=np.linspace(.8,1.2,16)[:,None]*(np.exp(-1.4*t)+.1*np.exp(-4.1*t))
stats,v=fit_two(t,x,np.arange(1,19))
q=heldout(t,x,np.arange(7,19))
assert np.max(abs(v-1.4))<1e-8 and abs(q['projected']['value']-1.4)<1e-9
slopes={s['arm']:s for s in lines(base/'../n12_bias_check/slopes.jsonl')}
rows=lines(base/'comparison.jsonl')
assert len(set((row['arm'],row['ch']) for row in rows))==len(rows)==12
csvrows=[]
for r in rows:
    d=slopes[r['arm']]
    assert r['manifest_sha256']==d['manifest_sha256']==digest(base/('../source/stage1_N12_g1.0_'+r['arm']+'.json'))
    for k in ['old','late','half_shift']:
        assert np.allclose([r[k]['value'],r[k]['se']],[d[k][s][d['names'].index(r['ch'])] for s in ('mean','se')],atol=1e-10,rtol=0)
    rec={k:r[k] for k in ('arm','ch','n')}
    for kind in ('old','late','two','two_trim','two_extend'):
        obj=r[kind]
        for key in ('value','se'):
            rec[kind+'_'+key]=obj.get('E',obj).get(key)
        if 'two' in kind:
            rec[kind+'_invalid']=obj['invalid_or_boundary']
            rec[kind+'_gap']=obj.get('gap',{}).get('value')
            rec[kind+'_gap_se']=obj.get('gap',{}).get('se')
    h=r['shift_gevp']
    rec.update(shift_status=h['status'],shift=h.get('projected',{}).get('value'),shift_se=h.get('projected',{}).get('se'))
    csvrows.append(rec)
with (base/'comparison.csv').open('w',encoding='utf-8-sig',newline='') as fp:
    w=csv.DictWriter(fp,fieldnames=list(csvrows[0]));w.writeheader();w.writerows(csvrows)
print('baseline and synthetic checks passed')
e=read(base/'krylov_demo.json')
for k,r in e['channels'].items():
    print(k, 'bias ratio',r['original_bias']/r['krylov_bias'])
    assert r['symmetry_residual']<1e-8 and abs((r['krylov']-r['target_gap'])-r['krylov_bias'])<1e-10
# Reference data below are only used to estimate signal cost, never for fitting.
ed=read(base/'../ed.json')['values']['12']
path=Path('E:/CodeXFiles/fuzzy sphere计算事务/stfig5_results_20261026/T05b/idcheck/idc_rows.csv')
with path.open(encoding='utf-8-sig') as fp:
    for r in csv.DictReader(fp):
        if int(r['N'])==12 and r['op'] in ('T','dT','dJ') and float(r['g'])==1:
            energy=ed[{'T':'tensor_T'}.get(r['op'],r['op'])]
            delta=float(r['gap_above_E'])
            print(r['op'],delta,energy,'factors',np.exp(-.4*delta),np.exp(-.4*energy))

