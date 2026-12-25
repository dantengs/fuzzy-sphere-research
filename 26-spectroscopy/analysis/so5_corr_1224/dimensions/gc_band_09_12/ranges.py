"""Finite ED data ranges and conditional fits around candidate critical couplings.
No new spectra. Refits use ../global_gc/gcfit.py as-is.
"""
from pathlib import Path
import sys,hashlib,json,csv
import numpy as np
D=Path(__file__).resolve().parent
G=D.parent/'global_gc'
sys.path.insert(0,str(G))
from gcfit import fit,table,raw
def save(name,records):
    with (D/(name+'.csv')).open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in records for k in r)))
        w.writeheader();w.writerows(records)
def h(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def records(path):
    return {(int(r['N']),float(r['g'])):r for r in table(path) if .9<=float(r['g'])<=1.2}
def summarize(rows,keys):
    s={}
    for col in keys:
        v=[r[col] for r in rows if col in r and r[col]!='']
        if v:s[col+'_min']=min(v);s[col+'_max']=max(v)
    return s
def main():
    rawdir=raw.parents[3]/'fuzzy sphere计算事务/stfig5_results_20261026'
    hist=rawdir/'stfig5_wide.csv'
    old=D.parent/'ising_transfer/paths.csv'
    refs=json.loads((G/'sources.json').read_text('utf8'))
    for f,hash0 in refs.items():assert h(Path(f))==hash0
    for path in (G/'gcfit.py',G/'profile.csv',old):refs[str(path)]=h(path)
    (D/'sources.json').write_text(json.dumps(refs,ensure_ascii=False,indent=2),encoding='utf8')
    a,b=records(raw),records(hist)
    ns=range(5,13);gs=[.9,1.,1.1,1.2]
    assert a.keys()==b.keys()=={(n,g) for n in ns for g in gs}
    rows=[];checks=[];ranges=[]
    ops=['s','phi','t']
    for (n,g),r in sorted(a.items()):
        z=b[n,g]
        e0=float(z['E_E0'])
        e=np.array([float(z['E_'+k]) for k in ['S','phi','T']])-e0
        unitJ=(float(z['E_J'])-e0)/2
        unitP=float(z['E_dphi'])-float(z['E_phi'])
        direct=e/unitJ
        Y0=np.array([float(r[k]) for k in ['S','phi','t']])
        V=float(r['dphi'])-Y0[1]
        checks.extend(abs(direct-Y0))
        checks.extend(abs(e/unitP-Y0/V))
        out=dict(N=n,g=g,Pphi_gap_J=V,t_over_phi=e[2]/e[1],s_over_phi=e[0]/e[1],
                 energy0=e0,energyJ=z['E_J'],energys=z['E_S'],energyphi=z['E_phi'],energyt=z['E_T'],energyPphi=z['E_dphi'])
        for j,k in enumerate(ops):
            out[k+'_J']=direct[j]
            out[k+'_Pphi']=e[j]/unitP
        if r['dt_gap']:
            out['Pt_gap_J']=float(r['dt_gap'])
            alias='g09' if g==.9 else 'g10'
            q,=[p for p in table(old) if int(p['N'])==n and p['path']==alias]
            for j,k in enumerate(ops):
                out[k+'_W']=direct[j]*2/(V+out['Pt_gap_J'])
                checks.append(abs(out[k+'_W']-float(q[k])))
        assert ('Pt_gap_J' in out)==(g<=1.)
        rows.append(out)
    assert max(checks)<1e-10
    save('observations',rows)
    cols=[k+'_'+unit for unit in ('J','Pphi') for k in ops]
    for k in cols:
        vals=np.array([r[k] for r in rows]).reshape(8,4)
        assert np.all(np.diff(vals,axis=1)>0)
        assert np.all(np.diff(vals,axis=0)<0)
    for lo,hi in [(5,12),(7,12),(10,12),(11,12)]+[(n,n) for n in ns]:
        for g in [None]+gs:
            sub=[r for r in rows if lo<=r['N']<=hi and (g is None or r['g']==g)]
            ranges.append(dict(lo=lo,hi=hi,g='all' if g is None else g,npts=len(sub),
                    **summarize(sub,cols+['t_over_phi','s_over_phi'])))
    save('ranges',ranges)
    existing={r['label']:r for r in table(G/'profile.csv')}
    prof=[];att=[];lim=[];overlap=[]
    for area,low,high,order in [('global',.6,1.4,3),('local',.9,1.2,2)]:
        for group in ('all','stat'):
            for tag,p in [('p1',1.),('free',None)]:
                rec=[]
                for i in range(90,121):
                    u=i/100
                    label=f'{area}_{group}_{tag}_{u:.2f}'
                    m,tries,meta=fit(label,group=group,lo=7,hi=12,a=low,b=high,order=order,p=p,gc=u)
                    key=f'profile_{group}_{tag}_N12_{u:.2f}'
                    if area=='global' and key in existing:
                        for k in ['ds','p','phi','t','train']:
                            if m[k]!='':overlap.append(abs(float(existing[key][k])-m[k]))
                    rec.append(dict(window=area,model=tag,**m))
                    att.extend(tries)
                keys=['ds','phi','t','p','train']
                lim.append(dict(window=area,group=group,model=tag,n=len(rec),boundary=sum(bool(r['bound']) for r in rec),**summarize(rec,keys)))
                prof.extend(rec)
    save('conditional',prof);save('sensitivity',lim);save('attempts',att)
    assert max(overlap)<1e-6
    result=dict(ED_rows=len(rows),energy_and_W_max_error=float(max(checks)),recomputed_profile_max_error=float(max(overlap)),
       matches=len(overlap),conditional_rows=len(prof),attempts=len(att),failures=sum(not r['ok'] for r in att),
       W_coverage=sum('Pt_gap_J' in r for r in rows),monotonicity_both_units=True)
    (D/'checks.json').write_text(json.dumps(result,indent=2),encoding='utf8')
    for r in lim:print(*[round(float(v),5) if isinstance(v,float) else v for v in r.values()])
    print(result)
if __name__=='__main__':main()

