"""Match the saved estimates to raw ED tables by N and exact coupling."""
from pathlib import Path
import csv, json, math, hashlib
from collections import Counter
root=Path(__file__).resolve().parent
def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
groups=rows(root/'groups.csv')
source=json.loads((root/'ed.json').read_bytes())['source']
refs={}
for info in source:
    p=Path(info['path'])
    assert hashlib.sha256(p.read_bytes()).hexdigest()==info['sha256']
    for idx,r in enumerate(rows(p),2):
        n,g=int(r['N']),float(r['g'])
        if r['status']!='ok' or n!=info['N'] or g not in (0.5,0.7,0.9,1.,1.1,1.2,1.5,3.): continue
        assert float.fromhex(r['g_hex'])==g
        if g==1:
            assert idx==info['row'] and all(r[k]==v for k,v in info['energies'].items())
        e0=float(r.get('E0',r.get('E_E0')))
        values={'energy':e0}
        if 'm2_component' in r:
            values['m2']=float(r['m2_component'])
            assert abs(values['m2']-4*math.pi*float(r['Gamma0_norm2']))<1e-12
        for k,col in [('phi_perp','E_phi'),('current_J','E_J'),('tensor_T','E_T'),
                      ('dphi','E_dphi'),('ddphi','E_ddphi'),('dJ','E_dJ'),('dT','E_dT')]:
            if col in r and math.isfinite(float(r[col])):
                values[k]=float(r[col])-e0
        for k,value in values.items():
            if not math.isfinite(value):continue
            ref=refs.setdefault((n,g,k),(value,str(p),idx))
            assert abs(ref[0]-value)<1e-10,(n,g,k,ref,value)
output=[]
for row in groups:
    n,g=int(row['N']),float(row['g'])
    for k in ('energy','m2','phi_perp','current_J','tensor_T','dphi','ddphi','dJ','dT'):
        for w in ([''] if k in ('energy','m2') else ['_a','_b']):
            ref,path,line=refs.get((n,g,k),(None,None,None))
            key=k+w
            y=float(row[key]) if row[key] else None
            se=float(row[key+'_se']) if y is not None else None
            z=(y-ref)/se if se and ref is not None else None
            status='OK' if z is not None else ('UNRESOLVED' if y is None else 'NO_REFERENCE')
            output.append(dict(group=row['group'],N=n,g=g,theta=row['theta'],dt=row['dt'],init=row['init'],
                     warmup=row['warmup'],quantity=k,window=w.lstrip('_'),estimate=y,se=se,ed=ref,z=z,
                     status=status,ed_source=path,ed_row=line))
with (root/'grid_ed.csv').open('w',encoding='utf-8-sig',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(output[0]))
    writer.writeheader()
    writer.writerows(output)
focus=[x for x in output if x['theta']=='23.04' and x['window']!='b']
print('deepest, scalars + window a',Counter(x['status'] for x in focus))
print('primary',Counter(x['status'] for x in focus if x['quantity'] in ('energy','m2','phi_perp','current_J','tensor_T')))
for x in sorted([x for x in focus if x['z']!=None],key=lambda x:-abs(x['z']))[:10]:
    print(x['group'],x['quantity'],*[round(x[k],5) for k in ('estimate','se','ed','z')])
