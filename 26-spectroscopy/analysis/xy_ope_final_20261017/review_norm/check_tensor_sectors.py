import csv,json,tomllib
from pathlib import Path
from collections import defaultdict
import numpy as np
HERE=Path(__file__).resolve().parent
CG=json.loads((HERE/'cg_factors.json').read_text())
REP={0:'1',2:'5',3:'10',5:'14',6:'35',8:'35p',9:'30',10:'81',14:'55'}
out=[]
for f in sorted((HERE.parent/'inputs').glob('N*/xy_blocks_raw.csv')):
    groups=defaultdict(list)
    for r in csv.DictReader(f.open(encoding='utf-8-sig')):
        l=int(r['rank'])
        if r['insertion']!='tensorG' or l%2==0:continue
        if max(float(r['X_sigmaE']),float(r['Z_sigmaE']))>1e-6:continue
        x=REP.get(round(float(r['X_C2'])));z=REP.get(round(float(r['Z_C2'])))
        if not x or not z:continue
        ent=CG['factors']['|'.join([x,'14',z,r['sector']])]
        if ent['status']!='supported':continue
        cg=ent['factor'];a=float(r['me_1']);b=float(r['me_2'])
        key=(x,z,l,round(float(r['X_Delta']),5),round(float(r['Z_Delta']),5))
        groups[key].append({'sector':r['sector'],'plus':abs(a+b)/cg,'minus':abs(a-b)/cg})
    for key,rows in groups.items():
        if len(set(r['sector'] for r in rows))<2:continue
        v={k:np.array([r[k] for r in rows]) for k in ['plus','minus']}
        if max(v['plus'].max(),v['minus'].max())<1e-8:continue
        out.append({'N':int(f.parent.name[1:]),'key':key,'rows':rows,
           'plus_spread':float(np.ptp(v['plus'])/max(v['plus'].max(),1e-30)),
           'minus_spread':float(np.ptp(v['minus'])/max(v['minus'].max(),1e-30))})
(HERE/'tensor_odd_crosssector_audit.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
print('groups',len(out))
for k in ['plus','minus']:
    v=np.array([r[k+'_spread'] for r in out]);print(k,'max',v.max() if len(v) else None,'median',np.median(v),'fraction<1e-6',np.mean(v<1e-6))
print(json.dumps(out[:5],indent=2))
