"""Audit representation-forbidden matrix elements for both T pairing signs."""
import csv,json,math,tomllib
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
HERE=Path(__file__).resolve().parent
BASE=HERE.parent/'inputs'
CG=json.loads((HERE/'cg_factors.json').read_text())
REP={0:'1',2:'5',3:'10',5:'14',6:'35',8:'35p',9:'30',10:'81',14:'55'}
INS={'gamma2':'5','tensorG':'14','singlet':'1'}
out={}; counts=Counter(); keys=set()
for path in sorted(BASE.glob('N*/xy_blocks_raw.csv')):
    groups=defaultdict(list); records=list(csv.DictReader(path.open(encoding='utf-8-sig')))
    norm=tomllib.loads((path.parent/'ope3.toml').read_text(encoding='utf-8-sig'))['Z_T']
    for r in records:
        x=REP.get(round(float(r['X_C2']))); z=REP.get(round(float(r['Z_C2'])))
        if not x or not z: continue
        key='|'.join([x,INS[r['insertion']],z,r['sector']]); f=CG['factors'][key]; keys.add(key);counts[f['status']]+=1
        if r['insertion']!='tensorG': continue
        l=int(r['rank']);a=float(r['me_1']);b=float(r['me_2'])
        if f['status']=='representation_forbidden':
            groups[l].append((a+b,a-b,max(abs(a),abs(b))))
    out[path.parent.name]={str(l):{'n_forbidden_rows':len(v),'max_plus_over_ZT':max(abs(a) for a,b,c in v)/norm,
        'max_minus_over_ZT':max(abs(b) for a,b,c in v)/norm,'max_parts_over_ZT':max(c for a,b,c in v)/norm,
        'L2_plus_over_ZT':float(np.linalg.norm([a for a,b,c in v]))/norm,
        'L2_minus_over_ZT':float(np.linalg.norm([b for a,b,c in v]))/norm} for l,v in groups.items()}
res={'status_counts_mapped_rows':dict(counts),'observed_key_count':len(keys),'T_sign_forbidden_leakage':out}
(HERE/'matrix_sign_audit.json').write_text(json.dumps(res,indent=2),encoding='utf-8')
print(json.dumps(res,indent=2))
