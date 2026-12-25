"""Test parity rules against exact sector/Casimir/mode KK label matches."""
import csv,json,tomllib,re
from pathlib import Path
from collections import defaultdict
HERE=Path(__file__).resolve().parent
results={}
for f in sorted((HERE.parent/'inputs').glob('N*/xy_blocks_raw.csv')):
    kk=list(csv.DictReader((f.parent/'parity_kk.csv').open(encoding='utf-8-sig')))
    lookup={}
    for r in kk:
        if abs(float(r['threshold'])-.25)>1e-10: continue
        key=(int(r['sA']),int(r['sB']),int(r['L']),round(float(r['C2'])),int(r['mode']))
        lookup[key]=r
    norms=tomllib.loads((f.parent/'ope3.toml').read_text(encoding='utf-8-sig'))
    stats=defaultdict(list)
    for r in csv.DictReader(f.open(encoding='utf-8-sig')):
        if r['sector']=='half': continue
        m=re.fullmatch(r's(\d+)_s(\d+)',r['sector']); a,b=map(int,m.groups()); l=int(r['rank'])
        def match(side,spin):
            lab=re.fullmatch(r'kk_C2_\d+_m(\d+)',r[side+'_label'])
            if not lab: return
            row=lookup.get((a,b,spin,round(float(r[side+'_C2'])),int(lab.group(1))))
            if row is not None and abs(float(row['Delta'])-float(r[side+'_Delta']))<1e-6: return row
        x=match('X',0);z=match('Z',l)
        if x is None or z is None: continue
        ins=r['insertion'];po=-1 if ins=='gamma2' else 1
        p=int(x['P'])*int(z['P'])*po
        if ins=='gamma2': val=float(r['me_1'])/norms['phi_normalization']
        elif ins=='tensorG': val=(float(r['me_1'])+(-1)**l*float(r['me_2']))/norms['Z_T']
        else:
            if l==0 and r['X_label']==r['Z_label']:continue
            val=sum(v*float(r[k]) for v,k in zip(norms['beta'],['me_1','me_2']))/abs(norms['gates']['Z_S_raw'])
        stats[(ins,l,p)].append({'abs_matrix_over_Z':abs(val),'X':r['X_label'],'Z':r['Z_label'],'sector':r['sector'],'PX':x['P'],'PZ':z['P'],
            'me_1':float(r['me_1']),'me_2':float(r['me_2']),'beta':norms['beta']})
    results[f.parent.name]={'|'.join(map(str,k)):{'n':len(v),'max':max(t['abs_matrix_over_Z'] for t in v),'largest':sorted(v,key=lambda t:-t['abs_matrix_over_Z'])[:2],
      'max_abs_me1_minus_8me2':max(abs(t['me_1']-8*t['me_2']) for t in v) if k[0]=='singlet' and k[2]==-1 else None,
      'max_component_amplitude':max(max(abs(t['me_1']),abs(t['me_2'])) for t in v)} for k,v in stats.items()}
(HERE/'parity_rule_audit.json').write_text(json.dumps(results,indent=2),encoding='utf-8')
for n,stats in results.items():
    print(n,'wrong-product maxima',[(k,v['max']) for k,v in stats.items() if k.endswith('|-1')])
    print(n,'allowed odd maxima',[(k,v['max']) for k,v in stats.items() if k.split('|')[1] in ['1','3'] and k.endswith('|1')])
