"""Join immutable observations to local ED sources only after slope estimation.
Run from this folder under WSL or Windows. Keep ambiguous assignments conditional.
"""
import csv, hashlib, json, math, os, sys
from pathlib import Path, PureWindowsPath

base=Path(__file__).resolve().parent
src=base.parents[1]/'results/so5_ed_audit_20261212/ed.json'
package=json.loads(src.read_bytes())
def records(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
ed={'8':{},'12':{}}
names={'E_phi':'phi_perp','E_J':'current_J','E_dJ':'dJ','E_dT':'dT','E_T':'tensor_T',
       'E_dphi':'dphi','E_ddphi':'ddphi','E_S':'E_S'}
for rec in package['source']:
    p=PureWindowsPath(rec['path'])
    source=Path(p) if os.name=='nt' else Path('/mnt',p.drive[0].lower(),*p.parts[1:])
    assert hashlib.sha256(source.read_bytes()).hexdigest()==rec['sha256']
    hits=[(i,r) for i,r in enumerate(records(source),2) if r['g_hex']=='0x1p+0' and r['status']=='ok']
    assert len(hits)==1 and hits[0][0]==rec['row']
    x=hits[0][1]
    assert all(float(x[k])==float(v) for k,v in rec['energies'].items())
    e=ed[str(rec['N'])]
    if 'E0' in rec['energies']:
        e['energy']=float(x['E0'])
        e['m2']=float(x['m2_component'])
        assert abs(4*math.pi*float(x['Gamma0_norm2'])-e['m2'])<1e-10
    zero=float(x['E0'] if 'E0' in rec['energies'] else x['E_E0'])
    assert abs(zero-e['energy'])<1e-10
    for k,v in names.items():
        if k in rec['energies']:
            assert v not in e
            e[v]=float(x[k])-zero
for n,e in ed.items():
    assert len(e)==10 and all(package['values'][n][k]==v for k,v in e.items())
    assert abs(2*e['E_S']/e['current_J']-package['values'][n]['DeltaS_J'])<1e-13

folder=Path(sys.argv[1])
data=records(folder/'native.csv')
old=records(base.parent/'so5_pp1_20261213/results/summary.csv')
assert len(data)==684
confirmed=0
for r in data:
    n,k,w=r['n'],r['channel'],r['window']
    if r['sample']=='hold' and k in ('dJ','tensor_T') and w in ('1','12'):
        ref,=[a for a in old if a['method']=='0' and a['n']==n and a['channel']==k]
        assert abs(float(ref['early' if w=='1' else 'late'])-float(r['mean']))<1.e-9
        confirmed+=1
    status='direct_level'
    target=k
    if k.startswith('singlet_'):
        target='E_S'
        status='same_sector_only'
    if k=='phi_para':
        target='phi_perp'
        status='vector_symmetry_limit'
    if w=='late-early':
        status='zero_drift_diagnostic'
    val=0.0 if w=='late-early' else ed[n][target]
    diff=float(r['mean'])-val if r['mean'] else None
    z=diff/float(r['se']) if r['se'] and float(r['se']) else None
    r.update(comparison=status,reference=val,delta=diff,z=z)
    if r['sample']=='all' and w in ('static','1','12','late-early'):
        print(n,k,w,*(round(float(y),4) if y not in (None,'') else '--'
                       for y in (r['mean'],r['se'],val,z,r['min_snr'])),r['failed_deletions'])
assert confirmed==8
with (folder/'compared.csv').open('x',newline='') as f:
    w=csv.DictWriter(f,list(data[0]))
    w.writeheader()
    w.writerows(data)
print('ED sources',len(package['source']),'PP1 held centers',confirmed)
