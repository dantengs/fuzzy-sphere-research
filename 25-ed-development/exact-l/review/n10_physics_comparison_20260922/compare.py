"""Compare archived spectra without rerunning either solver. Python 3.11+."""
from pathlib import Path
import csv, json, tomllib, hashlib

ROOT = Path(__file__).resolve().parent
def toml(p): return tomllib.loads(p.read_text(encoding='utf-8-sig'))
def rows(p):
    with p.open(encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f))
new = toml(ROOT/'new/summary.toml')
spectra = toml(ROOT/'new/exported_spectra.toml')
old = rows(ROOT/'old/summary.csv')[0]
ope = rows(ROOT/'old/projected_ope.csv')[0]
atlas = rows(ROOT/'old/spectrum_sector_states.csv')
w11 = rows(ROOT/'old/weight11_sector_7.csv')
e0 = min(float(r['energy']) for r in atlas)
old_alpha = float(old['alpha_current'])
stress_e = min(float(r['energy']) for r in atlas if r['sector_index']=='1' and float(r['ell'])==2 and abs(float(r['c2']))<1e-6)
alpha = 3/(stress_e-e0)
records, coverage = [], []
for name, s in spectra.items():
    sector = name.split('_')[0]
    L = {'scalar':0,'descendant':1,'stress':2,'vector':0}[sector]
    candidates = [r for r in (w11 if sector=='vector' else atlas)
                  if float(r['ell'])==L and (sector=='vector' or r['sector_index']==('2' if sector=='descendant' else '1'))]
    candidates.sort(key=lambda r:float(r['energy']))
    used = set()
    for i,(E,C) in enumerate(zip(s['energies'],s['C2']),1):
        possible = [(j,r) for j,r in enumerate(candidates) if j not in used and abs(float(r['c2'])-C)<1e-6 and abs(float(r['energy'])-E)<2e-7]
        match = min(possible,key=lambda jr:abs(float(jr[1]['energy'])-E)) if possible else None
        rec = dict(window=name,index=i,L=L,C2=C,energy_new=E,delta_new=new['alpha']*(E-new['vacuum_energy']),legacy_id='',energy_old='',energy_error='',delta_old_current='',delta_old_stress='',delta_same_scale_error='')
        if match:
            j,r=match;used.add(j); oe=float(r['energy'])
            rec.update(legacy_id=r.get('raw_key',r.get('operator_id')),energy_old=oe,energy_error=E-oe,delta_old_current=old_alpha*(oe-e0),delta_old_stress=alpha*(oe-e0),delta_same_scale_error=rec['delta_new']-alpha*(oe-e0))
        records.append(rec)
    missing=[r.get('raw_key',r.get('operator_id')) for j,r in enumerate(candidates) if j not in used and float(r['energy'])<=s['window_cutoff']+1e-8]
    selected=[r for r in records if r['window']==name]
    coverage.append(dict(window=name,states=len(selected),matched=sum(bool(r['legacy_id']) for r in selected),guard_states=s['guard_states'],cutoff=s['window_cutoff'],old_unmatched_below_cutoff=missing,max_energy_error=max((abs(r['energy_error']) for r in selected if r['legacy_id']),default=0)))
with (ROOT/'spectrum_comparison.csv').open('w',encoding='utf-8-sig',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(records[0]));writer.writeheader();writer.writerows(records)
residuals={}
for p in sorted((ROOT/'new').glob('*/full_residuals.toml')): residuals.update(toml(p))
metrics=dict(old_E0=e0,new_E0=new['vacuum_energy'],old_alpha_current=old_alpha,old_alpha_stress=alpha,new_alpha_stress=new['alpha'],coverage=coverage,
    max_full_H=max(r['maximum_full_H_residual'] for r in residuals.values()),max_full_C2=max(r['maximum_full_C2_residual'] for r in residuals.values()),
    max_matched_energy_error=max(abs(r['energy_error']) for r in records if r['legacy_id']),
    max_matched_delta_same_scale_error=max(abs(r['delta_same_scale_error']) for r in records if r['legacy_id']),
    ope_S_old=float(ope['f_phi_phi_s_raw']),ope_S_new=new['ope_original'],ope_S_error=new['ope_original']-float(ope['f_phi_phi_s_raw']))
(ROOT/'comparison.json').write_text(json.dumps(metrics,indent=2,ensure_ascii=False),encoding='utf-8')
manifest={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for folder in ('old','new') for p in sorted((ROOT/folder).rglob('*')) if p.is_file()}
(ROOT/'sha256.json').write_text(json.dumps(manifest,indent=2),encoding='utf-8')
print(json.dumps(metrics,indent=2,ensure_ascii=False))
