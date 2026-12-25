"""Freeze exactly the previously selected 80 spectrum and 66 OPE series."""
from pathlib import Path
import hashlib
import json

ROOT=Path(__file__).resolve().parent
PREV=ROOT.parent/'Nle11_stable_spectrum_OPE_20261023'


def run():
    spectrum=json.loads((PREV/'spectrum_behavior.json').read_text(encoding='utf-8'))
    raw=json.loads((PREV/'raw_stable_catalogue.json').read_text(encoding='utf-8'))
    ope=json.loads((PREV/'ope_behavior.json').read_text(encoding='utf-8'))
    raw_by={r['id']:r for r in raw['records']}
    rows=[]
    wanted='三步差分幅度缩小'
    for s in spectrum['spectrum']:
        if not(s['strong_PD'] and not s['control'] and s['tail_behavior']==wanted):
            continue
        r=raw_by[s['spectrum_id']]
        ns=list(map(int,s['Ns']))
        rows.append(dict(id=s['spectrum_id'],kind='spectrum',ns=ns,
            y=[s['values'][str(n)] for n in ns],eps=[r['eps'][str(n)] for n in ns],
            metadata={k:r[k] for k in ['rep','C2','L','P','category','primary_blind_name',
                'primary_track','parent_blind_name','parent_track','parent_level']},
            source_refs={str(n):r['raw_ids'][str(n)] for n in ns},
            observed_input_uncertainty='observed raw-copy spread only; not total eigenvalue or coupling uncertainty'))
    assert len(rows)==80
    for r in ope['accepted']:
        if r['tail_behavior']!=wanted:
            continue
        ns=list(map(int,r['Ns']))
        eps=[]
        signed=r['phase_convention'].startswith('signed')
        for n in ns:
            v=r['values'][str(n)]
            obs=r['per_N_checks'][str(n)]['observations']
            # Unknown signs still provide a known magnitude discrepancy.
            # Compare them in magnitude rather than inventing a common phase.
            eps.append(max([(abs(o['value']-v) if signed and o['signed_cert'] else
                             abs(abs(o['value'])-abs(v)))+o['bound'] for o in obs]+[0.]))
        rows.append(dict(id=r['ope_id'],kind='OPE',ns=ns,
            y=[r['values'][str(n)] for n in ns],eps=eps,
            metadata={k:r[k] for k in ['X_spectrum_id','Z_spectrum_id','insertion_spectrum_id',
                'X_track','Z_track','route','rank','kind','phase_convention','source',
                'copy_check','copy_checked_Ns','core_copy_checked_Ns','insertion_label']},
            source_refs=r['per_N_row_reference'],
            observed_input_uncertainty='observed signed-certified or magnitude-copy difference plus recorded truncation bound; single source may have zero observed spread'))
    assert len(rows)==146
    hashes={f:hashlib.sha256((PREV/f).read_bytes()).hexdigest() for f in
            ['spectrum_behavior.json','raw_stable_catalogue.json','ope_behavior.json','input_checks.json']}
    result=dict(selection='exactly 80 raw spectra and 66 OPEs with three shrinking late differences',
                source_version='blind v0.3.4',source_root=str(PREV),input_sha256=hashes,
                selection_changed_after_fits=False,series=rows)
    (ROOT/'inputs.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
    print('Frozen series:',len(rows),'spectra:',80,'OPE:',66)


if __name__=='__main__':
    run()
