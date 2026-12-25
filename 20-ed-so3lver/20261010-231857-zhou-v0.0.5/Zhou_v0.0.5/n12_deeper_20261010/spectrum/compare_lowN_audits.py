"""Compare independently audited same-g low-N k24/k40 energy/Casimir windows."""
import argparse,csv,hashlib,json,math,tomllib
from pathlib import Path

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()
def load(p):
    d=tomllib.loads((p/'window_audit.toml').read_text(encoding='utf-8'))
    assert sha(p/'raw_states.csv')==d['raw_states_sha256']
    with (p/'raw_states.csv').open(encoding='utf-8',newline='') as f:r=list(csv.DictReader(f))
    return d,r
def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('old',type=Path);ap.add_argument('new',type=Path);ap.add_argument('output',type=Path);a=ap.parse_args()
    old,ors=load(a.old);new,nrs=load(a.new)
    assert old['N']==new['N'] in (4,6) and old['g']==new['g']==.95
    assert old['producer_minimum_nev']==24 and new['producer_minimum_nev']==40
    assert old['run_sha256']!=new['run_sha256'] and old['basis_payload_sha256']==new['basis_payload_sha256']
    assert old['runner_sha256']==new['runner_sha256'] and old['package_sha256']==new['package_sha256']
    rows=[]
    for block in old['blocks']:
        ob,nb=old['blocks'][block],new['blocks'][block]
        assert ob['dimension']==nb['dimension'] and ob['saved_count']<=nb['saved_count']
        assert ob['eigenpayload_sha256']!=nb['eigenpayload_sha256']
        before=[r for r in ors if r['block']==block];after=[r for r in nrs if r['block']==block]
        errors=[]
        for c in sorted({round(float(r['C2'])) for r in before}):
            e0=sorted(float(r['energy']) for r in before if round(float(r['C2']))==c)
            e1=sorted(float(r['energy']) for r in after if round(float(r['C2']))==c)
            assert len(e1)>=len(e0)
            for x,y in zip(e0,e1):
                assert math.isfinite(x) and math.isfinite(y) and abs(x-y)<=1e-7
                errors.append(abs(x-y))
        rows.append(dict(block=block,old_count=ob['saved_count'],new_count=nb['saved_count'],new_actual_requested=nb['actual_requested'],maximum_old_window_energy_difference=max(errors)))
    result=dict(status='passed_fresh_lowN_k40_old_window_energy_Casimir_regression',N=new['N'],g=new['g'],old_audit_sha256=sha(a.old/'window_audit.toml'),new_audit_sha256=sha(a.new/'window_audit.toml'),script_sha256=sha(Path(__file__)),blocks=rows,
                old_scalar_coverage=old['scalar_coverage'],new_scalar_coverage=new['scalar_coverage'],scope='Actual fresh solver output verified by frozen producer and metadata audit; comparison checks old-window energy/Casimir multisets only, not wavefunction subspaces or primary labels.')
    assert not a.output.exists();a.output.parent.mkdir(parents=True,exist_ok=True);a.output.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8');print(json.dumps(result,indent=2))
if __name__=='__main__':main()
