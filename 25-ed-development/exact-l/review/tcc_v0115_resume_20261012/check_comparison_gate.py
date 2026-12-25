"""Check acceptance-gate coverage and nonfinite rejection using real 3270 tables."""
import csv, json, pathlib, subprocess, sys, shutil
root=pathlib.Path(__file__).parent;fixture=root/'comparison_gate_fixture';fixture.mkdir(exist_ok=True)
base=root/'bundle/reference_3270';run=fixture/'run'
for p in ('kk','ope'):(run/p).mkdir(parents=True,exist_ok=True)
def read(p):
    with open(p,encoding='utf-8',newline='') as f:return list(csv.DictReader(f))
def write(p,rs):
    with open(p,'w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
kk=[dict(r,K2=r['K2_expectation']) for r in read(base/'projected_states.csv')]
tw=[dict(r,basis='projected_t'+r['threshold'],delta_current_scaled=r['delta']) for r in read(base/'projected_towers.csv') if r['L']=='0']
write(run/'kk/projected_states.csv',kk);write(run/'ope/phi_phi_towers.csv',tw)
for name in ('source_gate','target_gate'):(run/(name+'.toml')).write_text('status = "PASS"\n')
anchors=json.loads((base/'anchors.json').read_text())
(run/'ope/ope.toml').write_text(''.join(f'{json.dumps(k)} = {v}\n' for k,v in anchors.items()))
def execute():
    p=subprocess.run([sys.executable,str(root/'compare_results.py'),str(run),str(base),'--fixture'],capture_output=True,text=True)
    return p.returncode,p.stdout,p.stderr
checks={}
code,stdout,stderr=execute();checks['complete_reference_passes']=code==0
if code:raise RuntimeError(stdout+stderr)
write(run/'kk/projected_states.csv',kk[:-1]);code,_,_=execute();checks['missing_row_rejected']=code!=0
bad=[dict(r) for r in kk];bad[0]['energy']='nan';write(run/'kk/projected_states.csv',bad)
code,_,_=execute();checks['nan_rejected']=code!=0
write(run/'kk/projected_states.csv',kk);(run/'target_gate.toml').write_text('status = "FAIL"\n')
code,_,_=execute();checks['failed_target_gate_rejected']=code!=0
(root/'comparison_gate_tests.json').write_text(json.dumps({'scope':'comparator validation only; not a new physical calculation','checks':checks},indent=2))
print(checks)
if not all(checks.values()):raise SystemExit(1)
