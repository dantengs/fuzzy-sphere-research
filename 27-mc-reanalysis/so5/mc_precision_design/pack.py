from pathlib import Path
import csv,zipfile,re,tempfile,subprocess,sys,hashlib
root=Path(__file__).resolve().parent
for link in re.findall(r'\]\(([^)]*)\)',(root/'README.md').read_text(encoding='utf8')):
    if not link.startswith('https://'):assert (root/link).exists(),link
for pref,num in [('',980),('stress_',160),('extra_',100)]:
    rows=list(csv.DictReader((root/(pref+'sensitivity.csv')).open()))
    assert len(rows)==num and all(int(d['status'])>0 and d['below_0_or_above_1']=='0' for d in rows)
    assert min(float(r['gain']) for r in rows)>-1.e-6
for name in ['stress_','extra_']:
    d=list(csv.DictReader((root/(name+'trials.csv')).open()))
    print(name,len(d),'not converged',sum(r['status']=='0' for r in d))
out=root/'MC_precision_design.zip'
files={f.relative_to(root).as_posix():f for f in root.rglob('*') if f.is_file() and f!=out and '__pycache__' not in f.parts}
with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED) as z:
    for name,f in files.items():z.write(f,name)
with tempfile.TemporaryDirectory() as td:
    with zipfile.ZipFile(out) as z:
        assert z.testzip() is None and set(files)==set(z.namelist())
        z.extractall(td)
    for cmd in [['forecast.py','predict'],['step.py'],['summary.py']]:
        subprocess.run([sys.executable,'-B',*cmd],cwd=td,check=True,stdout=subprocess.DEVNULL)
    assert all(f.read_bytes()==(Path(td)/name).read_bytes() for name,f in files.items())
print('verified',len(files),'files',out.stat().st_size,'bytes',hashlib.sha256(out.read_bytes()).hexdigest())

