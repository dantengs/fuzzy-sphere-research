"""Check that worker scheduling changed no outputs. Execute Carbon's sequential entry point in a copy."""
from pathlib import Path
import tempfile, shutil, hashlib, subprocess, sys, os, json, time
here=Path(__file__).resolve().parent
base=here.parent/'gemini_carbon_fuzzy_mc'
env=os.environ.copy()
env.update({'OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1','OMP_NUM_THREADS':'1','NUMEXPR_NUM_THREADS':'1','PYTHONWARNINGS':'ignore::FutureWarning'})
deps=here.parent/'literature_review_2612_27410'/'python_deps'
tmp=Path(tempfile.mkdtemp(dir=here,prefix='serial_check_'))
(tmp/'raw').mkdir()
for name in ['so5_fig2a_Q78_38_table.csv','patch_so5_auxiliary_ratios.csv','phase2_bootstrap_vs_slowflow_and_singlet.py','phase2_fix_input.py']+['raw/2611.20214v1.'+s for s in ['txt','pdf','html']]:
    shutil.copy2(base/name,tmp/name)
t=time.perf_counter()
with (tmp/'console.log').open('wb') as fo:
    subprocess.run([sys.executable,'-B','-c','import sys,runpy;sys.path.append('+repr(str(deps))+');runpy.run_path("phase2_fix_input.py",run_name="__main__")'],env=env,stdout=fo,stderr=subprocess.STDOUT,check=True,cwd=tmp)
elapsed=time.perf_counter()-t
item={'serial_seconds':elapsed,'outputs':{}}
for n in ['phase2_singlet_sequence.csv','phase2_results.json','phase2_summary.txt']:
    A,B=(hashlib.sha256((d/n).read_bytes()).hexdigest() for d in (base,tmp))
    item['outputs'][n]={'parallel':A,'serial':B,'identical':A==B}
print(item)
(here/'serial_comparison.json').write_text(json.dumps(item,indent=2),encoding='utf8')
assert all(v['identical'] for v in item['outputs'].values())
