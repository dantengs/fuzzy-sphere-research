"""Final evidence consistency checks, without executing production code."""
import ast
import json
import re
from hashlib import sha256
from pathlib import Path
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
ev=json.loads((OUT/'evidence.json').read_text(encoding='utf-8'))
local={Path(p).name:(p,h) for p,h in ev['source_sha256'].items()}
receipt=(OUT/'cluster_source_sha256.txt').read_text(encoding='utf-8-sig').splitlines()
for line in receipt:
    h,remote=line.split(maxsplit=1)
    p,want=local[Path(remote.strip()).name]
    assert h==want,(remote,h,want)
for p,h in ev['source_sha256'].items():
    assert sha256(Path(p).read_bytes()).hexdigest()==h,p
    if p.endswith('.py'):ast.parse(Path(p).read_text(encoding='utf-8'))

root=Path('E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline/results/blind_v0.3.1_20261022')
old=pd.read_csv(root/'ope_curves.csv')
new=pd.read_csv(OUT/'blind_replay/ope_curves.csv')
keys=['source','route','rank','X_track','Z_track']
m=old.merge(new,on=keys,suffixes=('_old','_new'),validate='one_to_one')
assert len(m)==len(old)==len(new)==697
delta=float(np.nanmax(abs(m.iso_intercept_old-m.iso_intercept_new)))
assert delta<1e-9

for directory in ['blind_replay']:
    d=OUT/directory
    man=json.loads((d/'MANIFEST.json').read_text(encoding='utf-8'))
    for f,h in man['outputs'].items():assert sha256((d/f).read_bytes()).hexdigest()==h,f

report=(OUT/'REPORT.md').read_text(encoding='utf-8')
missing=[]
for raw in re.findall(r'\]\(([^)]+)\)',report):
    link=raw.strip('<>')
    if link.startswith('http'):continue
    path=re.sub(r':\d+$','',link)
    p=Path(path) if re.match(r'^[A-Z]:',path) else OUT/path
    if not p.exists():missing.append(str(p))
assert not missing,missing
summary=dict(cluster_source_files_matched=len(receipt),source_files_unchanged=len(ev['source_sha256']),
    replay_curve_matches=len(m),max_intercept_abs_diff=delta,
    replay_output_manifest_verified=True,report_local_links_verified=True)
(OUT/'validation_summary.json').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
print(json.dumps(summary,indent=2))
