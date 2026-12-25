import copy,importlib.util,tomllib
from pathlib import Path
p=Path('review/arpack_solver_20260922/compare_e2e.py');spec=importlib.util.spec_from_file_location('cmp',p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
a=tomllib.loads(Path('review/n10_physics_comparison_20260922/new/summary.toml').read_text());b=copy.deepcopy(a)
for name,c in m.TARGETS.items():
 s=b['states'][name];ids=[i for i,q in enumerate(s['C2']) if abs(q-c)<2e-5]
 for key in ('energies','C2','C2_residuals','absolute_residuals'):s[key]=[s[key][i] for i in ids]
assert m.physics(a,b)['status'].startswith('PASS')
bad=copy.deepcopy(b);bad['states']['scalar']['energies'][0]+=1e-4
assert m.physics(a,bad)['status']=='FAIL'
bad=copy.deepcopy(b)
for key in ('energies','C2','C2_residuals','absolute_residuals'):bad['states']['descendant'][key].pop()
assert m.physics(a,bad)['status']=='FAIL'
bad=copy.deepcopy(b);bad['ope_original']+=1e-3
assert m.physics(a,bad)['status']=='FAIL'
print('Comparator checks passed: target filtering, shifted energy, missing state, OPE mismatch. These are test fixtures, not new physical evidence.')
