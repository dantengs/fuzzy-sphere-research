"""Compare a scan's explicit points with o5cc v0.0.11 fit_summary energies and the frozen
o5_v0.0.7 objective.  usage: python regression_check.py points.jsonl v0011_fit_summary.json"""
import json, math, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'o5_v0.0.7'))
from objective import objective
rows = [json.loads(l) for l in open(sys.argv[1])]
old = {r['id']: r for r in json.load(open(sys.argv[2]))['all_points']}
emax = qmax = 0.0; n = 0; fails = []
for r in rows:
    if r['tag'] != 'explicit': continue
    o = next(v for v in old.values() if v['U1'] == r['U1'] and v['h1'] == r['h1'])
    de = max(abs(r['energies'][k] - o['energies'][k]) for k in o['energies'])
    emax = max(emax, de); n += 1
    q = objective(r['energies'])
    qmax = max(qmax, abs(q['Q_protected'] - o['objective']['Q_protected']), abs(q['Q_protected'] - r['objective']['Q_protected']))
    if not r['certified']: fails.append(r['id'])
# Julia objective port vs Python original on every valid point
jmax = 0.0
for r in rows:
    if isinstance(r['objective'], dict):
        q = objective(r['energies']); jmax = max(jmax, abs(q['Q_protected'] - r['objective']['Q_protected']), abs(q['alpha_protected'] - r['objective']['alpha_protected']) / q['alpha_protected'])
print(json.dumps({'explicit_points': n, 'max_energy_difference_vs_v0011': emax, 'max_Q_difference': qmax,
                  'uncertified_explicit': fails, 'julia_vs_python_objective_max': jmax, 'all_points': len(rows),
                  'pass': emax <= 1e-12 and not fails and jmax < 1e-12}, indent=1))
