"""Write a scan config whose explicit points are every coupling point evaluated by o5cc v0.0.11
(fit_summary.json copy), plus a small grid, two dual-G3 spot checks and one tune line (smoke).
usage: python make_regression_config.py N v0011_fit_summary.json out.toml [threads]"""
import json, sys
n = int(sys.argv[1]); d = json.load(open(sys.argv[2])); out = sys.argv[3]; th = int(sys.argv[4]) if len(sys.argv) > 4 else 16
pts = [[r['U1'], r['h1']] for r in d['all_points']]
lines = [f'n = {n}', f'threads = {th}', 'assembly_guard_gib = 48.0',
         'points = [' + ', '.join(f'[{u!r}, {h!r}]' for u, h in pts) + ']',
         'spot_g3 = [[0.197, -0.0985], [0.30, -0.20]]',
         '[[grids]]', 'name = "smoke"', 'U1 = [0.0, 0.4, 0.1]', 'h1 = [-0.25, 0.05, 0.05]',
         '[tune]', 'U1 = [0.15]', 'h1_bounds = [-0.25, 0.05]', 'scan_step = 0.01']
open(out, 'w', newline='\n').write('\n'.join(lines) + '\n')
print(out, len(pts), 'points')
