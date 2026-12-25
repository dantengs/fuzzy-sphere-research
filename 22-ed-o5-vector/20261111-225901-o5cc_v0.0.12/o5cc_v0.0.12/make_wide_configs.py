"""Production configs of the wide scan (one per N).  Choices (see README):
  coarse grid U1 in [0, 0.40] step 0.01, h1 in [-0.25, 0.05] step 0.005  (41 x 61)
    - contains the old box [0.12,0.22] x [-0.115,-0.07] about 4x / 7x over, U1 = 0 (no G),
      h1 = 0 (no singlet mass) and h1 > 0, and the flat valley direction (+dU, -dh/2) out to U1 = 0.4;
  fine grid U1 in [0.06, 0.30] step 0.0025, h1 in [-0.16, -0.02] step 0.00125 (97 x 113)
    - the v0.0.11 minimum step (0.0025, 0.00125) over the whole valley region;
  fixed-U1 lines: h1 in [-0.25, 0.05] step 0.001, then golden-section Q minima and Tcc roots.
usage: python make_wide_configs.py V0011_RESULTS_DIR"""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
res = Path(sys.argv[1])
OPT = {5: (0.1295, -0.0775), 6: (0.1445, -0.08125), 7: (0.152, -0.08375), 8: (0.157, -0.085)}
NODE = {5: 'epyc7j13-256-1', 6: 'epyc7j13-256-1', 7: 'epyc7j13-256-1', 8: 'epyc7j13-256-1'}   # -256-2 was occupied (11-09)
THREADS = {5: 8, 6: 8, 7: 24, 8: 16}   # >16 Julia threads made the frozen threaded mul! and assembly 10-16x slower on epyc7j13
MEM = {5: 16, 6: 16, 7: 32, 8: 64}
LINES = [0.06, 0.08, 0.10, 0.12, 0.13, 0.14, 0.15, 0.16, 0.17, 0.18, 0.20, 0.22, 0.25, 0.30, 0.35]
for n in (5, 6, 7, 8):
    old = json.load(open(res / f'n{n}' / 'fit_summary.json'))['all_points']
    pts = [[r['U1'], r['h1']] for r in old]
    spots = [[0.197, -0.0985], list(OPT[n]), [0.05, -0.20], [0.35, 0.0], [0.35, -0.22], [0.10, -0.02]]
    L = [f'n = {n}', f'threads = {THREADS[n]}', f'slurm_node = "{NODE[n]}"', f'slurm_mem_gib = {MEM[n]}',
         f'assembly_guard_gib = {MEM[n] - 12}.0',
         'points = [' + ', '.join(f'[{u!r}, {h!r}]' for u, h in pts) + ']',
         'spot_g3 = [' + ', '.join(f'[{u!r}, {h!r}]' for u, h in spots) + ']',
         '[[grids]]', 'name = "coarse"', 'U1 = [0.0, 0.40, 0.01]', 'h1 = [-0.25, 0.05, 0.005]',
         '[[grids]]', 'name = "fine"', 'U1 = [0.06, 0.30, 0.0025]', 'h1 = [-0.16, -0.02, 0.00125]',
         '[tune]', 'U1 = [' + ', '.join(map(repr, LINES)) + ']', 'h1_bounds = [-0.25, 0.05]', 'scan_step = 0.001',
         'qmin_tol = 1e-6', 'ftol = 1e-6', 'xtol = 1e-6']
    (HERE / 'configs' / f'wide_n{n}.toml').write_text('\n'.join(L) + '\n', newline='\n')
    print(n, len(pts))
