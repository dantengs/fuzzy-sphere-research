import csv
import json
from collections import defaultdict
from pathlib import Path

out = Path(__file__).resolve().parent
atlas = Path(r'E:\CodeXFiles\fuzzy sphere计算事务\paper2306_all_figures_20261023')
with (atlas/'scan_figures/outputs/scan_source_all.csv').open(encoding='utf-8-sig') as f:
    scan = list(csv.DictReader(f))
with (atlas/'scan_figures/outputs/tuned_points_actual_gN.csv').open(encoding='utf-8-sig') as f:
    tuned = list(csv.DictReader(f))
remote = json.loads((out/'remote_spectrum_extraction.json').read_text(encoding='utf-8-sig'))
grid = [.3,.7,1.,1.5,3.,10.]
coverage=[]
for n in range(5,11):
    for g in grid:
        matches=[r for r in scan if int(r['N'])==n and abs(float(r['g'])-g)<1e-12
                 and r.get('Delta_S_candidate','') not in ('','nan')]
        old=[r for r in remote['records'] if r['N']==n and abs(r['g']-g)<1e-12]
        coverage.append(dict(N=n,g=g,existing_normalized_candidate=bool(matches),
                             additional_remote_match=bool(old),
                             status='existing candidate, off-reference parity/identity checks remain' if matches
                             else 'not found in searched result tables'))
with (out/'fig6b_fixed_grid_coverage.csv').open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(coverage[0]));w.writeheader();w.writerows(coverage)
summary=dict(date='2026-10-25',timezone='Asia/Shanghai',
    local_roots_searched=[r'E:\CodeXFiles\fuzzy sphere计算事务',r'E:\CodeXFiles\fuzzy sphere计算优化',r'E:\CodeXFiles\SO5DQCP',r'E:\CodeXFiles\SO5 DQCP fuzzy sphere'],
    remote_scope='read-only bounded inventory of 58 known Zhou/Tcc/original SO5/backup project roots under /nfs/work/researcher; original results CSV spectra; known tuning JSON points; home and NAS top-level relevant names',
    remote_inventory_files=len(json.loads((out/'remote_inventory.json').read_text(encoding='utf-8-sig'))['candidates']),
    fig6b_grid=grid,fig6b_sizes=list(range(5,11)),
    fig6b_existing=sum(r['existing_normalized_candidate'] for r in coverage),
    fig6b_not_found=sum(not r['existing_normalized_candidate'] and not r['additional_remote_match'] for r in coverage),
    additional_historical_local_scans={str(n):sorted({r['g'] for r in remote['records'] if r['N']==n and 'vu_lowN_holdout' in r['source']}) for n in [6,7,8]},
    frozen_tuned_points=[dict(N=int(r['N']),g=float(r['g']),DeltaS=float(r['Delta_S_candidate'])) for r in tuned if r.get('Delta_S_candidate') not in ('','nan')],
    n11_g09437='anchor audit has E0/EJ/stress and window counts but no singlet energy in JSON; not counted as a complete Fig6 point',
    limitations=['Historical holdout spectrum labels have not undergone a new blind-primary or Hamiltonian equivalence validation.',
                 'No claim of absence from all cluster backups or binary checkpoints; archives were not decompressed and Julia checkpoints were not loaded.',
                 'Fig3 fixed-g ground energies can be reused, but its CSV does not include ES/EJ.',
                 'No eigensolves, job submissions, remote writes, or monitoring performed.'])
(out/'audit_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:summary[k] for k in ['fig6b_existing','fig6b_not_found','additional_historical_local_scans']},ensure_ascii=False))
