"""Lock the q vectors for the N10 follow-up job: 3 candidates x 2 copies x 5 settings plus fixed controls.

Controls are chosen from the S0 list by block, sector and Delta, before any new image is computed. K02b has
already shown the control statistics of the old baseline, so this is not a blind registration.
"""
import csv, hashlib, json, re, sys
from pathlib import Path
import numpy as np

R = Path(__file__).resolve().parent
P = R.parent / 'N10_blind_window_reanalysis_20261031' / 'primary_run'
SET = ['OLD_FULL', 'S0', 'T2', 'W1', 'W2']
rd = lambda n: list(csv.DictReader((P / n).open(encoding='utf-8-sig')))
modes, raw, cand = rd('projected_primary_modes.csv'), rd('raw_primary_weights_all_copies.csv'), rd('target_projected_modes.csv')
Z = np.load(P / 'primary_subspaces_and_modes.npz')

PRIMARY = [('s1_s1_L0', 5, 1, 1, 0), ('s1_s1_L1', 10, 1, 1, 0), ('s1_s1_L2', 8, 1, 1, 0), ('s1_s1_L1', 15, -1, -1, 0),
           ('s1_s1_L2', 12, -1, -1, 0), ('s0_s0_L2', 2, -1, -1, 0), ('s0_s0_L2', 5, 1, -1, 0)]
DESC = [('s0_s0_L1', 2, -1, 1), ('s1_s1_L1', 5, 1, 1), ('s0_s0_L1', 9, -1, 3), ('s1_s1_L1', 5, 1, 7),
        ('s1_s1_L1', 14, 1, 11), ('s1_s1_L2', 6, -1, 4), ('s0_s0_L2', 5, 1, 8)]
rows, dropped = [], []

def add_mode(label, role, s, m):
    key = f"{s}_{m['block']}_C{m['C2']}_X{m['X']}_P{m['P']}"
    ids = Z[key + '_mid_ids'] + 1
    q = Z[f"{key}_m{m['mode']}_q"]
    assert abs(np.linalg.norm(q) - 1) < 1e-10 and len(ids) == len(q)
    rows.append(dict(label=label, role=role, setting=s, block=m['block'], C2=m['C2'], X=m['X'], P=m['P'], mode=m['mode'],
                     energy=m['energy'], Delta=m['Delta'], ids=','.join(map(str, ids)), coeffs=','.join(repr(float(x)) for x in q)))

for m in cand:
    if m['setting'] in SET and m['block'][:5] in ('s0_s0', 's1_s1'):
        add_mode(m['candidate'] + '_' + m['block'][:5], 'candidate', m['setting'], m)

for block, c2, x, p, mode in PRIMARY:
    label = f'ctlP_{block}_C{c2}_P{p}_m{mode}'
    ref = [m for m in modes if m['setting'] == 'S0' and m['block'] == block and int(m['C2']) == c2 and int(m['X']) == x and int(m['P']) == p and int(m['mode']) == mode]
    assert len(ref) == 1, label
    for s in SET:
        hit = [m for m in modes if m['setting'] == s and m['block'] == block and int(m['C2']) == c2 and int(m['X']) == x and int(m['P']) == p
               and abs(float(m['Delta']) - float(ref[0]['Delta'])) < 0.005]
        if len(hit) == 1:
            add_mode(label, 'primary_control', s, hit[0])
        else:
            dropped.append(dict(label=label, setting=s, matches=len(hit)))

for block, c2, x, i in DESC:
    label = f'ctlD_{block}_C{c2}_i{i}'
    ref = [r for r in raw if r['setting'] == 'S0' and r['block'] == block and int(r['C2']) == c2 and int(r['X']) == x and int(r['index']) == i]
    assert len(ref) == 1, label
    for s in SET:
        hit = [r for r in raw if r['setting'] == s and r['block'] == block and int(r['C2']) == c2 and int(r['X']) == x
               and abs(float(r['energy']) - float(ref[0]['energy'])) < 1e-6]
        if len(hit) == 1:
            r = hit[0]
            rows.append(dict(label=label, role='descendant_control', setting=s, block=block, C2=c2, X=x, P=r['P'], mode=-1,
                             energy=r['energy'], Delta=r['Delta'], ids=r['index'], coeffs='1.0'))
        else:
            dropped.append(dict(label=label, setting=s, matches=len(hit)))

out = R / 'q_list.tsv'
with out.open('w', encoding='utf8', newline='\n') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
    w.writeheader(); w.writerows(rows)
info = dict(rows=len(rows), dropped=dropped, sha256=hashlib.sha256(out.read_bytes()).hexdigest(),
            by_role={r: sum(x['role'] == r for x in rows) for r in sorted({x['role'] for x in rows})},
            source_sha={n: hashlib.sha256((P / n).read_bytes()).hexdigest() for n in ['projected_primary_modes.csv', 'raw_primary_weights_all_copies.csv', 'target_projected_modes.csv', 'primary_subspaces_and_modes.npz']})
(R / 'q_list_receipt.json').write_text(json.dumps(info, indent=1), encoding='utf8')
print(json.dumps({k: info[k] for k in ['rows', 'dropped', 'by_role', 'sha256']}, indent=1))
for x in rows:
    if x['setting'] == 'S0':
        print(x['label'], x['role'], x['block'], 'D=%.4f' % float(x['Delta']), 'ncomp', len(x['ids'].split(',')))
