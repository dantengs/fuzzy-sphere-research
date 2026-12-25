"""Second pass on job 5904: off-diagonal P from the saved matrices, previously unknown P labels in candidate sectors,
raw weight and mode capture across windows, and which Q direction rotates between windows."""
import csv, re
from collections import defaultdict
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
F = HERE / 'full_5904'
PR = HERE.parent / 'N10_blind_window_reanalysis_20261031' / 'primary_run'
OUT = HERE / 'analysis_5904'
rd = lambda p: list(csv.DictReader(p.open(encoding='utf-8-sig')))
PAIRS = [('OLD_FULL', 'S0'), ('S0', 'T2'), ('T2', 'W2'), ('W1', 'W2'), ('S0', 'W2')]

def dump(name, rows):
    with (OUT / name).open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

# off-diagonal P: the CSV column subtracts from 1 and rounds to zero, so use the saved matrices
worst = 0.0; worstf = ''; worst_sym = 0.0
for p in sorted((F / 'parity').glob('*.f64')):
    M = np.fromfile(p); n = int(round(len(M) ** .5)); M = M.reshape((n, n), order='F')
    off = M - np.diag(np.diag(M))
    if np.abs(off).max() > worst:
        worst, worstf = float(np.abs(off).max()), p.name
    worst_sym = max(worst_sym, float(np.abs(M - M.T).max()))
print('max |offdiag P| in saved windows', worst, worstf, 'max asymmetry', worst_sym)

# P label coverage and the previously unknown labels
direct = {(r['setting'], r['block'], int(r['index'])): r for r in rd(F / 'physical_P_all_windows.csv') if r['kind'] == 'block'}
prov = rd(PR / 'physical_parity_input_provenance.csv')
qs = list(csv.DictReader((HERE / 'q_list.tsv').open(encoding='utf8'), delimiter='\t'))
cands = {(q['setting'], q['block'], q['C2'], q['X'], q['P']): q for q in qs if q['role'] == 'candidate' and q['setting'] in ('W1', 'W2')}
Z = np.load(PR / 'primary_subspaces_and_modes.npz')
unk_rows = []
for (s, b, c2, x, p), q in sorted(cands.items()):
    key = f'{s}_{b}_C{c2}_X{x}_P{p}'
    ids = Z[key + '_mid_ids']
    sector = [r for r in prov if r['setting'] == s and r['block'] == b and round(float(r['C2'])) == int(c2) and int(r['X']) == int(x)]
    known = [r for r in sector if int(r['P']) == int(p)]
    unk = [r for r in sector if int(r['P']) == 0]
    hit = [r for r in unk if int(direct[(s, b, int(r['index']))]['P']) == int(p)]
    other = [r for r in unk if int(direct[(s, b, int(r['index']))]['P']) != int(p)]
    Ek = [float(r['energy']) for r in known]
    Eh = [float(r['energy']) for r in hit]
    mode_E = float(q['energy'])
    print(f"{s} {b} C2={c2} X={x} P={p}: labelled_same_P={len(known)} (E<= {max(Ek):.3f}), q_E={mode_E:.3f}, ids={len(ids)}, unknown_same_P_now={len(hit)} "
          f"(E {min(Eh) if Eh else float('nan'):.3f}-{max(Eh) if Eh else float('nan'):.3f}), unknown_opposite_P={len(other)}")
    unk_rows.append(dict(setting=s, block=b, C2=c2, X=x, P=p, q_energy=mode_E, n_ids=len(ids), n_labelled_same_P=len(known), E_max_labelled=max(Ek), n_unknown_same_P=len(hit), E_min_unknown_same_P=min(Eh) if Eh else '', E_max_unknown_same_P=max(Eh) if Eh else '', n_unknown_opposite_P=len(other)))
dump('unknown_P_in_candidate_sectors.csv', unk_rows)
chk = [r for r in rd(PR / 'parity_propagation_checks.csv')]
print('propagation checks fields', list(chk[0])[:9])
print('guarded unknown total by setting', {s: sum(int(r['unknown']) for r in chk if r['setting'] == s) for s in ['S0', 'T2', 'W1', 'W2']})

# raw weight of the dominant level in q
print('\n== max c^2 of q per window')
tab = defaultdict(dict)
for q in qs:
    c = np.array([float(x) for x in q['coeffs'].split(',')])
    tab[q['label']][q['setting']] = (float(np.max(c * c)), float(q['Delta']), len(c))
for lab in sorted(tab):
    if lab.startswith('ctlD'):
        continue
    print(f'{lab:26s}', ' '.join(f"{s}:{tab[lab][s][0]:.4f}/{tab[lab][s][2]}" for s in ['OLD_FULL', 'S0', 'T2', 'W1', 'W2'] if s in tab[lab]))

# does q_a lie in the Q span of window b, and where does the largest Q rotation point
idx = {r['key']: r for r in rd(F / 'overlap_index.csv')}
byq = {(q['label'], q['setting']): q for q in qs}
modes = rd(PR / 'projected_primary_modes.csv')
rows = []
for lab in sorted(tab):
    if lab.startswith('ctlD'):
        continue
    for sa, sb in PAIRS:
        if (lab, sa) not in byq or (lab, sb) not in byq:
            continue
        qa, qb = byq[(lab, sa)], byq[(lab, sb)]
        k = f"{sa}__{sb}__{qa['block']}_block"
        if k not in idx:
            continue
        r = idx[k]; U = np.fromfile(F / 'overlaps' / f'{k}.f64').reshape((int(r['na']), int(r['nb'])), order='F')
        pre = f"{qa['block']}_C{qa['C2']}_X{qa['X']}_P{qa['P']}"
        Qa, Qb = Z[f'{sa}_{pre}_mid_Q'], Z[f'{sb}_{pre}_mid_Q']; ja, jb = Z[f'{sa}_{pre}_mid_ids'], Z[f'{sb}_{pre}_mid_ids']
        Ov = Qa.T @ U[np.ix_(ja, jb)] @ Qb
        ia = np.array([int(x) - 1 for x in qa['ids'].split(',')]); ca = np.array([float(x) for x in qa['coeffs'].split(',')])
        assert np.array_equal(ia, ja)
        q_in_Qb = float(np.sum((ca @ U[np.ix_(ja, jb)] @ Qb) ** 2))
        A, s, B = np.linalg.svd(Ov, full_matrices=False)
        wa = A[:, -1]
        Ea = np.array([float(x) for x in r['Ea'].split(';')])[ja]
        Ebar_worst = float(np.sum((Qa @ wa) ** 2 * Ea))
        alpha = 0.6157798463994382
        Dq = float(qa['Delta']); Dworst = Dq + alpha * (Ebar_worst - float(qa['energy']))
        rows.append(dict(label=lab, sa=sa, sb=sb, nQ_a=Qa.shape[1], nQ_b=Qb.shape[1], q_capture_in_Qb=q_in_Qb, q_tail_in_Qb=1 - q_in_Qb,
                         sv_min=float(s.min()), angle_max_deg=float(np.degrees(np.arccos(min(1, s.min())))), Delta_q=Dq, Delta_of_rotating_direction=Dworst, overlap_q_with_rotating_dir=float(abs(ca @ (Qa @ wa)))))
dump('q_in_primary_span.csv', rows)
print('\n== q_a inside Q_b, and rotating direction')
for r in rows:
    print(f"{r['label']:26s}{r['sa'] + '>' + r['sb']:14s}{r['nQ_a']:3d}/{r['nQ_b']:<3d}tail_in_Qb={r['q_tail_in_Qb']:9.2e} ang={r['angle_max_deg']:7.3f} D_q={r['Delta_q']:6.3f} D_rot={r['Delta_of_rotating_direction']:6.3f} |<q|rot>|={r['overlap_q_with_rotating_dir']:.4f}")

# coherent norm against primary controls: descriptive linear trend only
coh = [r for r in rd(OUT / 'coherent_summary.csv')]
spread = defaultdict(list)
for r in coh: spread[r['label']].append(float(r['PmK_over_6D']))
print('\nmax window spread of (P2-K2)/6D', max(max(v) - min(v) for v in spread.values()))
ref = {}
for r in coh:
    if r['setting'] == 'S0': ref[r['label']] = r
xp = np.array([float(r['Delta']) for r in ref.values() if r['role'] == 'primary_control']); yp = np.array([float(r['PmK_over_6D']) for r in ref.values() if r['role'] == 'primary_control'])
a, b = np.polyfit(xp, yp, 1); sd = float(np.std(yp - (a * xp + b), ddof=2))
print(f'primary trend (P-K)/6D = {a:.4f} D + {b:.4f}, rms {sd:.4f}, n={len(xp)}')
out = []
for lab, r in sorted(ref.items(), key=lambda kv: float(kv[1]['Delta'])):
    d, y = float(r['Delta']), float(r['PmK_over_6D'])
    print(f"{lab:26s}{r['role']:20s}D={d:6.3f} (P-K)/6D={y:.4f} from_trend={y - (a * d + b):+.4f} Z2/6D={float(r['Z2_over_6D']):.3f} <P,K>={float(r['PK_overlap']):+.2e} <P,Z>={float(r['PZ_overlap']):+.2e}")
    out.append(dict(label=lab, role=r['role'], Delta=d, PmK_over_6D=y, from_primary_trend=y - (a * d + b), Z2_over_6D=r['Z2_over_6D'], PK_overlap=r['PK_overlap'], PZ_overlap=r['PZ_overlap']))
dump('coherent_vs_primary_trend.csv', out)
qa = rd(OUT / 'overlap_qa_by_block.csv')
print('\ntarget windows: rows', sum(r['kind'] == 'target' for r in qa), 'worst tail', max(float(r['worst_tail_common']) for r in qa if r['kind'] == 'target' and r['worst_tail_common']))
