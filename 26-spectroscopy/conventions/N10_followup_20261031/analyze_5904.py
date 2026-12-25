"""Local analysis of job 5904: direct P against propagated labels, cross-window overlap of locked q and Q, coherent P norms.

Reads only full_5904/, q_list.tsv and the primary_run labels. Prints a summary and writes CSV into analysis_5904/.
"""
import csv, hashlib, json, re, sys
from collections import defaultdict
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
F = HERE / 'full_5904'
PR = HERE.parent / 'N10_blind_window_reanalysis_20261031' / 'primary_run'
OUT = HERE / 'analysis_5904'
OUT.mkdir(exist_ok=True)
rd = lambda p: list(csv.DictReader(p.open(encoding='utf-8-sig')))
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
PAIRS = [('OLD_FULL', 'S0'), ('S0', 'T2'), ('T2', 'W2'), ('W1', 'W2'), ('S0', 'W2')]

def dump(name, rows):
    with (OUT / name).open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

# ---- manifest
bad = 0
for line in (F / 'MANIFEST_LOCAL.sha256').read_text().splitlines():
    h, name = line.split(maxsplit=1)
    bad += sha(F / name.strip()) != h
print('manifest mismatches', bad)

# ---- direct parity against propagated labels
direct = rd(F / 'physical_P_all_windows.csv')
prov = {(r['setting'], r['block'], int(r['index'])): r for r in rd(PR / 'physical_parity_input_provenance.csv')}
acc = defaultdict(lambda: dict(n=0, agree=0, disagree=0, unknown=0, dE=0.0))
rows = []
for r in direct:
    if r['kind'] != 'block':
        continue
    k = (r['setting'], r['block'], int(r['index']))
    p = prov.get(k)
    if p is None:
        continue
    src = 'anchor' if p['source'].startswith('old') else ('propagated' if p['source'].startswith('exact') else 'unknown')
    a = acc[(r['setting'], src)]; a['n'] += 1; a['dE'] = max(a['dE'], abs(float(p['energy']) - float(r['energy'])))
    pl, pd = int(p['P']), int(r['P'])
    if pl == 0: a['unknown'] += 1
    elif pl == pd: a['agree'] += 1
    else:
        a['disagree'] += 1
        rows.append(dict(setting=r['setting'], block=r['block'], index=r['index'], energy=r['energy'], C2=r['C2'], P_label=pl, P_direct=pd, source=p['source']))
print('\n== direct P vs labels (saved source blocks in primary_run)')
for k in sorted(acc): print(k, acc[k])
if rows: dump('parity_disagreements.csv', rows)
rawdev = max(abs(abs(float(r['P_raw'])) - 1) for r in direct)
print('rows', len(direct), 'max||P_raw|-1|', rawdev, 'max residual', max(float(r['residual']) for r in direct), 'max offdiag', max(float(r['offdiag_in_window']) for r in direct))
worst = sorted(direct, key=lambda r: -float(r['residual']))[:5]
for r in worst: print(' worst', r['setting'], r['block'], r['kind'], r['index'], 'E', r['energy'][:9], 'resid', r['residual'])
print('rows covered by primary_run labels', sum(a['n'] for a in acc.values()), 'target or other rows', sum(r['kind'] != 'block' for r in direct))
pq = rd(F / 'physical_P_of_q.csv')
print('q P: n', len(pq), 'mismatch', sum(int(r['P_locked']) != int(r['P_rounded']) for r in pq), 'max|expect-locked|', max(abs(float(r['P_phys_expect']) - int(r['P_locked'])) for r in pq))
dump('parity_acceptance_summary.csv', [dict(setting=k[0], source=k[1], **v) for k, v in sorted(acc.items())])

# ---- coherent images
ci = rd(F / 'coherent_images_per_q.csv')
byedge = rd(F / 'coherent_images_by_edge.csv')
tail = defaultdict(float)
for r in byedge:
    if float(r['atol_factor']) == 1.0:
        tail[(r['label'], r['setting'])] += float(r['weight']) * float(r['tail'])
coh = []
sens = defaultdict(dict)
for r in ci:
    sens[(r['label'], r['setting'])][float(r['atol_factor'])] = (float(r['P2']), float(r['K2']), float(r['Z2']))
for r in ci:
    if float(r['atol_factor']) != 1.0:
        continue
    g = {k: float(r[k]) for k in ['G2', 'K2', 'Z2', 'P2', 'G_K', 'G_Z', 'K_Z', 'six_Delta', 'Delta_bar', 'residual']}
    s = sens[(r['label'], r['setting'])]
    coh.append(dict(label=r['label'], role=r['role'], setting=r['setting'], block=r['block'], Delta=g['Delta_bar'], ncomp=int(r['ncomp']),
                    G2=g['G2'], K2=g['K2'], Z2=g['Z2'], P2=g['P2'], six_Delta=g['six_Delta'],
                    P2_over_6D=g['P2'] / g['six_Delta'], PmK_over_6D=(g['P2'] - g['K2']) / g['six_Delta'], Z2_over_6D=g['Z2'] / g['six_Delta'], G2_over_6D=g['G2'] / g['six_Delta'],
                    PK_overlap=g['G_K'] - g['K2'] - g['K_Z'], PZ_overlap=g['G_Z'] - g['Z2'] - g['K_Z'],
                    tail_over_G2=tail[(r['label'], r['setting'])] / g['G2'],
                    atol_spread_P2=max(abs(s[f][0] - s[1.0][0]) for f in s) / g['P2'],
                    atol_spread_Z2=max(abs(s[f][2] - s[1.0][2]) for f in s),
                    guarded=r['guarded']))
dump('coherent_summary.csv', coh)
print('\n== coherent images, atol x1')
print(f"{'label':26s}{'set':9s}{'Delta':>8s}{'G2/6D':>8s}{'P2/6D':>8s}{'(P-K)/6D':>9s}{'Z2/6D':>8s}{'K2':>10s}{'tail/G2':>9s}{'atolP':>9s} grd")
for r in sorted(coh, key=lambda r: (r['role'], r['label'], r['setting'])):
    print(f"{r['label']:26s}{r['setting']:9s}{r['Delta']:8.3f}{r['G2_over_6D']:8.3f}{r['P2_over_6D']:8.3f}{r['PmK_over_6D']:9.3f}{r['Z2_over_6D']:8.3f}{r['K2']:10.2e}{r['tail_over_G2']:9.3f}{r['atol_spread_P2']:9.1e} {r['guarded']}")

# ---- cross-window overlaps
idx = {r['key']: r for r in rd(F / 'overlap_index.csv')}
def load_U(key):
    r = idx[key]; na, nb = int(r['na']), int(r['nb'])
    return np.fromfile(F / 'overlaps' / f'{key}.f64').reshape((na, nb), order='F'), r
print('\n== overlap QA: gram_err max', max(max(float(r['gram_err_a']), float(r['gram_err_b'])) for r in idx.values()), 'opnorm max', max(float(r['opnorm_U']) for r in idx.values()), 'rows', len(idx))
qa = []
for key, r in idx.items():
    U, _ = load_U(key)
    Ea = np.array([float(x) for x in r['Ea'].split(';')]); Eb = np.array([float(x) for x in r['Eb'].split(';')])
    top = min(Ea.max(), Eb.max())
    keep = Ea <= top - 1e-6
    capt = np.sum(U * U, axis=1)
    near = [np.min(np.abs(Eb - e)) for e in Ea]
    qa.append(dict(key=key, sa=r['sa'], sb=r['sb'], block=f"s{r['a']}_s{r['b']}_L{r['L']}", kind=r['kind'], na=int(r['na']), nb=int(r['nb']), n_common=int(keep.sum()), E_top_common=top,
                   worst_tail_common=float(1 - capt[keep].min()) if keep.any() else '', median_tail_common=float(np.median(1 - capt[keep])) if keep.any() else '',
                   max_dE_common=float(np.max(np.array(near)[keep])) if keep.any() else '', E_worst=float(Ea[keep][np.argmin(capt[keep])]) if keep.any() else ''))
dump('overlap_qa_by_block.csv', qa)
for r in qa:
    if r['kind'] == 'block':
        print(f"{r['sa']:9s}{r['sb']:4s}{r['block']:10s} n_common={r['n_common']:4d} worst_tail={r['worst_tail_common']:.2e} med={r['median_tail_common']:.1e} max_dE={r['max_dE_common']:.1e}")

qs = {(q['label'], q['setting']): q for q in csv.DictReader((HERE / 'q_list.tsv').open(encoding='utf8'), delimiter='\t')}
Z = np.load(PR / 'primary_subspaces_and_modes.npz')
labels = sorted({k[0] for k in qs}); xrows = []
for lab in labels:
    for sa, sb in PAIRS:
        if (lab, sa) not in qs or (lab, sb) not in qs:
            continue
        qa_, qb_ = qs[(lab, sa)], qs[(lab, sb)]
        key = f"{sa}__{sb}__{qa_['block']}_block"
        if key not in idx:
            continue
        U, r = load_U(key)
        ia = np.array([int(x) - 1 for x in qa_['ids'].split(',')]); ib = np.array([int(x) - 1 for x in qb_['ids'].split(',')])
        ca = np.array([float(x) for x in qa_['coeffs'].split(',')]); cb = np.array([float(x) for x in qb_['coeffs'].split(',')])
        va = np.zeros(U.shape[0]); va[ia] = ca; vb = np.zeros(U.shape[1]); vb[ib] = cb
        ov = float(abs(va @ U @ vb)); capt = float(np.sum((va @ U) ** 2))
        s = np.linalg.svd(U[np.ix_(ia, ib)], compute_uv=False) if len(ia) > 1 or len(ib) > 1 else np.array([abs(U[ia[0], ib[0]])])
        row = dict(label=lab, role=qa_['role'], block=qa_['block'], sa=sa, sb=sb, Delta_a=float(qa_['Delta']), Delta_b=float(qb_['Delta']), n_a=len(ia), n_b=len(ib),
                   q_overlap=ov, q_tail=1 - ov * ov, capture_in_window_b=capt, cluster_sv_min=float(s.min()), cluster_tail=float(1 - s.min() ** 2))
        if qa_['role'] != 'descendant_control':
            pre = f"{qa_['block']}_C{qa_['C2']}_X{qa_['X']}_P{qa_['P']}"
            Qa, Qb = Z[f'{sa}_{pre}_mid_Q'], Z[f'{sb}_{pre}_mid_Q']
            ja, jb = Z[f'{sa}_{pre}_mid_ids'], Z[f'{sb}_{pre}_mid_ids']
            sQ = np.linalg.svd(Qa.T @ U[np.ix_(ja, jb)] @ Qb, compute_uv=False)
            row.update(nQ_a=Qa.shape[1], nQ_b=Qb.shape[1], Q_sv_min=float(sQ.min()), Q_angle_max_deg=float(np.degrees(np.arccos(min(1, sQ.min())))))
        else:
            row.update(nQ_a='', nQ_b='', Q_sv_min='', Q_angle_max_deg='')
        xrows.append(row)
dump('cross_window_q_overlap.csv', xrows)
print('\n== cross-window q overlaps')
print(f"{'label':26s}{'pair':14s}{'dDelta':>10s}{'|<qa|qb>|':>11s}{'1-ov2':>10s}{'capt_b':>9s}{'clu_tail':>10s}{'nQ':>7s}{'Q_ang':>8s}")
for r in sorted(xrows, key=lambda r: (r['role'], r['label'])):
    nq = f"{r['nQ_a']}/{r['nQ_b']}" if r['nQ_a'] != '' else ''
    ang = f"{r['Q_angle_max_deg']:.3f}" if r['nQ_a'] != '' else ''
    print(f"{r['label']:26s}{r['sa'] + '>' + r['sb']:14s}{r['Delta_b'] - r['Delta_a']:10.2e}{r['q_overlap']:11.6f}{r['q_tail']:10.2e}{r['capture_in_window_b']:9.5f}{r['cluster_tail']:10.2e}{nq:>7s}{ang:>8s}")

(OUT / 'MANIFEST.json').write_text(json.dumps(dict(script_sha=sha(Path(__file__)), q_list_sha=sha(HERE / 'q_list.tsv'), tar_sha=sha(F / 'n10f_5904.tar'), numpy=np.__version__, scope='N10F03/F05 local analysis; no family classification'), indent=1), encoding='utf8')
