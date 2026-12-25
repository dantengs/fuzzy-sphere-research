"""N10F01 local diagnostics on saved small matrices: K2 gap, energy compatibility, saved-window R_K and P image.

Reuses the frozen v0.5.0 kernel and the adapter in run_primary_reanalysis.py. Outputs describe saved windows only.
"""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
import csv, hashlib, json, re, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
RE = HERE.parent / 'N10_blind_window_reanalysis_20261031'
OUT = HERE / 'local_f01'
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(RE / 'frozen_code'))
from blindpd.io import SizeData
from blindpd.kk import block_kk, primary_modes

THR = 0.042169650342858224
OLD = Path('E:/CodeXFiles/fuzzy sphere计算优化/analysis/blind_pd_pipeline/inputs')
src = (RE / 'run_primary_reanalysis.py').read_text(encoding='utf8')
adapter = src[src.index('class SD:'):src.index('parity_records=[]')]
prep = src[src.index('def prepare_sd(tag):'):src.index('def analyse_primary')]
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
rd = lambda p: list(csv.DictReader(p.open(encoding='utf-8-sig')))
par = rd(OLD / 'physics_Nle11_20261023/N10/parity.csv')
cal = json.loads((OLD / 'kk_export_20261021/export/N10/meta.json').read_text(encoding='utf8'))['calibration']
parity_records, prop_checks = [], []
ns = dict(np=np, json=json, re=re, sha=sha, R=RE, cal=cal, par=par, block_kk=block_kk, parity_records=parity_records, prop_checks=prop_checks)
exec(adapter + prep, ns)

SDS = {'OLD_FULL': SizeData(str(OLD / 'kk_export_20261021/export/N10'), str(OLD / 'physics_Nle11_20261023/N10'), 10)}
for tag in ['S0', 'T2', 'W1', 'W2']:
    SDS[tag] = ns['prepare_sd'](tag)
qs = list(csv.DictReader((HERE / 'q_list.tsv').open(encoding='utf8'), delimiter='\t'))
required = lambda L: [1] if L == 0 else [L - 1, L, L + 1]
gap_rows, rk_rows, img_rows = [], [], []

for q in qs:
    sd = SDS[q['setting']]
    a, b, L = map(int, re.findall(r'\d+', q['block']))
    ids = np.array([int(x) - 1 for x in q['ids'].split(',')])
    c = np.array([float(x) for x in q['coeffs'].split(',')])
    blk = block_kk(sd, a, b, L)
    C2 = int(q['C2']); X = int(q['X']); P = int(q['P'])
    E = np.asarray(blk['E']); Dl = sd.delta(E)
    Ebar = float(np.sum(c * c * E[ids])); Dbar = float(sd.delta(Ebar))
    sigma = float(sd.alpha * np.linalg.norm((E[ids] - Ebar) * c))
    assert abs(np.linalg.norm(c) - 1) < 1e-10 and abs(Dbar - float(q['Delta'])) < 1e-7, (q['label'], q['setting'])

    if q['role'] != 'descendant_control':
        ch = next(x for x in blk['channels'] if int(x['C2']) == C2)
        sec = next(s for s in ch['sectors'] if int(s['X']) == X and int(s['P']) == P)
        assert np.array_equal(sec['ids'], ids), (q['label'], q['setting'])
        kap = np.sort(sec['kappa'])
        below = kap[kap <= THR]; above = kap[kap > THR]
        modes, Q = primary_modes(sd, blk, sec, THR)
        others = [m['Delta'] for m in modes if abs(m['Delta'] - Dbar) > 1e-9]
        rest = (np.eye(len(ids)) - Q @ Q.T) @ (sd.alpha * (E[ids] - Ebar) * c)   # (1-Pi_P) D q in the source window
        insec = Dl[ids]
        gap_rows.append(dict(label=q['label'], role=q['role'], setting=q['setting'], block=q['block'], C2=C2, X=X, P=P,
                             Delta_bar=Dbar, sigma_Delta=sigma, q_K2=float(c @ sec['K2'] @ c), n_primary=len(below), n_source=len(kap),
                             kappa_below=float(below.max()) if len(below) else '', kappa_above=float(above.min()) if len(above) else '',
                             log10_gap=float(np.log10(above.min() / max(below.max(), 1e-16))) if len(below) and len(above) else '',
                             nearest_primary_mode_gap=float(np.min(np.abs(np.array(others) - Dbar))) if others else '',
                             nearest_source_level_gap=float(np.min(np.abs(insec - Dbar))),
                             sigma_over_mode_gap=float(sigma / np.min(np.abs(np.array(others) - Dbar))) if others else '',
                             norm_1minusPiP_Dq=float(np.linalg.norm(rest)), weight_nonzero_components=int(np.sum(c * c > 1e-3))))

    Rtot = Ktot = Psave = Gbound = 0.0; guarded = True; missing = []
    for lf in required(L):
        if (a, b, L, lf) not in sd.edges:
            missing.append(lf); continue
        e = sd.edge_arrays(a, b, L, lf)
        Mc = e['M'][:, ids]; tE = e['tE']; sE = e['sE'][ids]; w = (2 * lf + 1) / (2 * L + 1)
        low = tE[:, None] < sE[None, :] - e['atol']; up = tE[:, None] > sE[None, :] + e['atol']
        dD = sd.alpha * (tE[:, None] - sE[None, :]) + 1.0       # exact [D,K] = -K makes this vanish on K entries
        Kq = (Mc * low) @ c; Rq = (Mc * low * dD) @ c; Pq = (Mc * up) @ c
        K2 = float(Kq @ Kq); R2 = float(Rq @ Rq); P2 = float(Pq @ Pq)
        ok = bool(np.all(sE + e['atol'] < e['frontier'])); guarded &= ok
        Ktot += w * K2; Rtot += w * R2; Psave += w * P2
        col = np.sqrt(np.maximum(e['full'][ids], 0))
        Gbound += w * float((np.abs(c) @ col) ** 2)
        rk_rows.append(dict(label=q['label'], role=q['role'], setting=q['setting'], block=q['block'], lf=lf, weight=w, Kq2=K2, RK2=R2, saved_Pq2=P2, guarded=ok))
    img_rows.append(dict(label=q['label'], role=q['role'], setting=q['setting'], block=q['block'], Delta_bar=Dbar, sigma_Delta=sigma,
                         Kq2=Ktot, RK2=Rtot, RK_over_sqrt6D=float(np.sqrt(Rtot / (6 * max(Dbar, 1e-12)))),
                         RK_over_Kq=float(np.sqrt(Rtot / Ktot)) if Ktot > 1e-4 else '',
                         saved_Pq2=Psave, G2_triangle_upper_bound=Gbound, guarded=guarded, missing_lf=';'.join(map(str, missing))))

def dump(name, rows):
    with (OUT / name).open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

dump('local_gap_and_D_compatibility.csv', gap_rows)
dump('saved_window_RK_by_edge.csv', rk_rows)
dump('saved_window_RK_controls.csv', img_rows)
(OUT / 'MANIFEST.json').write_text(json.dumps(dict(script_sha=sha(Path(__file__)), q_list_sha=sha(HERE / 'q_list.tsv'), python=sys.version, numpy=np.__version__,
    scope='saved windows only; not microscopic Pq or full [D,P]', export_meta_sha={t: sha(RE / 'exports' / t / 'N10/meta.json') for t in ['S0', 'T2', 'W1', 'W2']}), indent=1), encoding='utf8')
print('rows', len(gap_rows), len(rk_rows), len(img_rows))
