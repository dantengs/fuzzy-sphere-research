"""T4 OPE coefficients from existing fuzzy-sphere full-Q / Stage B matrix elements (no new eigen-solves).

Conventions: 01_derivation_SEALED.md.  CG factors: cg_check.py (imported, re-verified on import).
Inputs (read-only): integer (0,0) sector rows of fullQ xy_blocks_raw.csv (N5-12), half (1/2,1/2) rows of
Stage B xy_blocks_raw.csv (N5-11 production, N12 prelim81).
Outputs: results/*.csv and printed tables.  Fails fast on any missing state or broken consistency gate.
"""
import math, pathlib, sys, itertools
import numpy as np, pandas as pd

HERE = pathlib.Path(__file__).parent
ROOT = pathlib.Path(r"X:/research/DQCP_vstmixing/dqcp-vst-mixing-data/fuzzy_sphere/raw/tcc_production")
INT = {N: ROOT / f"N{N:02d}/Tcc_XY_Missing_20261017/fullQ/N{N}/xy_blocks_raw.csv" for N in range(5, 12)}
INT[12] = ROOT / "N12/Tcc_v0.0.1_20261011/results/fullQ_mainchain_20261028/N12/xy_blocks_raw.csv"
HALF = {N: ROOT / f"N{N:02d}/Tcc_XY_Missing_20261017/stageB/half/N{N}/xy_blocks_raw.csv" for N in range(5, 11)}
HALF[11] = pathlib.Path(r"X:/research/DQCP_vstmixing/dqcp-vst-mixing-data/fuzzy_sphere/raw/replay_v055/stageb_production_rows_20261023/half/N11/xy_blocks_raw.csv")
HALF[12] = pathlib.Path(r"X:/research/fuzzy sphere/DQCP/phiphiJ_N12_data_20261106/stageB_prelim81/xy_blocks_raw.csv")

sys.path.insert(0, str(HERE))
import cg_check as cg  # runs the three-route CG check; exits on failure

dim = cg.dim
fac = {(r[0], r[1], r[2]): r[7] for r in cg.rows}     # lambda_boot = r * fac
BOOT = dict(svv=0.29345, ttt15=1.25670, ttt23=1.26169, stt15=0.68194, stt23=0.68379, sss=0.28038, ttt4_23=1.19393)


# ---------------- half-sector CG prediction kappa_X = <X,(1/2,1/2)|G|X,(1/2,1/2)> / <X,0|G|X,0> ----------------
def kappa(l):
    B = cg.basis[l]; D = dim[l]
    # SO(4) Casimir (generators not touching the zonal axis)
    c4 = np.zeros((D, D))
    for (a, b), g in zip(itertools.combinations(range(cg.n), 2), cg.gens[l]):
        if cg.AX not in (a, b):
            c4 -= 0.5 * g @ g
    ev, U = np.linalg.eigh(c4)
    P = U[:, np.abs(ev - 1.5) < 1e-8]
    assert P.shape[1] == 4, (l, P.shape)
    # matrix of the zonal T component inside rep l, from the natural (l,2,l) contraction
    pat = {1: 'i,j,ij->', 2: 'ij,jk,ki->', 4: 'ijkm,ijkn,mn->'}[l]
    a, b, c = pat.split('->')[0].split(',')
    eG = cg.as_tensor(cg.zonal[2], 2)
    Bt = np.stack([cg.as_tensor(B[:, k], l) for k in range(D)])
    pat_full = {1: 'Xi,ij,Yj->XY', 2: 'Xij,jk,Yki->XY', 4: 'Xijkm,mn,Yijkn->XY'}[l]
    M = np.einsum(pat_full, Bt, eG, Bt)
    e0 = B.T @ cg.zonal[l]
    return float(np.trace(P.T @ M @ P) / 4 / (e0 @ M @ e0))


KAPPA = {l: kappa(l) for l in (2, 4)}
print("half/zonal CG ratio kappa:", KAPPA)


def table(path, sector=None):
    d = pd.read_csv(path)
    if sector is not None:
        d = d[d.sector == sector]
    key = {}
    for r in d.itertuples(index=False):
        k = (r.insertion, int(r.rank), r.X_label, r.Z_label)
        if k in key:
            raise RuntimeError(f"duplicate row {k} in {path}")
        key[k] = (r.me_1, r.me_2)
    return d, key


def pick(d, c2, k, rank=0, side='X'):
    s = d[(d['rank'] == rank) & (d[f'{side}_C2'] == c2)][[f'{side}_label', f'{side}_Delta', f'{side}_K2']].drop_duplicates()
    s = s.sort_values(f'{side}_Delta')
    if len(s) <= k:
        raise RuntimeError(f"no C2={c2} state #{k} (rank {rank}, {side})")
    r = s.iloc[k]
    return r.iloc[0], float(r.iloc[1]), float(r.iloc[2])


def integer(N):
    d, M = table(INT[N], 's0_s0')
    lab = {}
    for name, c2, k in [('vac', 0, 0), ('S', 0, 1), ('v', 2, 0), ('T', 5, 0), ('Tp', 5, 1), ('T4', 14, 0)]:
        lab[name] = pick(d, c2, k)
    stress = pick(d, 0, 0, rank=2, side='Z')
    if abs(stress[1] - 3) > 0.2:
        raise RuntimeError(f"N{N}: rank-2 C2=0 lowest target Delta={stress[1]} is not the stress tensor")
    L = {k: v[0] for k, v in lab.items()}

    def me(ins, Z, X, rank=0):
        return M[(ins, rank, L[X] if X in L else X, L[Z] if Z in L else Z)]

    g = lambda Z, X: me('gamma2', Z, X)[0]
    q = lambda Z, X: sum(me('tensorG', Z, X))              # rank 0: me_1 + (-1)^0 me_2
    out = dict(N=N, **{f'Delta_{k}': v[1] for k, v in lab.items()}, **{f'K2_{k}': v[2] for k, v in lab.items()})
    # --- Gamma^2 anchors (phi phase cancels) ---
    nv = g('v', 'vac')
    r_vvt = g('T', 'v') / nv; sT = math.copysign(1, r_vvt)
    r_vvs = g('S', 'v') / nv; sS = math.copysign(1, r_vvs)
    out['herm_gamma2_vT'] = abs(g('T', 'v') - g('v', 'T')) / abs(g('T', 'v'))
    # --- singlet insertion, stress-null calibration ---
    st = M[('singlet', 2, L['vac'], stress[0])]
    beta = (st[1], -st[0])
    O = lambda Z, X, b=beta: b[0] * me('singlet', Z, X)[0] + b[1] * me('singlet', Z, X)[1]
    variants = {'cal': beta, 'B1': (1.0, 0.0), 'B2': (0.0, 1.0)}
    for vn, b in variants.items():
        v0 = O('vac', 'vac', b); zs = sS * O('S', 'vac', b)
        for X, nm in [('v', 'svv'), ('S', 'sss'), ('T', 'stt'), ('T4', 't4t4s'), ('Tp', 'tptps')]:
            out[f'{nm}_{vn}'] = (O(X, X, b) - v0) / zs
    # selection rule: a singlet cannot connect T and T4 (each part separately)
    out['sel_singlet_T4T'] = max(abs(me('singlet', 'T4', 'T')[c]) / abs(me('singlet', 'T', 'T')[c] - me('singlet', 'vac', 'vac')[c]) for c in (0, 1))
    # --- tensor insertion ---
    ZT = sT * q('T', 'vac')
    out['ttt'] = q('T', 'T') / ZT
    out['t4t4t'] = q('T4', 'T4') / ZT
    out['ttt4_abs'] = abs(q('T4', 'T') / ZT)
    out['herm_tensor_T4T'] = abs(q('T4', 'T') - q('T', 'T4')) / abs(q('T4', 'T'))
    out['stt_tensor'] = sS * sT * q('S', 'T') / ZT
    out['tensor_vac_forbidden'] = abs(q('vac', 'vac')) / abs(ZT)
    out['tensor_S_forbidden'] = abs(q('S', 'S')) / abs(ZT)
    out['vvt'] = abs(r_vvt)
    out['vvs_gamma2'] = abs(r_vvs)
    # --- bootstrap convention ---
    b = {}
    b['vvt'] = out['vvt'] * fac[(1, 1, 2)]
    b['svv'] = out['svv_cal'] * fac[(1, 1, 0)]
    b['svv_gamma2'] = out['vvs_gamma2'] * fac[(1, 1, 0)]
    b['sss'] = out['sss_cal'] * fac[(0, 0, 0)] if (0, 0, 0) in fac else out['sss_cal']
    b['stt'] = out['stt_cal'] * fac[(2, 2, 0)]
    b['stt_tensor'] = out['stt_tensor'] * fac[(2, 2, 0)]
    b['ttt'] = out['ttt'] * fac[(2, 2, 2)]
    b['t4t4s'] = out['t4t4s_cal'] * fac[(4, 4, 0)]
    b['t4t4t'] = out['t4t4t'] * fac[(4, 4, 2)]
    b['ttt4'] = out['ttt4_abs'] * fac[(2, 2, 4)]
    for k, v in b.items():
        out[f'boot_{k}'] = v
        out[f'boot_{k}_over_vvt'] = v / b['vvt']
    # ratios (FS systematic partly cancels)
    for vn in variants:
        out[f'R_S_{vn}'] = out[f't4t4s_{vn}'] / out[f'stt_{vn}']
    out['R_T'] = b['t4t4t'] / b['ttt']
    out['R_ttt4_over_ttt'] = b['ttt4'] / b['ttt']
    # values needed by the half-sector check
    out['_int'] = dict(q_TT=q('T', 'T') / ZT, q_T4T4=q('T4', 'T4') / ZT, O_T=O('T', 'T'), O_T4=O('T4', 'T4'),
                      O_v=O('v', 'v'), parts={X: me('singlet', X, X) for X in ('v', 'T', 'T4')}, E=(lab['T'][1], lab['T4'][1], lab['v'][1]), beta=beta, ZT=ZT)
    return out


def half_check(N, I):
    d, M = table(HALF[N])
    lab = {}
    for name, c2 in [('v', 2), ('T', 5), ('T4', 14)]:
        lab[name] = pick(d, c2, 0)
    q = lambda X: sum(M[('tensorG', 0, lab[X][0], lab[X][0])])
    O = lambda X: I['beta'][0] * M[('singlet', 0, lab[X][0], lab[X][0])][0] + I['beta'][1] * M[('singlet', 0, lab[X][0], lab[X][0])][1]
    res = dict(N=N,
               dDelta_T=lab['T'][1] - I['E'][0], dDelta_T4=lab['T4'][1] - I['E'][1],
               tensor_T_half_over_int=q('T') / I['ZT'] / I['q_TT'], kappa_T=KAPPA[2],
               tensor_T4_half_over_int=q('T4') / I['ZT'] / I['q_T4T4'], kappa_T4=KAPPA[4],
               singlet_T_half_minus_int=O('T') - I['O_T'], singlet_T4_half_minus_int=O('T4') - I['O_T4'],
               singlet_v_half_minus_int=O('v') - I['O_v'], singlet_scale=abs(I['O_T']))
    for X in ('v', 'T', 'T4'):
        hp = M[('singlet', 0, lab[X][0], lab[X][0])]
        for c in (0, 1):
            res[f'part{c+1}_{X}_half_over_int'] = hp[c] / I['parts'][X][c]
    return res


rows, hrows = [], []
for N in range(5, 13):
    o = integer(N)
    I = o.pop('_int')
    rows.append(o)
    if N in HALF and HALF[N].exists():
        hrows.append(half_check(N, I))
R = pd.DataFrame(rows).set_index('N')
H = pd.DataFrame(hrows).set_index('N')
(HERE / 'results').mkdir(exist_ok=True)
R.to_csv(HERE / 'results/integer_sector_all.csv')
H.to_csv(HERE / 'results/half_sector_check.csv')
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
print("\n== states (Delta, K2) ==")
print(R[[c for c in R.columns if c.startswith('Delta_') or c.startswith('K2_')]].round(4))
print("\n== gates ==")
print(R[['herm_gamma2_vT', 'sel_singlet_T4T', 'herm_tensor_T4T', 'tensor_vac_forbidden', 'tensor_S_forbidden']].map(lambda x: f'{x:.1e}'))
print("\n== half-sector check (tensor ratio must equal kappa; singlet differences must vanish) ==")
print(H.T)
print("\n== bootstrap convention, divided by lambda_vvt ==")
cols = ['boot_vvt'] + [f'boot_{k}_over_vvt' for k in ['svv', 'svv_gamma2', 'sss', 'stt', 'stt_tensor', 'ttt', 'ttt4', 't4t4s', 't4t4t']]
print(R[cols].round(5))
print("bootstrap:", BOOT)
print("\n== singlet calibration variants (raw lambda_XXS, boot = raw) ==")
print(R[[c for c in R.columns if c.split('_')[0] in ('svv', 'sss', 'stt', 't4t4s', 'tptps')]].round(5))
print("\n== ratios ==")
print(R[['R_S_cal', 'R_S_B1', 'R_S_B2', 'R_T', 'R_ttt4_over_ttt']].round(5))
