"""1/N extrapolations of the FS ratios and GFF (mean-field) reference values in the bootstrap convention.

GFF of a unit vector field phi: O_A = A.phi^l / sqrt(l!) (A unit symmetric traceless), S = phi.phi/sqrt(10).
<O_A O_B O_C> = sqrt(lA! lB! lC!)/(kAB! kBC! kCA!) * contr(A,B,C), contr = |contr| * t (t unit invariant)
=> lambda_sym = sqrt(lA! lB! lC!)/(k!k!k!) * |contr|;  lambda_boot = lambda_sym (dA dB dC)^(-1/4).
Singlet S: lambda_boot(A A S) = 2 l / sqrt(10)  (derivation in 02_results.md section 3).
"""
import math, pathlib, sys
import numpy as np, pandas as pd

HERE = pathlib.Path(__file__).parent
sys.path.insert(0, str(HERE))
import cg_check as cg

dim = cg.dim


def contr_norm(lx, ly, lz):
    pat = cg.CONTRACT[(lx, ly, lz)]
    a, b, c = pat.split('->')[0].split(',')
    st = lambda l: np.stack([cg.as_tensor(cg.basis[l][:, k], l) for k in range(dim[l])])
    return float(np.linalg.norm(np.einsum(f'X{a},Y{b},Z{c}->XYZ', st(lx), st(ly), st(lz))))


def gff_boot(lx, ly, lz):
    kxy, kyz, kzx = (lx + ly - lz) // 2, (ly + lz - lx) // 2, (lz + lx - ly) // 2
    lam = math.sqrt(math.factorial(lx) * math.factorial(ly) * math.factorial(lz)) / (
        math.factorial(kxy) * math.factorial(kyz) * math.factorial(kzx)) * contr_norm(lx, ly, lz)
    return lam / (dim[lx] * dim[ly] * dim[lz]) ** 0.25


G = {'vvt': gff_boot(1, 1, 2), 'ttt': gff_boot(2, 2, 2), 'ttt4': gff_boot(2, 2, 4), 't4t4t': gff_boot(4, 4, 2),
     't4t4t4': gff_boot(4, 4, 4), 'svv': 2 / math.sqrt(10), 'stt': 4 / math.sqrt(10), 't4t4s': 8 / math.sqrt(10)}
print("GFF (bootstrap convention, absolute):", {k: round(v, 6) for k, v in G.items()})
gr = {k: v / G['vvt'] for k, v in G.items()}
print("GFF / lambda_vvt:", {k: round(v, 6) for k, v in gr.items()})
print("GFF ratios: R_S=%.6f R_T=%.6f ttt4/ttt=%.6f t4t4t4/ttt=%.6f t4t4t4/t4t4t=%.6f" % (
    G['t4t4s'] / G['stt'], G['t4t4t'] / G['ttt'], G['ttt4'] / G['ttt'], G['t4t4t4'] / G['ttt'], G['t4t4t4'] / G['t4t4t']))

R = pd.read_csv(HERE / 'results/integer_sector_all.csv').set_index('N')
Q = {
    'vvt_abs': R['boot_vvt'],
    'svv': R['boot_svv_over_vvt'], 'sss': R['boot_sss_over_vvt'], 'stt': R['boot_stt_over_vvt'],
    'stt_tensor': R['boot_stt_tensor_over_vvt'], 'ttt': R['boot_ttt_over_vvt'], 'ttt4': R['boot_ttt4_over_vvt'],
    't4t4s': R['boot_t4t4s_over_vvt'], 't4t4t': R['boot_t4t4t_over_vvt'],
    'R_S_cal': R['R_S_cal'], 'R_S_B1': R['R_S_B1'], 'R_S_B2': R['R_S_B2'], 'R_T': R['R_T'], 'ttt4/ttt': R['R_ttt4_over_ttt'],
}


def fit(y, Ns, deg):
    x = 1 / np.array(Ns, float)
    c = np.polyfit(x, y.loc[Ns].values, deg)
    return float(np.polyval(c, 0.0))


rows = []
for k, y in Q.items():
    r = dict(q=k, N10=y[10], N11=y[11], N12=y[12],
             lin_10_12=fit(y, [10, 11, 12], 1), lin_11_12=fit(y, [11, 12], 1),
             quad_8_12=fit(y, [8, 9, 10, 11, 12], 2), quad_10_12=fit(y, [10, 11, 12], 2))
    ex = [r['lin_10_12'], r['quad_8_12'], r['quad_10_12']]
    r['extrap_mid'] = float(np.median(ex)); r['extrap_spread'] = float(max(ex) - min(ex))
    rows.append(r)
X = pd.DataFrame(rows).set_index('q')
X.to_csv(HERE / 'results/extrapolation.csv')
pd.set_option('display.width', 250)
print(X.round(4))
pd.DataFrame([{'q': k, 'gff_boot_abs': v, 'gff_over_vvt': gr[k]} for k, v in G.items()]).to_csv(HERE / 'results/gff_reference.csv', index=False)
