import csv, glob
d = r'C:\Users\researcher\AppData\Local\Temp\claude\E--CCFiles-fuzzy-sphere-DQCP\5359e247-bd5e-41ff-99c2-6deb4ac3aec7\scratchpad\tv_rv'
fig3 = {(int(r['N']), round(float(r['g']), 12)): r for r in csv.DictReader(open(r'E:\CodeXFiles\fuzzy sphere计算事务\fig3_m2_submit_20261023\results_all_merged.csv', encoding='utf-8-sig'))}
wide = {(int(r['N']), round(float(r['g']), 12)): r for r in csv.DictReader(open(r'E:\CodeXFiles\fuzzy sphere计算事务\stfig5_results_20261026\stfig5_wide.csv', encoding='utf-8'))}
n6 = {round(float(r['g_V_over_U']), 12): r for r in csv.DictReader(open(r'E:\CodeXFiles\DQCP_vstmixing\merged_compute_plan_20261025_v2\inputs\n6_existing_candidates.csv', encoding='utf-8-sig'))}
rows = []
for f in glob.glob(d + r'\*.csv'):
    rows += list(csv.DictReader(open(f, encoding='utf-8')))
w0 = wphi = 0
print('N  g     dE0(vs merged)  dphi(vs Fig3) | Delta_dJ  Delta_dT-Delta_T | N6: d(dT) d(stress) d(dphi) d(ddphi) d(phi) vs candidates')
for r in sorted(rows, key=lambda r: (int(r['N']), float(r['g']), r['sectors'])):
    n, g = int(r['N']), round(float(r['g']), 12)
    e0 = float(r['E_E0']); W = wide.get((n, g))
    de0 = abs(e0 - float(W['E_E0'])) if W else float('nan'); w0 = max(w0, de0 if de0 == de0 else 0)
    dph = ''
    if int(r['idx_phi']) and (n, g) in fig3:
        x = abs(float(r['E_phi']) - float(fig3[(n, g)]['E_phi'])); wphi = max(wphi, x); dph = f'{x:.1e}'
    ej, et = float(W['E_J']), float(W['E_T'])
    D = lambda e: 2 * (e - e0) / (ej - e0)
    dj = f"{D(float(r['E_dJ'])):.4f}" if int(r['idx_dJ']) else ''
    dt = f"{D(float(r['E_dT'])) - D(et):.4f}" if int(r['idx_dT']) else ''
    extra = ''
    if n == 6 and g in n6:
        c = n6[g]
        for k, col in (('dT', 'E_T14_gradient_candidate'), ('stress', 'Estress'), ('dphi', 'E_v_gradient_candidate'),
                       ('ddphi', 'E_v_second_gradient_candidate'), ('phi', 'E_phi_candidate')):
            extra += f" {abs(float(r['E_' + k]) - float(c[col])):.1e}" if int(r['idx_' + k]) else '    -   '
    print(f"{n} {g:<5} {de0:.1e}          {dph:>8}       | {dj:>8}  {dt:>8} |{extra}  [{r['sectors']}] P(dT,dJ)={r['P_dT']},{r['P_dJ']} Pres_max={float(r['Pres_max']):.0e}")
print('max |dE0| vs merged =', w0, '; max |dphi| vs Fig3 =', wphi)
