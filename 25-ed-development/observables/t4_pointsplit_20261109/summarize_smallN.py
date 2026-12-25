"""Small-N summary of the point-split insertions (reads results/values_N*.csv written by g3_values.jl).

All lambdas in the bootstrap convention divided by lambda_vvt (Gamma^2 route), T4 phase fixed by lambda_ttt4(Q_G) > 0.
  R4    = lambda_T4T4T4 / lambda_TTT4, both from the SAME O55 insertion: Z_T4 = <T4|O55|0> cancels.
  RT    = lambda_T4T4T / lambda_TTT,  both from the same O14 insertion (Z_T cancels); compare with the Q_G route.
  route = lambda_TTT4(O55) / lambda_TTT4(Q_G): two lattice routes to one OPE coefficient (-> 1 if both are good proxies).
Run: python summarize_smallN.py -> results/summary_smallN.csv
"""
import glob, pathlib
import pandas as pd

here = pathlib.Path(__file__).parent
df = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(here / 'results' / 'values_N*.csv')))])
df['R4'] = df.t4t4t4 / df.ttt4_O55
df['route_ttt4'] = df.ttt4_O55 / df.ttt4_QG
df['RT_O14'] = df.t4t4t_O14 / df.ttt_O14
df['RT_QG'] = df.t4t4t_QG / df.ttt_QG
df['route_ttt'] = df.ttt_O14 / df.ttt_QG
df['t4t4t4_cal_QG'] = df.R4 * df.ttt4_QG        # R4 x lambda_TTT4 of the Q_G route at the same N
df['t4t4t4_cal_boot'] = df.R4 * 1.17            # R4 x bootstrap-side lambda_TTT4 (initial-value table)
keep = ['l=0', 'l=1', 'l=2', 'l=4', 'K2=Σ [l(l+1)]^2 O_l [local, 4 derivatives]', 'point split θ=π/2', 'point split θ=3π/4',
        'point split θ=π (antipodal)']
out = df[df.kernel.isin(keep)][['N', 'kernel', 'Z_T4_O55', 't4t4t4', 'ttt4_O55', 'ttt4_QG', 'route_ttt4', 'R4', 't4t4t4_cal_QG',
                                't4t4t4_cal_boot', 'ttt_O14', 'ttt_QG', 'route_ttt', 'RT_O14', 'RT_QG', 'vvt_O14']]
out.to_csv(here / 'results' / 'summary_smallN.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
short = {k: k.split(' [')[0].replace('point split ', '').replace(' (antipodal)', '') for k in keep}
for col in ['t4t4t4', 'ttt4_O55', 'route_ttt4', 'R4', 't4t4t4_cal_QG', 'ttt_O14', 'route_ttt', 'RT_O14', 'vvt_O14']:
    t = out.pivot(index='kernel', columns='N', values=col).loc[[k for k in keep if k in set(out.kernel)]]
    t.index = [short[k] for k in t.index]
    print(f'\n{col}'); print(t.round(4).to_string())
q = df.drop_duplicates('N')[['N', 'ttt_QG', 'ttt4_QG', 't4t4t_QG', 'RT_QG']]
print('\nQ_G route (same states):'); print(q.round(4).to_string(index=False))

# markdown tables for 03_pointsplit_results.md
lab = {'l=0': 'l=0', 'l=1': 'l=1', 'l=2': 'l=2', 'l=4': 'l=4', 'K2=Σ [l(l+1)]^2 O_l [local, 4 derivatives]': 'K2 (local)',
       'point split θ=π/2': 'θ=π/2', 'point split θ=3π/4': 'θ=3π/4', 'point split θ=π (antipodal)': 'θ=π'}
md = []
def table(col, title):
    t = out.pivot(index='kernel', columns='N', values=col).loc[[k for k in keep if k in set(out.kernel)]]
    Ns = list(t.columns)
    md.append(f'\n**{title}**\n\n| 核 | ' + ' | '.join(f'N{n}' for n in Ns) + ' |\n|---|' + '---|' * len(Ns))
    for k, row in t.iterrows():
        md.append(f'| {lab[k]} | ' + ' | '.join(f'{v:.3f}' for v in row.values) + ' |')
for col, title in [('t4t4t4', 'λ_T4T4T4 直接比值 ⟨T4|O55|T4⟩/⟨T4|O55|0⟩'), ('route_ttt4', 'λ_TTT4(O55) / λ_TTT4(Q_G)（两条路线之比，好的代理应 →1）'),
                   ('R4', 'R4 = λ_T4T4T4/λ_TTT4（同一 O55 插入，Z_T4 相消）'), ('RT_O14', 'R_T = λ_T4T4T/λ_TTT（O14 插入）'),
                   ('route_ttt', 'λ_TTT(O14) / λ_TTT(Q_G)'), ('vvt_O14', 'λ_vvt(O14)（Γ² 路线归一为 1）')]:
    table(col, title)
md.append('\n**Q_G 路线（同一批态）**\n\n| N | λ_TTT | λ_TTT4 | λ_T4T4T | R_T |\n|---|---|---|---|---|')
for _, r in q.iterrows():
    md.append(f'| {int(r.N)} | {r.ttt_QG:.3f} | {r.ttt4_QG:.3f} | {r.t4t4t_QG:.3f} | {r.RT_QG:.3f} |')
(here / 'results' / 'summary_smallN.md').write_text('\n'.join(md) + '\n', encoding='utf-8')
