# 生成 data/INDEX.md：每个 N 有哪些物理量、哪些版本、多少文件。
import os, re, collections
import pandas as pd
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
m = pd.read_csv(A + '/catalog/file_manifest.csv', encoding='utf-8-sig', dtype=str, on_bad_lines='skip')
m['size'] = pd.to_numeric(m['size'], errors='coerce').fillna(0)
m['Nk'] = m.N.where(m.N.str.isdigit().fillna(False), 'multi')
u = pd.read_csv(A + '/catalog/unified_summary.csv')
s = pd.read_csv(A + '/compare/spectrum_final_vs_tcc.csv', low_memory=False)
L = ['# N≤12 数据索引（2026-11-01）\n', '字段说明见 `SCHEMA.md`。这里列每个 N 的来源；逐文件映射见 `../catalog/file_manifest.csv`，逐表比对结果见 `../compare/spectrum_final_vs_tcc.csv`。\n']
L += ['| N | g* | α | 块内态数 | 去重能级 | Δ 上限 | KK 模式行 | fullQ 行 | 副本文件数 | 大小 |', '|---|---|---|---:|---:|---:|---:|---:|---:|---:|']
g = m.groupby('Nk').agg(n=('size', 'size'), s=('size', 'sum'))
for r in u.itertuples():
    x = g.loc[str(r.N)] if str(r.N) in g.index else None
    L.append(f'| {r.N} | {r.g:.10f} | {r.alpha:.6f} | {r.copies} | {r.levels} | {r.Delta_top:.2f} | {r.kk_modes} | {r.fullq_rows} | {int(x.n) if x is not None else 0} | {x.s / 1e6 if x is not None else 0:.0f} MB |')
for k in ('3', '4', 'multi'):
    if k in g.index: L.append(f'| {k} | — | — | — | — | — | — | — | {int(g.loc[k].n)} | {g.loc[k].s / 1e6:.0f} MB |')
L.append('')
for N in ['3', '4'] + [str(i) for i in range(5, 13)] + ['multi']:
    x = m[m.Nk == N]
    if not len(x): continue
    L.append(f'## N = {N}\n')
    L.append('| 代码家族 / 版本 | 物理量（文件数） | 大小 |')
    L.append('|---|---|---:|')
    for (fa, ve), y in x.groupby(['family', 'version'], dropna=False):
        q = y.quantity.value_counts().to_dict()
        L.append(f"| {fa} / {str(ve)[:44]} | {', '.join(f'{k} {v}' for k, v in q.items())} | {y['size'].sum() / 1e6:.1f} MB |")
    L.append('')
open(A + '/data/INDEX.md', 'w', encoding='utf-8').write('\n'.join(L) + '\n')
print(len(L), g.to_string())
