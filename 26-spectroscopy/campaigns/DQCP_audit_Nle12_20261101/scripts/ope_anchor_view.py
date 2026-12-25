# 汇总各版本的核心 OPE 数值（φφS、φφT14、φφJ、φφstress）。只取原始（raw）与投影列，不读 paper 列。
import csv, os, re, sys, tomllib
import pandas as pd, numpy as np
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
man = pd.read_csv(A + '/catalog/file_manifest.csv', encoding='utf-8-sig', dtype=str)
man['name'] = man.copy_path.str.rsplit('__', n=1).str[-1]
rows = []
def add(N, g, ch, val, basis, fam, ver, src, note=''):
    rows.append(dict(N=N, g=g, channel=ch, value=val, basis=basis, family=fam, version=ver, source=src, note=note))
# Tcc 标杆
for N in range(5, 13):
    T = f'{A}/data/N{N:02d}/authoritative/cluster/Tcc_v0.0.1_20261011/results/'
    d = {5: 'N5', 6: 'N6', 7: 'N7', 8: 'N8', 9: 'N9', 10: 'N10_L4'}.get(N, f'N{N}')
    oo = 'ope3_20261016' if N <= 10 else 'ope3_20261012'
    nm = pd.read_csv(f'{T}{oo}/{d}/ope3_named.csv')
    for _, r in nm.iterrows():
        add(N, None, r.channel, r.value, r.basis, 'tcc', 'v0.2.7', f'{oo}/{d}/ope3_named.csv')
    run = 'supp_v027_20261016' if N <= 10 else 'supp_v0116_20261012'
    p = f'{T}{run}/N{N}/ope/ope.toml'
    if os.path.exists(p):
        t = tomllib.load(open(p, 'rb'))
        for k, v in t.items():
            if isinstance(v, (int, float)) and k.startswith('f_'):
                add(N, None, k, v, 'ope.toml', 'tcc', 'v0.2.7', f'{run}/N{N}/ope/ope.toml')
# projected_ope.csv (k-projection / zw / beta_vs_zw)
for _, m in man[man.name.isin(['projected_ope.csv', 'projected_ope_n5_n8.csv'])].iterrows():
    df = pd.read_csv(A + '/data/' + m.copy_path)
    df = df[[c for c in df.columns if 'paper' not in c.lower()]]
    for _, r in df.iterrows():
        N = int(r.get('nm', r.get('N', -1))); g = abs(float(r['v0'])) if 'v0' in df.columns else None
        for c in df.columns:
            if c.startswith('f_') or c.startswith('lambda'):
                try: add(N, g, c, float(r[c]), 'projected_ope', m.family, m.version, m.copy_path)
                except Exception: pass
# Zhou 表
for _, m in man[man.name.isin(['final_raw_ope.csv', 'OPE_leading.csv', 'OPE_canonical_component.csv'])].iterrows():
    df = pd.read_csv(A + '/data/' + m.copy_path, encoding='utf-8-sig')
    df = df[[c for c in df.columns if 'paper' not in c.lower()]]
    for _, r in df.iterrows():
        val = r.get('finite_N_magnitude', r.get('finite_N_estimate', r.get('lambda_iso')))
        try: val = float(val)
        except Exception: continue
        ev = r.get('evidence', 'final_raw')
        add(int(r.get('N', 12) if not pd.isna(r.get('N', 12)) else 12), r.get('g'), r.get('channel'), val, ev, m.family, m.version, m.copy_path)
o = pd.DataFrame(rows)
o.to_csv(A + '/compare/ope_anchor_long.csv', index=False, encoding='utf-8-sig')
pd.set_option('display.width', 220, 'display.max_rows', 500, 'display.max_colwidth', 46)
print(o[(o.family != 'tcc')].groupby(['family', 'version', 'N', 'channel', 'basis']).agg(v=('value', 'first'), g=('g', 'first'), n=('value', 'size')).reset_index().to_string())
T = o[(o.family == 'tcc')]
print(T[T.basis.isin(['raw', 'ope.toml'])].pivot_table(index='channel', columns='N', values='value', aggfunc='first').to_string(float_format=lambda x: f'{x:.6f}'))
