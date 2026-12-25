# 通用谱表读取：把各代码版本的能级表统一成 (N,g,block,L,X,C2,E,H_res,C2_res)。
import csv, io, os, re
import numpy as np, pandas as pd
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
REP2C2 = {'1': 0, '5': 2, '10': 3, '14': 5, '30': 9, '35': 6, '35prime': 8, "35'": 8, '35p': 8, '55': 14, '81': 10, '105': 12, '84': 15, '154': 15, '91': 20, '231': 20, 'singlet': 0, 'vector': 2}
ECOL = ('energy', 'E', 'energy_raw', 'E_abs')
def read_table(p, nrows=None):
    sep = '\t' if p.lower().endswith('.tsv') else ','
    return pd.read_csv(p, sep=sep, encoding='utf-8-sig', nrows=nrows, low_memory=False, on_bad_lines='skip')
def pick(cols, *names):
    for n in names:
        if n in cols: return n
    return None
def to_canonical(df, path=''):
    """返回 None 或 canonical DataFrame。只接受同时有 能量、角动量、Casimir/表示 的表。"""
    cols = list(df.columns)
    e = pick(cols, *ECOL)
    if e is None: return None
    L = pick(cols, 'L', 'ell', 'spin', 'l')
    c2 = pick(cols, 'C2', 'c2', 'C2_expectation', 'SO5_c2')
    rep = pick(cols, 'so5_rep', 'rep', 'representation')
    if L is None or (c2 is None and rep is None): return None
    out = pd.DataFrame()
    out['E'] = pd.to_numeric(df[e], errors='coerce')
    out['L'] = pd.to_numeric(df[L], errors='coerce')
    if c2 is not None:
        out['C2'] = pd.to_numeric(df[c2], errors='coerce').round(0)
    else:
        out['C2'] = df[rep].astype(str).map(REP2C2)
    out['sA'] = pd.to_numeric(df[pick(cols, 'sA')], errors='coerce') if 'sA' in cols else np.nan
    out['sB'] = pd.to_numeric(df[pick(cols, 'sB')], errors='coerce') if 'sB' in cols else np.nan
    if 'pair' in cols and 'sA' not in cols:
        m = df['pair'].astype(str).str.extract(r's(\d)_s(\d)')
        out['sA'] = pd.to_numeric(m[0], errors='coerce'); out['sB'] = pd.to_numeric(m[1], errors='coerce')
    if 'block' in cols and 'sA' not in cols:
        m = df['block'].astype(str).str.extract(r's(\d)_s(\d)')
        out['sA'] = pd.to_numeric(m[0], errors='coerce'); out['sB'] = pd.to_numeric(m[1], errors='coerce')
    x = pick(cols, 'X', 'exchange_x')
    out['X'] = pd.to_numeric(df[x], errors='coerce') if x else np.nan
    n = pick(cols, 'N', 'nm', 'norb')
    out['N'] = pd.to_numeric(df[n], errors='coerce') if n else np.nan
    g = pick(cols, 'g', 'v0', 'coupling')
    out['g'] = pd.to_numeric(df[g], errors='coerce').abs() if g else np.nan
    hr = pick(cols, 'H_res', 'H_residual', 'h_residual', 'max_h_residual')
    out['H_res'] = pd.to_numeric(df[hr], errors='coerce') if hr else np.nan
    cr = pick(cols, 'C2_res', 'C2_residual', 'c2_residual')
    out['C2_res'] = pd.to_numeric(df[cr], errors='coerce') if cr else np.nan
    if 'window' in cols: out['window'] = df['window'].astype(str)
    out = out[np.isfinite(out.E) & np.isfinite(out.L) & np.isfinite(out.C2)].copy()
    return out if len(out) else None
def load_reference(N):
    """Tcc 权威谱：spectrum.tsv（块窗口）。"""
    T = f'{A}/data/N{N:02d}/authoritative/cluster/Tcc_v0.0.1_20261011/results/'
    d = 'supp_v027_20261016' if N <= 10 else 'supp_v0116_20261012'
    df = pd.read_csv(f'{T}{d}/N{N}/spectrum.tsv', sep='\t')
    df['C2i'] = df.C2.round().astype(int)
    return df
def g_star(N):
    return {5: 0.8642902899515241, 6: 0.8614354464649371, 7: 0.8715829719358338, 8: 0.8903705662882018, 9: 0.9149510000000001,
            10: 0.9437, 11: 0.9753477137817606, 12: 1.0092383457693275}[N]
