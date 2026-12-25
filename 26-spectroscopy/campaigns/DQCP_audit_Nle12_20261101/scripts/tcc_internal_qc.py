# Tcc 权威数据的内部一致性：残差、C2 取整、副本能量差、宇称纯度、F、逐阶段代码版本。
import json, os, re, tomllib
import numpy as np, pandas as pd
A = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rows = []; prov = []
for N in range(5, 13):
    U = f'{A}/data/N{N:02d}/unified/'
    s = pd.read_csv(U + 'spectrum_all_copies.csv'); l = pd.read_csv(U + 'levels_dedup.csv'); c = pd.read_csv(U + 'calibration.csv').iloc[0]; p = pd.read_csv(U + 'parity_all_windows.csv')
    km = pd.read_csv(U + 'kk_modes_parity.csv')
    B = f"{A}/data/N{N:02d}/authoritative/cluster/{c.run_dir}/"
    mf = tomllib.load(open(B + 'manifest.toml', 'rb'))
    for k, v in mf.get('stages', {}).items():
        if isinstance(v, dict): prov.append(dict(N=N, stage=k, tcc_version=v.get('tcc_version'), git_commit=str(v.get('git_commit'))[:7], code_tree=str(v.get('code_tree'))[:8]))
    o3 = tomllib.load(open(f"{A}/data/N{N:02d}/authoritative/cluster/{c.ope3_dir}/ope3.toml", 'rb')) if os.path.exists(f"{A}/data/N{N:02d}/authoritative/cluster/{c.ope3_dir}/ope3.toml") else {}
    prov.append(dict(N=N, stage='ope3', tcc_version=None, git_commit=None, code_tree=str(o3.get('code_tree'))[:8]))
    w = s[s.Delta <= 6.25]
    # X=0/±1 每扇区 converged 列记收敛态数，应不小于保存态数
    conv = s.groupby(['block', 'X']).agg(n=('energy', 'size'), c=('converged', 'max'))
    rows.append(dict(N=N, g=c.g, F=c.F, alpha=c.alpha, n_copies=len(s), n_levels=len(l), max_H_res=s.H_res.max(), max_C2_res=s.C2_res.max(), max_H_res_win=w.H_res.max(), max_C2_res_win=w.C2_res.max(),
                     max_C2_int_dev=(s.C2 - s.C2.round()).abs().max(), sectors_conv_lt_saved=int((conv.c < conv.n).sum()), max_copy_dE=l.max_copy_dE.max(), max_parity_res=p.residual.max(),
                     kk_mixed=int((km.P.astype(str).str.lower() == 'mixed').sum()), Z_S_raw=c.Z_S_raw))
R = pd.DataFrame(rows); R.to_csv(A + '/compare/tcc_internal_qc.csv', index=False, encoding='utf-8-sig')
P = pd.DataFrame(prov); P.to_csv(A + '/compare/tcc_stage_provenance.csv', index=False, encoding='utf-8-sig')
pd.set_option('display.width', 220, 'display.max_colwidth', 80)
print(R.to_string(float_format=lambda x: f'{x:.3g}' if abs(x) < 1e-2 else f'{x:.6f}'))
print(P.pivot_table(index='N', columns='stage', values='tcc_version', aggfunc='first').to_string())
print(P.pivot_table(index='N', columns='stage', values='code_tree', aggfunc='first').to_string())
