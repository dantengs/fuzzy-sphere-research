"""Tables for calib.jl runs with the alpha_desc control (calib2_nN).  usage: python calib2_tables.py RESULT_ROOT OUT.md"""
import json, sys
from pathlib import Path

root = Path(sys.argv[1]); R = {}
for n in range(5, 12):
    f = root / f'calib2_n{n}' / 'calib_summary.json'
    if f.exists(): R[n] = json.load(open(f))
LAB = {'a': '(a) α_prot', 'desc': '对照 α_desc'}
L = ['### 表 1：两个根（维数用各自的 α 定标；括号内为 α_prot 定标）', '',
     '| N | 判据 | U1* | h1* | α_prot | α_desc | Q | Δφ | ΔS | ΔT2 | ΔJ | Δ_T | G=2Δ_T/Δ_J−3 | 外层求值 |',
     '|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
for n, S in R.items():
    for lab in ('a', 'desc'):
        if lab not in S['roots']: continue
        s = S['roots'][lab]['solution']; dp = s['dimensions']; dd = s['dimensions_alpha_desc']
        own = dp if lab == 'a' else dd
        cell = lambda k: f"{own[k]:.4f}" if lab == 'a' else f"{dd[k]:.4f} ({dp[k]:.4f})"
        L.append(f"| {n} | {LAB[lab]} | {s['U1']:.6f} | {s['h1']:.6f} | {s['alpha_protected']:.3f} | {s['alpha_desc']:.3f} | {s['Q_protected']:.4f} | "
                 f"{cell('phi')} | {cell('S')} | {cell('T2')} | {cell('J')} | {cell('stress')} | {s['G']:.4f} | {S['roots'][lab]['root']['outer_evaluations']} |")
L += ['', '### 表 2：两根之差（(a) − 对照）', '',
      '| N | ΔU1 | Δh1 | ΔS（都用 α_prot） | ΔS（各用自己的 α） | 对照根 − 父会话网格估计 |', '|---|---:|---:|---:|---:|---:|']
for n, S in R.items():
    if 'root_difference' not in S: continue
    d = S['root_difference']; s = S['roots']['desc']['solution']
    L.append(f"| {n} | {d['dU1_a_minus_desc']:.5f} | {d['dh1_a_minus_desc']:.5f} | {d['dS_alpha_protected_a_minus_desc']:.4f} | "
             f"{d['dS_own_alpha_a_minus_desc']:.4f} | {s['U1'] - s['estimate']:+.4f} |")
L += ['', '### 表 3：解点处谷的坡度（δU1 = 1e-3）', '', '| N | 判据 | dQ/dU1（沿谷） | d²Q/dU1² | dh1*/dU1 | dC/dU1 |', '|---|---|---:|---:|---:|---:|']
for n, S in R.items():
    for lab in ('a', 'desc'):
        if lab not in S['roots']: continue
        v = S['roots'][lab]['valley_slope']
        L.append(f"| {n} | {LAB[lab]} | {v['dQ_dU1_along_valley']:.4f} | {v['d2Q_dU1_2_along_valley']:.3f} | {v['dh1star_dU1']:.4f} | {v['dC_dU1']:.4f} |")
L += ['', '### 表 4：谷的唯一性（整条 h1 线 [−0.25, 0.05]，步长 0.001）：谷底是否全局最小 / 次级极小 Q 与谷底 Q 之比', '']
us = sorted({u['U1'] for S in R.values() for u in S['uniqueness']})
L += ['| N | ' + ' | '.join(f'U1={u:g}' for u in us) + ' |', '|---|' + '---|' * len(us)]
for n, S in R.items():
    m = {u['U1']: u for u in S['uniqueness']}
    cell = lambda u: '—' if u not in m else (('是' if m[u]['valley_is_global_min'] else '否') + ' ' +
                     ('无' if m[u]['secondary_Q_over_valley_Q'] == float('inf') else f"{m[u]['secondary_Q_over_valley_Q']:.2f}"))
    L.append(f"| {n} | " + ' | '.join(cell(u) for u in us) + ' |')
L += ['', '### 表 5：检查', '',
      '| N | 判据 | 过证书（整次运行） | 根处 C 的绝对值 / 括号宽 | 括号端 C | 迭代最小重叠 | 谷路径最小重叠 | 换种子 | 局部交叉边 / 最小重叠 | 双 G3 最大差 | 通过 |',
      '|---|---|---|---|---|---:|---:|---|---|---:|---|']
for n, S in R.items():
    for lab in ('a', 'desc'):
        if lab not in S['roots']: continue
        X = S['roots'][lab]; r = X['root']; b = X['bracket']; lc = X['local_crossings']; a = X['accepted']
        seq = min([x['min_overlap'] for x in r['successive_iterate_continuity_0p95']] or [float('nan')])
        path = min(x['min_overlap'] for x in X['valley_path']['continuity_0p95'])
        L.append(f"| {n} | {LAB[lab]} | {S['certified_points']}/{S['all_points']} | {abs(r['C']):.1e} / {r['bracket_width']:.1e} | "
                 f"{b['C_lo']:+.4f}, {b['C_hi']:+.4f} | {seq:.6f} | {path:.6f} | {'通过' if a['reseed'] else '失败'} | "
                 f"{lc['crossing_edges_0p9']} / {min(lc['min_overlap_per_channel'].values()):.5f} | {X['g3_check']['max_abs_difference']:.1e} | "
                 f"{'是' if all(a.values()) else '否：' + ','.join(k for k, v in a.items() if not v)} |")
Path(sys.argv[2]).write_text('\n'.join(L) + '\n', encoding='utf-8'); print(sys.argv[2])
