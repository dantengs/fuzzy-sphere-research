"""Markdown tables from calib.jl results.  usage: python calib_tables.py RESULT_ROOT OUT.md"""
import json, sys
from pathlib import Path

root = Path(sys.argv[1]); R = {}
for n in (5, 6, 7, 8):
    f = root / f'calib_n{n}' / 'calib_summary.json'
    if f.exists(): R[n] = json.load(open(f))
g = lambda x, d=4: '—' if x is None else f'{x:.{d}f}'
L = ['### 表 A：解点', '',
     '| N | U1* | h1* | α | Q | cost_full | Δφ | ΔS | ΔT2 | ΔJ | Δ_T | G=2Δ_T/Δ_J−3 |', '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
for n, S in R.items():
    s = S['solution']; d = s['dimensions']
    L.append(f"| {n} | {s['U1']:.6f} | {s['h1']:.6f} | {s['alpha_protected']:.3f} | {g(s['Q_protected'])} | {g(s['cost_full'])} | "
             f"{g(d['phi'], 4)} | {g(d['S'], 4)} | {g(d['T2'], 4)} | {g(d['J'], 4)} | {d['stress']:.7f} | {s['G']:.4f} |")
L += ['', '### 表 B：后裔能差（α 定标）与求解信息', '',
      '| N | α(E∂φ−Eφ) | α(E∂S−ES) | α(E∂T2−ET2) | α(E∂²φ−Eφ) | 外层迭代 | 求值点总数 | 估计 U1（本会话插值） | 差 | 父会话首报估计 | 差 |',
      '|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
for n, S in R.items():
    s = S['solution']; q = s['descendant_gaps_scaled']; e = s['estimates_from_parent'].get('first_message')
    L.append(f"| {n} | {q['dphi']:.4f} | {q['dS']:.4f} | {q['dT2']:.4f} | {q['ddphi']:.4f} | {S['root']['outer_evaluations']} | {S['all_points']} | "
             f"{s['estimate']:.4f} | {s['U1'] - s['estimate']:+.4f} | {e if e is not None else '—'} | {('%+.4f' % (s['U1'] - e)) if e is not None else '—'} |")
L += ['', '### 表 C：解点处谷的平坦度（步长 δU1 = 1e-3）', '',
      '| N | dQ/dU1（沿谷） | dQ/dU1（固定 h1*） | d²Q/dU1²（沿谷） | dh1*/dU1 | dC/dU1 | Q(U1*−δ) | Q(U1*+δ) |', '|---|---:|---:|---:|---:|---:|---:|---:|']
for n, S in R.items():
    v = S['valley_slope']
    L.append(f"| {n} | {v['dQ_dU1_along_valley']:.4f} | {v['dQ_dU1_partial_fixed_h1']:.4f} | {v['d2Q_dU1_2_along_valley']:.3f} | "
             f"{v['dh1star_dU1']:.4f} | {v['dC_dU1']:.4f} | {v['Q_minus']:.6f} | {v['Q_plus']:.6f} |")
L += ['', '### 表 D：检查', '',
      '| N | 过证书 | 根处 C 的绝对值 / 括号宽 | 括号端 C | 相邻迭代最小重叠 | 根与最近外层点 | 谷路径最小重叠 | 换种子 ΔE | 谷底为全局最小 / 次级极小 Q 比（3 条线） | 局部 7×7 交叉边 / 最小重叠 | 双 G3 最大差 | 全部通过 |',
      '|---|---:|---|---|---:|---|---:|---:|---|---|---:|---|']
for n, S in R.items():
    r = S['root']; b = S['bracket']; a = S['accepted']; lc = S['local_crossings']
    seq = min([x['min_overlap'] for x in r['successive_iterate_continuity_0p95']] or [float('nan')])
    path = min(x['min_overlap'] for x in S['valley_path']['continuity_0p95'])
    u = ' / '.join(('是' if x['valley_is_global_min'] else '否') + ' ' + ('无' if x['secondary_Q_over_valley_Q'] == float('inf') else f"{x['secondary_Q_over_valley_Q']:.2f}") for x in S['uniqueness'])
    L.append(f"| {n} | {S['certified_points']}/{S['all_points']} | {abs(r['C']):.1e} / {r['bracket_width']:.1e} | {b['C_lo']:+.4f}, {b['C_hi']:+.4f} | "
             f"{seq:.6f} | {'通过' if r['neighbor_continuity_0p95']['pass'] else '失败'} | {path:.6f} | {S['final_reseed']['energy_difference']:.1e} | "
             f"{u} | {lc['crossing_edges_0p9']} / {min(lc['min_overlap_per_channel'].values()):.5f} | {S['g3_check']['max_abs_difference']:.1e} | "
             f"{'是' if a['all'] else '否：' + ','.join(k for k, v in a.items() if not v)} |")
Path(sys.argv[2]).write_text('\n'.join(L) + '\n', encoding='utf-8'); print(sys.argv[2])
