"""Markdown tables for the o5cc v0.0.12 report from analysis_summary.json.
usage: python make_tables.py REPORT_DIR  -> REPORT_DIR/tables.md"""
import json, sys
from pathlib import Path

out = Path(sys.argv[1]); A = json.load(open(out / 'analysis_summary.json'))
V0011 = {5: ((0.1295, -0.0775), 0.03903), 6: ((0.1445, -0.08125), 0.04262), 7: ((0.152, -0.08375), 0.04532), 8: ((0.157, -0.085), 0.04650)}
runs = sorted(A.values(), key=lambda v: v['N'])
f = lambda x, d=4: '—' if x is None else f'{x:.{d}f}'
L = ['## 表 1：运行与证书', '',
     '| N | 点数 | 过证书 | 身份门通过/总数 | 双 G3 抽查最大差 | 目标函数移植偏差 | 真空非扇区基态 |', '|---|---:|---:|---:|---:|---:|---:|']
for v in runs:
    L.append(f"| {v['N']} | {v['points']} | {v['certified_points']} | {v['identity_gate_pass']}/{v['identity_gate_total']} | "
             f"{v['spot_g3_max_abs_difference']:.1e} | {v['objective_port_max_deviation']:.1e} | {len(v['vacuum_not_sector_ground'])} |")
L += ['', '## 表 2：二维网格最小值（Q_protected，最低能量候选）与 v0.0.11 对比', '',
      '| N | 网格 | U1* | h1* | Q | cost_full | α | Δφ | ΔS | ΔT2 | ΔJ | Δ_T | Tcc F | v0.0.11 点 | v0.0.11 Q |', '|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|']
for v in runs:
    for g in ('coarse', 'fine'):
        m = v['grids'][g]['grid_min_lowest']; d = m['dimensions']; o = V0011[v['N']]
        L.append(f"| {v['N']} | {g} | {m['U1']:g} | {m['h1']:g} | {f(m['Q_protected'])} | {f(m['cost_full'])} | {f(m['alpha'], 2)} | "
                 f"{f(d['phi'], 3)} | {f(d['S'], 3)} | {f(d['T2'], 3)} | {f(d['J'], 3)} | {f(d['stress'], 3)} | {f(m['tcc_F'], 3)} | ({o[0][0]}, {o[0][1]}) | {f(o[1])} |")
L += ['', '## 表 3：交叉（选中态与相邻点重叠 < 0.9 的边数）', '',
      '| N | 网格 | 边数 | ' + ' | '.join(runs[0]['grids']['coarse']['crossing_edges_per_channel']) + ' | 最低≠追踪分支的点 | 目标函数无效点 |',
      '|---|---|---:|' + '---:|' * 9 + '---:|---:|']
for v in runs:
    for g in ('coarse', 'fine'):
        G = v['grids'][g]
        L.append(f"| {v['N']} | {g} | {G['edges']} | " + ' | '.join(str(x) for x in G['crossing_edges_per_channel'].values()) +
                 f" | {G['points_where_lowest_differs_from_followed']} | {G['invalid_gaps']} |")
L += ['', '## 表 4：一维固定 U1，只调 h1', '']
for v in runs:
    L += [f"### N={v['N']}", '', '| U1 | Q 最小处 h1 | min Q | cost_full | ΔS | ΔJ | Δ_T | Tcc 根 h1 | 根处 Q | 根处 ΔS | 根验收 | 扫描身份断点 |',
          '|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|']
    for t in v['lines']:
        q = t['Q_global_min_on_line']; r = t['tcc_roots'][0] if t['tcc_roots'] else None
        L.append(f"| {t['U1']:g} | {f(q['h1'], 5)} | {f(q['Q_protected'])} | {f(q['cost_full'])} | {f(q['dimensions']['S'], 3)} | {f(q['dimensions']['J'], 3)} | "
                 f"{f(q['dimensions']['stress'], 3)} | {f(r and r['h1'], 5)} | {f(r and r['Q_protected'])} | {f(r and r['dimensions'] and r['dimensions']['S'], 3)} | "
                 f"{'是' if r and r['accepted'] else ('否' if r else '无根')}{'' if len(t['tcc_roots']) <= 1 else f' (共{len(t["tcc_roots"])}个根)'} | {len(t['scan_identity_breaks_h1'])} |")
    L.append('')
(out / 'tables.md').write_text('\n'.join(L) + '\n', encoding='utf-8')
print(out / 'tables.md')
