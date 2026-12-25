"""o5cc_v0.0.12 analysis: maps, identity tracking, crossings, 1D lines, cross-N tables.

usage: python analysis.py OUTDIR RESULT_ROOT [RESULT_ROOT ...]
  RESULT_ROOT/<run>/{points.jsonl, scan_summary.json, edges_<grid>.json/.f32}

Identity tracking (per channel, per grid):
  * edge overlaps |<i(U,h)|j(U',h')>| of the lowest kk target states come from scan.jl;
  * an edge is a *crossing edge* of a channel when the selected (lowest) state loses identity:
    min_i |<i|i'>| < 0.9 over the `count` selected states (the o5_v0.0.7 gate value);
  * branch following: breadth-first from the reference point (nearest grid point to the
    v0.0.11 optimum), each step taking the state of maximal overlap with the parent branch state;
    the followed energies give "branch" quantities next to the "lowest" ones; points where the two
    differ are exactly where the lowest-energy rule switched branch.
"""
import json, math, sys
from collections import deque
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'o5_v0.0.7'))
from objective import objective as frozen_objective  # noqa: E402

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402

CH = ['vacuum_S', 'phi', 'T2', 'J', 'stress', 'dphi', 'dS', 'dT2', 'ddphi']
COUNT = {c: (2 if c == 'vacuum_S' else 1) for c in CH}
V0011 = {5: (0.1295, -0.0775), 6: (0.1445, -0.08125), 7: (0.152, -0.08375), 8: (0.157, -0.085)}
GATE = 0.9


def safe_obj(E):
    try:
        return frozen_objective(E)
    except ValueError:
        return None


def energies_from(rec, pick):
    """pick[ch] = tuple of tracked-state indices used for this channel."""
    E = {}
    for c in CH:
        t = rec['channels'][c]['tracked_energies']
        idx = pick[c]
        if any(i is None or i >= len(t) for i in idx):
            return None
        if c == 'vacuum_S':
            E['vacuum'], E['S'] = t[idx[0]], t[idx[1]]
        else:
            E[c] = t[idx[0]]
    return E


def load_run(d):
    d = Path(d)
    rows = [json.loads(l) for l in open(d / 'points.jsonl')]
    summ = json.load(open(d / 'scan_summary.json'))
    grids = {}
    for g in summ.get('grids', []):
        meta = json.load(open(d / f"edges_{g['name']}.json"))
        k, _, nc, ne = meta['shape_fortran_order']
        buf = np.fromfile(d / f"edges_{g['name']}.f32", dtype=np.float32).reshape((ne, nc, k, k))  # C order of [e][c][b][a]
        buf = np.transpose(buf, (0, 1, 3, 2))  # -> [e][c][a][b]
        grids[g['name']] = dict(U=np.array(g['U1']), H=np.array(g['h1']), edges=np.array(meta['edges']),
                                ov=buf, chans=meta['channels'], kk=meta['kk'])
    return rows, summ, grids


class Grid:
    def __init__(self, name, rows, g):
        self.name = name; self.U = g['U']; self.H = g['H']
        self.ci = {c: i for i, c in enumerate(g['chans'])}
        tag = 'grid:' + name
        self.rec = {}
        for r in rows:
            if r['tag'] == tag:
                i = int(np.argmin(abs(self.U - r['U1']))); j = int(np.argmin(abs(self.H - r['h1'])))
                self.rec[(i, j)] = r
        nu, nh = len(self.U), len(self.H)
        assert len(self.rec) == nu * nh, (name, len(self.rec), nu * nh)
        self.edge = {}
        for e, (u1, h1, u2, h2) in enumerate(g['edges']):
            a = (int(np.argmin(abs(self.U - u1))), int(np.argmin(abs(self.H - h1))))
            b = (int(np.argmin(abs(self.U - u2))), int(np.argmin(abs(self.H - h2))))
            self.edge[(a, b)] = g['ov'][e]
        self.shape = (nu, nh)

    def ov(self, a, b, c):
        if (a, b) in self.edge:
            return self.edge[(a, b)][self.ci[c]]
        return self.edge[(b, a)][self.ci[c]].T

    def crossing_edges(self, c):
        out = []
        for (a, b), O in self.edge.items():
            M = O[self.ci[c]]
            if min(M[i, i] for i in range(COUNT[c])) < GATE:
                out.append((a, b, float(min(M[i, i] for i in range(COUNT[c])))))
        return out

    def follow(self, ref):
        """BFS branch following from grid index ref; returns pick[(i,j)][c] and diagnostics."""
        pick = {ref: {c: tuple(range(COUNT[c])) for c in CH}}
        quality = {ref: 1.0}
        q = deque([ref]); nu, nh = self.shape
        while q:
            a = q.popleft()
            for b in ((a[0] + 1, a[1]), (a[0] - 1, a[1]), (a[0], a[1] + 1), (a[0], a[1] - 1)):
                if not (0 <= b[0] < nu and 0 <= b[1] < nh) or b in pick:
                    continue
                pb = {}; worst = 1.0; ok = True
                for c in CH:
                    O = self.ov(a, b, c); idx = []
                    for ia in pick[a][c]:
                        if ia is None:
                            idx.append(None); ok = False; continue
                        j = int(np.nanargmax(O[ia])); v = float(O[ia, j])
                        worst = min(worst, v)
                        idx.append(j if v >= 0.5 else None)
                    pb[c] = tuple(idx)
                pick[b] = pb; quality[b] = worst; q.append(b)
        # consistency on all edges (non-tree edges included)
        bad = 0
        for (a, b) in self.edge:
            for c in CH:
                for ia, ib in zip(pick[a][c], pick[b][c]):
                    if ia is not None and ib is not None and self.ov(a, b, c)[ia, ib] < 0.5:
                        bad += 1
        return pick, quality, bad


GAP_NAMES = ['T-0', 'J-0', 'phi-0', 'S-0', 'T2-0', 'dphi-phi', 'dS-S', 'dT2-T2', 'ddphi-phi']


def gap_list(E):
    e0 = E['vacuum']
    return [E['stress'] - e0, E['J'] - e0, E['phi'] - e0, E['S'] - e0, E['T2'] - e0,
            E['dphi'] - E['phi'], E['dS'] - E['S'], E['dT2'] - E['T2'], E['ddphi'] - E['phi']]


def arrays(G, pick=None):
    nu, nh = G.shape
    keys = ['Q', 'cost_full', 'alpha', 'phi', 'S', 'T2', 'J', 'stress', 'g_dphi', 'g_dS', 'g_dT2', 'g_ddphi', 'F', 'cert', 'valid', 'bad_gap']
    A = {k: np.full((nu, nh), np.nan) for k in keys}
    for (i, j), r in G.rec.items():
        A['cert'][i, j] = 1.0 if r['certified'] else 0.0
        E = r['energies'] if pick is None else energies_from(r, pick[(i, j)])
        if E is None:
            A['valid'][i, j] = 0; continue
        A['F'][i, j] = 2 * (E['stress'] - E['vacuum']) / (E['J'] - E['vacuum']) - 3
        o = safe_obj(E)
        if o is None:
            A['valid'][i, j] = 0
            gaps = gap_list(E)
            A['bad_gap'][i, j] = next(k for k, g in enumerate(gaps) if not g > 0)
            continue
        A['valid'][i, j] = 1
        A['Q'][i, j] = o['Q_protected']; A['cost_full'][i, j] = o['cost_full_target_informed']; A['alpha'][i, j] = o['alpha_protected']
        for k in ('phi', 'S', 'T2', 'J', 'stress'):
            A[k][i, j] = o['dimensions'][k]
        ap = o['alpha_protected']
        A['g_dphi'][i, j] = ap * (E['dphi'] - E['phi']); A['g_dS'][i, j] = ap * (E['dS'] - E['S'])
        A['g_dT2'][i, j] = ap * (E['dT2'] - E['T2']); A['g_ddphi'][i, j] = ap * (E['ddphi'] - E['phi'])
    return A


PANELS = [('Q', r'$Q_{\rm protected}$', 'viridis_r'), ('cost_full', 'cost_full', 'viridis_r'), ('alpha', r'$\alpha$', 'cividis'),
          ('F', r'Tcc $F=2\Delta E_T/\Delta E_J-3$', 'RdBu_r'),
          ('phi', r'$\Delta_\phi$', 'magma'), ('S', r'$\Delta_S$', 'magma'), ('T2', r'$\Delta_{T2}$', 'magma'), ('J', r'$\Delta_J$', 'magma'),
          ('stress', r'$\Delta_T$', 'magma'), ('g_dphi', r'$\alpha(E_{\partial\phi}-E_\phi)$', 'PuOr'), ('g_dS', r'$\alpha(E_{\partial S}-E_S)$', 'PuOr'),
          ('g_dT2', r'$\alpha(E_{\partial T2}-E_{T2})$', 'PuOr'), ('g_ddphi', r'$\alpha(E_{\partial^2\phi}-E_\phi)$', 'PuOr')]
CLIM = {'Q': (0, 0.3), 'cost_full': (0, 0.4), 'F': (-1, 1), 'phi': (0.3, 0.8), 'S': (0.8, 2.4), 'T2': (0.8, 1.8), 'J': (1.6, 2.4),
        'stress': (2.4, 3.6), 'g_dphi': (0.6, 1.4), 'g_dS': (0.6, 1.4), 'g_dT2': (0.6, 1.4), 'g_ddphi': (1.4, 2.6)}


def extent(G):
    dU = G.U[1] - G.U[0]; dH = G.H[1] - G.H[0]
    return [G.U[0] - dU / 2, G.U[-1] + dU / 2, G.H[0] - dH / 2, G.H[-1] + dH / 2]


def crossing_segments(G, c):
    segs = []
    dU = G.U[1] - G.U[0]; dH = G.H[1] - G.H[0]
    for a, b, v in G.crossing_edges(c):
        um = (G.U[a[0]] + G.U[b[0]]) / 2; hm = (G.H[a[1]] + G.H[b[1]]) / 2
        if a[0] != b[0]:  # edge along U: draw the dual (vertical) segment
            segs.append([(um, hm - dH / 2), (um, hm + dH / 2)])
        else:
            segs.append([(um - dU / 2, hm), (um + dU / 2, hm)])
    return segs


def plot_maps(N, G, A, path, title, ref=None, best=None):
    fig, axs = plt.subplots(4, 4, figsize=(19, 17), constrained_layout=True)
    ext = extent(G)
    allsegs = []
    for c in CH:
        allsegs += crossing_segments(G, c)
    for ax, (k, lab, cmap) in zip(axs.flat, PANELS):
        Z = np.ma.masked_invalid(A[k]).T
        sel = A[k][(A['Q'] < 0.2) & np.isfinite(A[k])]
        if k in ('Q', 'cost_full', 'F') or sel.size < 10:
            lo, hi = CLIM.get(k, (np.nanmin(A[k]), np.nanmax(A[k])))
        else:
            lo, hi = np.percentile(sel, [1, 99]); pad = 0.05 * (hi - lo); lo, hi = lo - pad, hi + pad
        im = ax.imshow(Z, origin='lower', extent=ext, aspect='auto', cmap=cmap, vmin=lo, vmax=hi, interpolation='nearest')
        fig.colorbar(im, ax=ax, shrink=0.85)
        try:
            ax.contour(G.U, G.H, np.ma.masked_invalid(A['F']).T, levels=[0], colors='k', linestyles='--', linewidths=0.8)
        except Exception:
            pass
        if k == 'Q':
            try:
                ax.contour(G.U, G.H, np.ma.masked_invalid(A['Q']).T, levels=[0.04, 0.05, 0.06, 0.08, 0.1, 0.15], colors='w', linewidths=0.6)
            except Exception:
                pass
        ax.add_collection(LineCollection(allsegs, colors='red', linewidths=0.7))
        unc = np.argwhere(A['cert'] == 0)
        if len(unc):
            ax.plot(G.U[unc[:, 0]], G.H[unc[:, 1]], 'x', color='k', ms=3)
        if ref is not None:
            ax.plot(*ref, '*', color='cyan', ms=11, mec='k')
        if best is not None:
            ax.plot(*best, 'o', color='lime', ms=7, mec='k')
        ax.set_title(lab); ax.set_xlabel('U1'); ax.set_ylabel('h1')
    ax = axs.flat[len(PANELS)]
    from matplotlib.colors import ListedColormap
    im = ax.imshow(np.ma.masked_invalid(A['bad_gap']).T, origin='lower', extent=ext, aspect='auto',
                   cmap=ListedColormap(plt.get_cmap('tab10').colors[:9]), vmin=-0.5, vmax=8.5, interpolation='nearest')
    cb = fig.colorbar(im, ax=ax, ticks=range(9)); cb.ax.set_yticklabels(GAP_NAMES, fontsize=7)
    ax.set_title('first non-positive gap (invalid objective)'); ax.set_xlabel('U1'); ax.set_ylabel('h1')
    for ax in list(axs.flat)[len(PANELS) + 1:-1]:
        ax.axis('off')
    axs.flat[-1].axis('off'); axs.flat[-1].text(0.0, 0.5, f'N={N}  {title}\nred: crossing edges (selected-state\noverlap < 0.9, any channel)\n'
                      'dashed: Tcc F=0\nx: uncertified point\ncyan *: v0.0.11 optimum\nlime o: grid min of Q', fontsize=13)
    fig.suptitle(f'o5cc v0.0.12  N={N}  grid {G.name}: {title}', fontsize=16)
    fig.savefig(path, dpi=110); plt.close(fig)


def plot_crossings(N, G, A_low, A_fol, path):
    fig, axs = plt.subplots(3, 4, figsize=(19, 13), constrained_layout=True)
    ext = extent(G)
    for ax, c in zip(axs.flat, CH):
        ax.set_title(f'{c}: crossing edges'); ax.set_xlim(ext[:2]); ax.set_ylim(ext[2:])
        ax.add_collection(LineCollection(crossing_segments(G, c), colors='red', linewidths=1.0))
        ax.set_xlabel('U1'); ax.set_ylabel('h1')
    dQ = np.abs(A_low['Q'] - A_fol['Q'])
    ax = axs.flat[9]
    im = ax.imshow(np.ma.masked_invalid(dQ).T, origin='lower', extent=ext, aspect='auto', cmap='Reds', vmin=0, vmax=0.05)
    fig.colorbar(im, ax=ax); ax.set_title('|Q(lowest) - Q(followed branch)|')
    ax = axs.flat[10]
    im = ax.imshow(np.ma.masked_invalid(A_fol['Q']).T, origin='lower', extent=ext, aspect='auto', cmap='viridis_r', vmin=0, vmax=0.3)
    fig.colorbar(im, ax=ax); ax.set_title('Q on followed branch')
    axs.flat[11].axis('off')
    fig.suptitle(f'N={N} grid {G.name}: level crossings / branch switches of the lowest candidate', fontsize=15)
    fig.savefig(path, dpi=110); plt.close(fig)


def grid_min(G, A):
    Q = np.where(A['cert'] == 1, A['Q'], np.nan)
    if np.all(np.isnan(Q)):
        return None
    i, j = np.unravel_index(np.nanargmin(Q), Q.shape)
    return (i, j), G.U[i], G.H[j], float(Q[i, j])


def describe(r):
    E = r['energies']; o = safe_obj(E)
    return {'U1': r['U1'], 'h1': r['h1'], 'Q_protected': o and o['Q_protected'], 'cost_full': o and o['cost_full_target_informed'],
            'alpha': o and o['alpha_protected'], 'dimensions': o and o['dimensions'],
            'protected_relative_residuals': o and o['protected_relative_residuals'],
            'tcc_F': 2 * (E['stress'] - E['vacuum']) / (E['J'] - E['vacuum']) - 3, 'certified': r['certified']}


LINE_Q = [('Q', r'$Q_{\rm protected}$', (0, 0.25)), ('F', 'Tcc F', (-1, 1)), ('alpha', r'$\alpha$', None),
          ('phi', r'$\Delta_\phi$', (0.3, 0.8)), ('S', r'$\Delta_S$', (0.8, 2.4)), ('T2', r'$\Delta_{T2}$', (0.8, 1.8)),
          ('J', r'$\Delta_J$', (1.6, 2.4)), ('stress', r'$\Delta_T$', (2.4, 3.6)), ('gS', r'$\alpha(E_{\partial S}-E_S)$', (0.6, 1.4))]


def line_point(r):
    E = r['energies']; o = safe_obj(E)
    d = {'h1': r['h1'], 'F': 2 * (E['stress'] - E['vacuum']) / (E['J'] - E['vacuum']) - 3, 'cert': r['certified']}
    if o:
        d.update(Q=o['Q_protected'], alpha=o['alpha_protected'], cost_full=o['cost_full_target_informed'], **o['dimensions'],
                 gS=o['alpha_protected'] * (E['dS'] - E['S']))
    return d


def line_tables(N, rows, lines, path, R):
    """1D fixed-U1 slices: curves along h1, Q minima, Tcc roots; compared with the 2D grid minimum."""
    if not lines:
        return []
    byU = {}
    for r in rows:
        if r['tag'] == 'line_scan':
            byU.setdefault(r['U1'], []).append(line_point(r))
    fig, axs = plt.subplots(3, 3, figsize=(17, 13), constrained_layout=True)
    cmap = plt.get_cmap('turbo'); Us = sorted(byU)
    table = []
    for k, U in enumerate(Us):
        pts = sorted(byU[U], key=lambda p: p['h1']); col = cmap(k / max(1, len(Us) - 1))
        ln = next(l for l in lines if abs(l['U1'] - U) < 1e-12)
        brk = [ln['scan_h1'][j] + 0.0005 for j, ok in enumerate(ln['scan_continuity_pass']) if not ok]
        for ax, (key, lab, lim) in zip(axs.flat, LINE_Q):
            x = [p['h1'] for p in pts]; y = [p.get(key, np.nan) for p in pts]
            ax.plot(x, y, '-', color=col, lw=1, label=f'U1={U:g}')
            for b in brk:
                ax.axvline(b, color=col, lw=0.4, ls=':')
            ax.set_title(lab); ax.set_xlabel('h1')
            if lim:
                ax.set_ylim(*lim)
        mins = [m for m in ln['Q_local_minima'] if m['certified']]
        gmin = min(mins, key=lambda m: m['Q_protected']) if mins else None
        if gmin:
            axs.flat[0].plot(gmin['h1'], gmin['Q_protected'], 'o', color=col, mec='k')
        roots = [rt for rt in ln['tcc_roots'] if 'h1' in rt]
        for rt in roots:
            axs.flat[1].plot(rt['h1'], 0, 's', color=col, mec='k')
        def dims(o):
            return {k: o['dimensions'][k] for k in ('phi', 'S', 'T2', 'J', 'stress')} if isinstance(o, dict) else None
        table.append({'U1': U, 'scan_points': len(pts), 'scan_identity_breaks_h1': brk,
                      'Q_global_min_on_line': gmin and {'h1': gmin['h1'], 'Q_protected': gmin['Q_protected'],
                          'cost_full': gmin['objective']['cost_full_target_informed'], 'alpha': gmin['objective']['alpha_protected'],
                          'dimensions': dims(gmin['objective']), 'residuals': gmin['objective']['protected_relative_residuals'],
                          'identity_pass': gmin['identity_vs_scan_point']['pass']},
                      'Q_local_minima_count': len(ln['Q_local_minima']),
                      'tcc_roots': [{'h1': rt['h1'], 'accepted': rt.get('accepted'), 'Q_protected': rt['objective']['Q_protected'] if isinstance(rt['objective'], dict) else None,
                                     'dimensions': dims(rt['objective']), 'continuity_0p95': rt['continuity_0p95']['pass'],
                                     'scan_continuity': rt['scan_continuity'], 'points': rt['physical_points']} for rt in roots],
                      'tcc_root_errors': [rt['error'] for rt in ln['tcc_roots'] if 'error' in rt]})
    axs.flat[0].legend(fontsize=7, ncol=2)
    fig.suptitle(f'N={N}: fixed-U1 lines (dotted: nearest-point identity gate fails; o: Q minimum; s: Tcc root)', fontsize=14)
    fig.savefig(path, dpi=110); plt.close(fig)
    # Q_min(U1) along the lines vs the 2D grid minimum
    fig, ax = plt.subplots(1, 3, figsize=(17, 5), constrained_layout=True)
    u = [t['U1'] for t in table if t['Q_global_min_on_line']]
    ax[0].plot(u, [t['Q_global_min_on_line']['Q_protected'] for t in table if t['Q_global_min_on_line']], 'o-', label='min over h1 at fixed U1')
    ur = [(t['U1'], rt) for t in table for rt in t['tcc_roots'] if rt['Q_protected'] is not None]
    ax[0].plot([a for a, _ in ur], [b['Q_protected'] for _, b in ur], 's', label='Q at Tcc root F=0')
    for gname, g in R['grids'].items():
        if g.get('grid_min_lowest'):
            ax[0].axhline(g['grid_min_lowest']['Q_protected'], ls='--', lw=0.8, color='k' if gname == 'fine' else 'gray', label=f'2D {gname} grid min')
    ax[0].set_xlabel('fixed U1'); ax[0].set_ylabel('Q_protected'); ax[0].legend(); ax[0].set_ylim(0, 0.15)
    ax[1].plot(u, [t['Q_global_min_on_line']['h1'] for t in table if t['Q_global_min_on_line']], 'o-', label='h1 at Q minimum')
    ax[1].plot([a for a, _ in ur], [b['h1'] for _, b in ur], 's', label='h1 at Tcc root')
    ax[1].set_xlabel('fixed U1'); ax[1].set_ylabel('h1'); ax[1].legend()
    for k in ('phi', 'S', 'T2', 'J', 'stress'):
        ax[2].plot(u, [t['Q_global_min_on_line']['dimensions'][k] for t in table if t['Q_global_min_on_line']], 'o-', label=k)
    ax[2].set_xlabel('fixed U1'); ax[2].set_ylabel('dimension at line Q minimum'); ax[2].legend()
    fig.suptitle(f'N={N}: one-parameter tuning (h1 only) along fixed U1', fontsize=14)
    fig.savefig(str(path).replace('_lines.png', '_lines_vs_2d.png'), dpi=110); plt.close(fig)
    return table


def cross_n(report, out):
    Ns = sorted({v['N'] for v in report.values()})
    best = {}
    for v in report.values():
        g = v['grids'].get('fine') or v['grids'].get('coarse')
        if g and g.get('grid_min_lowest'):
            best[v['N']] = g['grid_min_lowest']
    if not best:
        return
    fig, ax = plt.subplots(1, 3, figsize=(17, 5), constrained_layout=True)
    n = sorted(best)
    ax[0].plot(n, [best[k]['U1'] for k in n], 'o-', label='U1*'); ax[0].plot(n, [-best[k]['h1'] for k in n], 's-', label='-h1*')
    ax[0].plot(n, [V0011[k][0] for k in n], 'o:', color='gray', label='v0.0.11 U1'); ax[0].plot(n, [-V0011[k][1] for k in n], 's:', color='gray', label='v0.0.11 -h1')
    ax[0].legend(); ax[0].set_xlabel('N')
    ax[1].plot(n, [best[k]['Q_protected'] for k in n], 'o-', label='Q_protected'); ax[1].plot(n, [best[k]['cost_full'] for k in n], 's-', label='cost_full')
    ax[1].legend(); ax[1].set_xlabel('N')
    for k in ('phi', 'S', 'T2', 'J', 'stress'):
        ax[2].plot(n, [best[m]['dimensions'][k] for m in n], 'o-', label=k)
    ax[2].legend(); ax[2].set_xlabel('N'); ax[2].set_title('dimensions at 2D grid minimum (no extrapolation)')
    fig.savefig(out / 'crossN_trends.png', dpi=110); plt.close(fig)
    # fixed-U1 lines of every N on one figure
    fig, ax = plt.subplots(1, 4, figsize=(22, 5), constrained_layout=True)
    for v in sorted(report.values(), key=lambda v: v['N']):
        t = [x for x in v['lines'] if x['Q_global_min_on_line']]
        u = [x['U1'] for x in t]; lab = f"N={v['N']}"
        ax[0].plot(u, [x['Q_global_min_on_line']['Q_protected'] for x in t], 'o-', label=lab)
        ax[1].plot(u, [x['Q_global_min_on_line']['h1'] for x in t], 'o-', label=lab)
        ax[2].plot(u, [x['Q_global_min_on_line']['dimensions']['S'] for x in t], 'o-', label=lab)
        ur = [(x['U1'], r) for x in v['lines'] for r in x['tcc_roots'] if r['Q_protected'] is not None]
        ax[3].plot([a for a, _ in ur], [r['Q_protected'] for _, r in ur], 's-', label=lab)
    for a, yl in zip(ax, ['min over h1 of Q_protected', 'h1 at the Q minimum (valley floor)', r'$\Delta_S$ at the Q minimum', 'Q_protected at the Tcc root']):
        a.set_xlabel('fixed U1'); a.set_ylabel(yl); a.legend()
    ax[0].set_ylim(0, 0.15)
    fig.suptitle('one-parameter tuning: fix U1, tune h1 only', fontsize=14)
    fig.savefig(out / 'crossN_lines.png', dpi=110); plt.close(fig)


def main():
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    report = {}
    for root in sys.argv[2:]:
        for run in sorted(Path(root).iterdir()):
            if not (run / 'scan_summary.json').exists():
                continue
            rows, summ, grids = load_run(run); N = summ['N']; key = run.name
            R = report.setdefault(key, {'N': N, 'points': summ['points'], 'certified_points': summ['certified_points'],
                                        'channels': {c: {k: summ['channels'][c][k] for k in ('sector_dimension', 'target_multiplicity', 'kk')} for c in CH},
                                        'spot_g3_max_abs_difference': max([v['abs_difference'] for s in summ['spot_g3'] for v in s.values() if isinstance(v, dict)] or [float('nan')]),
                                        'grids': {}, 'lines': []})
            # julia objective port vs frozen python on every point
            dev = 0.0
            for r in rows:
                if isinstance(r['objective'], dict):
                    o = frozen_objective(r['energies']); dev = max(dev, abs(o['Q_protected'] - r['objective']['Q_protected']))
            R['objective_port_max_deviation'] = dev
            # identity gate statistics (nearest earlier point, all points)
            gates = [r.get('identity_gate_nearest_earlier') for r in rows if r.get('identity_gate_nearest_earlier')]
            R['identity_gate_pass'] = sum(g['pass'] for g in gates); R['identity_gate_total'] = len(gates)
            R['uncertified_ids'] = [r['id'] for r in rows if not r['certified']][:200]
            R['vacuum_not_sector_ground'] = [r['id'] for r in rows if not r['channels']['vacuum_S'].get('vacuum_is_sector_ground', True)][:200]
            for gname, g in grids.items():
                G = Grid(gname, rows, g)
                ref0 = V0011.get(N)
                ref = (int(np.argmin(abs(G.U - ref0[0]))), int(np.argmin(abs(G.H - ref0[1])))) if ref0 else (0, 0)
                pick, quality, bad = G.follow(ref)
                A_low = arrays(G); A_fol = arrays(G, pick)
                gm = grid_min(G, A_low)
                best = (gm[1], gm[2]) if gm else None
                plot_maps(N, G, A_low, out / f'{key}_{gname}_maps_lowest.png', 'lowest-energy candidates', ref0, best)
                plot_maps(N, G, A_fol, out / f'{key}_{gname}_maps_followed.png', 'branch followed from v0.0.11 optimum', ref0, best)
                plot_crossings(N, G, A_low, A_fol, out / f'{key}_{gname}_crossings.png')
                np.savez_compressed(out / f'{key}_{gname}_arrays.npz', U=G.U, H=G.H,
                                    **{'low_' + k: v for k, v in A_low.items()}, **{'fol_' + k: v for k, v in A_fol.items()})
                cx = {c: len(G.crossing_edges(c)) for c in CH}
                differ = int(np.nansum(np.abs(A_low['Q'] - A_fol['Q']) > 1e-12))
                R['grids'][gname] = {'shape': list(G.shape), 'U_range': [float(G.U[0]), float(G.U[-1]), float(G.U[1] - G.U[0])],
                                     'h_range': [float(G.H[0]), float(G.H[-1]), float(G.H[1] - G.H[0])],
                                     'crossing_edges_per_channel': cx, 'edges': len(G.edge),
                                     'points_where_lowest_differs_from_followed': differ,
                                     'follow_inconsistent_edge_states': bad,
                                     'certified': int(np.nansum(A_low['cert'])), 'invalid_gaps': int(np.sum(A_low['valid'] == 0)),
                                     'grid_min_lowest': gm and describe(G.rec[gm[0]])}
            R['lines'] = line_tables(N, rows, summ.get('lines', []), out / f'{key}_lines.png', R)
    if len(report) > 1:
        cross_n(report, out)
    (out / 'analysis_summary.json').write_text(json.dumps(report, indent=1, default=float))
    print(json.dumps({k: {kk: v[kk] for kk in ('N', 'points', 'certified_points', 'identity_gate_pass', 'identity_gate_total')} for k, v in report.items()}, indent=1))


if __name__ == '__main__':
    main()
