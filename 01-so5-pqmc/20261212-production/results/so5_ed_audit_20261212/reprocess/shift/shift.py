"""Two fixed time-shift filters. No reference energies are read here."""
from pathlib import Path
import csv
import json
import numpy as np
from scipy.linalg import eigh

ROOT = Path(__file__).resolve().parent
H, T0, TD = 5, 1, 6  # grid step 0.04


def stats(x, sizes):
    # Each arm within each fold is a separate jackknife stratum.
    groups = np.split(x[1:], np.cumsum(sizes)[:-1])
    v = np.concatenate([(s - s.mean()) * np.sqrt(1 - 1 / len(s)) for s in groups])
    ss = v @ v
    return dict(value=float(x[0]), se=float(np.sqrt(ss)),
                max_share=float(np.max(v**2) / ss) if ss else 0.)


def reps(groups):
    total = sum(g.sum(axis=0) for g in groups)
    # Keep the relative weights of the input ensembles fixed at the bin-count level.
    x = np.vstack([total] + [total + (g.sum(axis=0)-len(g)*g)/(len(g)-1) for g in groups])
    assert np.all(x[:, 0] > 0)
    return x / x[:, :1]


def solve(curves, method):
    """Each row is trained independently. Invalid solves are retained as failures."""
    flags = dict(metric=0, spectrum=0, ratio=0)
    vectors = []
    center = {}
    for i, c in enumerate(curves):
        v = np.full(2, np.nan)
        if method == 'filter':
            r = c[T0+H] / c[T0]
            if i == 0:
                center['r'] = float(r)
            if c[T0] <= 0 or not (0 < r < 1):
                flags['ratio'] += 1
            else:
                v = np.array([-.5 * r, 1.])
        elif method == 'gevp':
            def matrix(k):
                return np.array([[c[k], c[k+H]], [c[k+H], c[k+2*H]]])
            m0, md = matrix(T0), matrix(TD)
            vals = np.linalg.eigvalsh(m0)
            if i == 0:
                center['metric_eigenvalues'] = vals.tolist()
            if vals[0] <= 1e-8 * vals[1]:
                flags['metric'] += 1
            else:
                w, V = eigh(md, m0)
                if i == 0:
                    center['eigenvalues'] = w.tolist()
                if w[0] <= 0 or w[1] >= 1:
                    flags['spectrum'] += 1
                else:
                    v = V[:, 1] / np.linalg.norm(V[:, 1])
        else:
            raise ValueError(method)
        if i == 0 and np.isfinite(v).all():
            center['v'] = v.tolist()
        vectors.append(v)
    return np.asarray(vectors), dict(failed=flags, center=center)


def project(curves, vec, mid):
    u, v = vec[:, :1], vec[:, 1:]
    return u*u*curves[:, mid-H] + 2*u*v*curves[:, mid] + v*v*curves[:, mid+H]


def measure(t, x):
    """Slope and late minus early half-window slope."""
    def slope(t, x):
        u = t - t.mean()
        return -np.log(x) @ u / (u @ u)
    k = len(t) // 2
    return np.vstack([slope(t, x), slope(t[-k:], x[:, -k:])-slope(t[:k], x[:, :k])])


def analyse(row, alternate=False):
    t = np.asarray(row['t'])
    assert np.allclose(t, .04*np.arange(len(t)), rtol=0, atol=1e-12)
    x = np.asarray(row['bins'])
    assert x.ndim == 2 and np.isfinite(x).all() and len(x) % 2 == 0 and x.shape[1] == len(t)
    n = len(x) // 2
    mid = {8: np.arange(6, 16), 12: np.arange(7, 19)}[row['N']]
    groups = np.split(x, np.cumsum(row.get('sizes', [len(x)]))[:-1])
    halves = [(g[::2], g[1::2]) if alternate else np.split(g, 2) for g in groups]
    A, B = [reps(z) for z in zip(*halves)]
    sizes = [len(g)//2 for g in groups]*2
    def report(y):
        return stats(y, sizes)
    ia = np.r_[np.arange(1+n), np.zeros(n, dtype=int)]
    ib = np.r_[0, np.zeros(n, dtype=int), np.arange(1, n+1)]
    # A is held out for the vector trained on B, and vice versa.
    va, vb = A[ia], B[ib]
    out = {k: row[k] for k in ('family', 'N', 'arm', 'ch')}
    out.update(nbins=len(x), split='odd_even' if alternate else 'halves',
               mid=t[mid[[0, -1]]].tolist(), support=t[[mid[0]-H, mid[-1]+H]].tolist())
    ref = {}
    for key, off in [('matched', 0), ('delayed', H)]:
        a, b = va[:, mid+off], vb[:, mid+off]
        if min(a.min(), b.min()) <= 0:
            out[key] = dict(status='invalid_signal')
            continue
        e, drift = (measure(t[mid], a) + measure(t[mid], b))/2
        ref[key] = e
        out[key] = dict(status='computed', E=report(e), drift=report(drift))
    for method in ['gevp', 'filter']:
        av, info_a = solve(A, method)
        bv, info_b = solve(B, method)
        rec = out[method] = dict(A=info_a, B=info_b)
        if not (np.isfinite(av).all() and np.isfinite(bv).all()):
            rec['status'] = 'invalid_training'
            continue
        a = project(va, bv[ib], mid)
        b = project(vb, av[ia], mid)
        rec['invalid_projection'] = int(np.count_nonzero((a.min(1)<=0) | (b.min(1)<=0)))
        if rec['invalid_projection']:
            rec['status'] = 'invalid_signal'
            continue
        m1, m2 = measure(t[mid], a), measure(t[mid], b)
        e, drift = (m1+m2)/2
        rec.update(status='exploratory', E=report(e), drift=report(drift),
                   half_difference=report(m1[0]-m2[0]), nonpositive_slopes=int(np.sum(e<=0)))
        for key, alt in ref.items():
            rec['minus_'+key] = report(e-alt)
    return out


def check():
    # A symmetric two-exponential Hankel pencil must isolate the low state exactly.
    rng = np.random.default_rng(231)
    e = 1.7
    gap = 2.1
    for n in [8, 12]:
        t = .04*np.arange(21 if n == 8 else 26)
        bins = rng.uniform(.95, 1.05, (32, 1))*np.exp(-e*t)
        row = dict(family='toy', N=n, arm='test', ch='toy', t=t, bins=bins)
        z = analyse(row)
        assert z['gevp']['status'] == 'invalid_training'
        assert abs(z['filter']['E']['value'] - e) < 1e-12
        row['bins'] = bins + rng.uniform(.03, .08, (32, 1))*np.exp(-(e+gap)*t)
        for odd in [True, False]:
            z = analyse(row, odd)
            assert abs(z['gevp']['E']['value'] - e) < 1e-11
            assert z['gevp']['E']['se'] < 1e-11
            assert e < z['filter']['E']['value'] < z['matched']['E']['value']
            assert z['filter']['E']['se'] > 0
            z2 = analyse(dict(row, sizes=[24, 8]), odd)
            assert abs(z2['gevp']['E']['value'] - e) < 1e-11
            assert z2['gevp']['E']['se'] < 1e-11
        x = row['bins']
        x[:, -1 if n==8 else -3] = -1.
        assert analyse(row)['filter']['status'] == 'invalid_signal'


def main():
    check()
    data = ROOT.parent/'ensembles.jsonl'
    records = [json.loads(line) for line in data.read_text(encoding='utf-8-sig').splitlines() if line.strip()]
    assert len(records) == 34
    stage12 = {(r['ch'], r['arm']):r for r in records if r['N']==12 and r['family']=='stage'}
    for ch in sorted({key[0] for key in stage12}):
        a, b = stage12[ch, 'main'], stage12[ch, 'init_zeros']
        assert all(a[k] == b[k] for k in ['N', 'dt', 'theta', 't', 'ch', 'bin_size'])
        records.append(dict(family='stage', N=12, ch=ch, arm='main+init_zeros', t=a['t'],
                            bins=a['bins']+b['bins'], sizes=[len(a['bins']),len(b['bins'])]))
    outputs = [analyse(row, odd) for row in records for odd in (False, True)]
    (ROOT/'diagnostics.jsonl').write_text(''.join(json.dumps(r, allow_nan=False)+'\n' for r in outputs), encoding='utf-8')
    rows = []
    for d in outputs:
        summary = {k: d[k] for k in ('family', 'N', 'arm', 'ch', 'split', 'nbins')}
        for method in ['matched', 'delayed', 'gevp', 'filter']:
            info = d[method]
            summary[method] = info['status']
            for key in ('E', 'drift', 'minus_matched', 'minus_delayed', 'half_difference'):
                if method in ['matched', 'delayed'] and key not in ('E', 'drift'):
                    continue
                for f in ['value', 'se']:
                    summary['_'.join([method, key, f])] = info.get(key, {}).get(f)
        rows.append(summary)
    with (ROOT/'comparison.csv').open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(len(records), 'correlators × 2 partitions. All synthetic checks passed.')


if __name__ == '__main__':
    main()
