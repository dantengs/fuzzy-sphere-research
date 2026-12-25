"""Joint deletion statistics on independent blocks."""
import numpy as np
from model import LABELS, GRID, SEED, CHAINS, BLOCKS, BATCH, WIDTHS, VERSION

SECTORS = tuple(slice(sum(WIDTHS[:i]), sum(WIDTHS[:i+1])) for i in range(len(WIDTHS)))


def identity(run, i):
    steps, dt = GRID[i]
    return dict(version=VERSION, run=run, grid=i, steps=steps, dt=dt, beta=steps*dt,
                streams=[[SEED, i, j] for j in range(CHAINS)],
                blocks=BLOCKS, draws=BATCH)


def solve(m):
    g, k = m
    e, v = np.linalg.eigh(g)
    keep = e > max(1e-12, 1e-9*e.max())
    w = v[:, keep] / np.sqrt(e[keep])
    if not keep.any():
        return dict(energies=[], metric=e, missing=len(e), residual=None)
    r, u = np.linalg.eigh(w.T @ k @ w)
    c = w @ u
    return dict(energies=r, metric=e, missing=len(e)-len(r),
                condition=e[-1]/e[keep][0],
                residual=np.linalg.norm(k @ c - (g @ c)*r))


def analyze(raw, mass, run, i):
    blocks = (raw.real + raw.real.swapaxes(-1, -2))/2
    n = CHAINS*BLOCKS
    avg = blocks.mean(axis=(0, 1))
    full = raw.mean(axis=(0, 1))
    den = mass.mean(axis=(0, 1))
    out = dict(identity=identity(run, i), mean=avg, denominator=den,
               phase=np.divide(np.diag(avg[0]), den, out=np.zeros_like(den), where=den>0),
               anti=np.linalg.norm(full-full.conj().transpose(0, 2, 1), axis=(1, 2)),
               imaginary=np.linalg.norm(full.imag, axis=(1, 2)),
               matrix_cov=np.cov(blocks.reshape(n, -1).T)/n,
               sectors={}, axes=[])
    replicates, descriptive, axes = [], [], []

    def attempt(fn):
        try:
            return solve(fn())
        except (ArithmeticError, np.linalg.LinAlgError, ValueError) as exc:
            return dict(error=type(exc).__name__)

    for label, s in zip(LABELS, SECTORS):
        m = avg[:, s, s]
        record = out['sectors'][label] = dict(unstable=True, replicates={})
        record.update(attempt(lambda: m))
        tests = record['replicates']
        for j, chain in enumerate(blocks[:, :, :, s, s]):
            tests[f'stream-{j}'] = attempt(lambda: chain.mean(axis=0))
            for b,y in enumerate(chain):
                tests[f'delete-{j}-{b}'] = attempt(lambda: (n*m-y)/(n-1))
        bad = record['unsupported'] = {k: v.get('error', 'rank loss')
                                      for k,v in [('central',record), *tests.items()]
                                      if v.get('missing', True)}
        desc = record['descriptive'] = {}
        try:
            def complete(prefix):
                if not any(k.startswith(prefix) for k in bad):
                    return np.array([v['energies'] for k,v in tests.items() if k.startswith(prefix)])
            rows = complete('delete-')
            chains = complete('stream-')
            names = [f'{label}/{j}' for j in range(s.stop-s.start)]
            if chains is not None:
                desc['chain_se'] = chains.std(axis=0,ddof=1)/np.sqrt(CHAINS)
            if rows is not None:
                desc['se'] = rows.std(axis=0)*np.sqrt(n-1)
                axes.extend(names)
                descriptive.append(rows)
                if 'central' not in bad:
                    desc['bias'] = (n-1)*(rows.mean(axis=0)-record['energies'])
            if bad:
                continue
            se = desc['se']
            unresolved = np.diff(record['energies']) <= np.maximum(1e-10, 4*(se[1:]+se[:-1]))
            record.update(**desc, unstable=False, unresolved=unresolved)
            out['axes'].extend(names)
            replicates.append(rows)
        except (ArithmeticError, np.linalg.LinAlgError, ValueError) as exc:
            record['statistics_error'] = type(exc).__name__

    def joint(parts):
        if not parts:
            return []
        return np.atleast_2d(np.cov(np.concatenate(parts, axis=1).T, ddof=0))*(n-1)

    out.update(cov=joint(replicates), descriptive_axes=axes, descriptive_cov=joint(descriptive))
    return out
