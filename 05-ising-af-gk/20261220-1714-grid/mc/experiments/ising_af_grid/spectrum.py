"""Joint deletion statistics on independent blocks."""
import numpy as np
from model import LABELS, GRID, CELL, CONTRACT, streams, CHAINS, BLOCKS, BATCH, WIDTHS, VERSION

SECTORS = tuple(slice(sum(WIDTHS[:i]), sum(WIDTHS[:i+1])) for i in range(len(WIDTHS)))


def identity(run, i):
    steps, dt = GRID[i]
    return dict(cell=CELL, contract=CONTRACT, version=VERSION, run=run, grid=i, steps=steps, dt=dt, beta=steps*dt,
                streams=streams(CELL, i),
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
    replicates = []
    for label, s in zip(LABELS, SECTORS):
        m = avg[:, s, s]
        record = out['sectors'][label] = dict(unstable=True, replicates={})
        try:
            record.update(solve(m))
            r = record['energies']
            x = blocks[:, :, :, s, s]
            tests = record['replicates']
            for j, chain in enumerate(x):
                work = [('stream-%d' % j, chain.mean(axis=0))]
                work.extend((f'delete-{j}-{b}', (n*m-y)/(n-1))
                            for b, y in enumerate(chain))
                for key, value in work:
                    try:
                        tests[key] = solve(value)
                    except (ArithmeticError, np.linalg.LinAlgError) as exc:
                        tests[key] = dict(error=type(exc).__name__)
            if record['missing'] or any(t.get('missing', True) for t in tests.values()):
                continue
            rows, chains = [np.array([v['energies'] for k, v in tests.items()
                                      if k.startswith(prefix)])
                            for prefix in ('delete', 'stream')]
            se = rows.std(axis=0)*np.sqrt(n-1)
            unresolved = np.diff(r) <= np.maximum(1e-10, 4*(se[1:]+se[:-1]))
            record.update(se=se, bias=(n-1)*(rows.mean(axis=0)-r),
                          chain_se=chains.std(axis=0, ddof=1)/np.sqrt(CHAINS),
                          unstable=False, unresolved=unresolved)
            out['axes'].extend(f'{label}/{j}' for j in range(len(r)))
            replicates.append(rows)
        except (ArithmeticError, np.linalg.LinAlgError) as exc:
            record['error'] = type(exc).__name__
    out['cov'] = []
    if replicates:
        y = np.concatenate(replicates, axis=1)
        out['cov'] = np.atleast_2d(np.cov(y.T, ddof=0))*(n-1)
    return out
