"""Within each grid point, retain joint block fluctuations across sectors."""
import numpy as np

SECTORS = (slice(0, 2), slice(2, 3), slice(3, 4))


def solve(m):
    g, k = m
    e, v = np.linalg.eigh(g)
    keep = e > max(1e-12, 1e-9*e.max())
    w = v[:, keep] / np.sqrt(e[keep])
    roots = np.linalg.eigvalsh(w.T @ k @ w) if keep.any() else np.empty(0)
    return roots, e


def analyze(raw, mass):
    blocks = (raw.real + raw.real.swapaxes(-1, -2))/2
    n = blocks.shape[0]*blocks.shape[1]
    avg = blocks.mean(axis=(0, 1))
    out = dict(mean=avg, phase=np.diag(avg[0])/mass.mean(axis=(0, 1)),
               sectors=[])
    replicates = []
    for s in SECTORS:
        m = avg[:, s, s]
        r, e = solve(m)
        record = dict(metric=e, energies=r, missing=len(e)-len(r))
        out['sectors'].append(record)
        if len(e) != len(r):
            continue
        x = blocks[:, :, :, s, s]
        loo = [(n*m-b)/(n-1) for chain in x for b in chain]
        rows = [solve(b)[0] for b in loo]
        chains = [solve(b)[0] for b in x.mean(axis=1)]
        if any(len(b) != len(r) for b in rows+chains):
            record['unstable'] = True
            continue
        rows = np.array(rows)
        se = rows.std(axis=0)*np.sqrt(n-1)
        record.update(se=se, bias=(n-1)*(rows.mean(axis=0)-r),
                      chain_se=np.std(chains, axis=0, ddof=1)/np.sqrt(len(chains)))
        replicates.append(rows)
    if len(replicates) == len(SECTORS):
        y = np.concatenate(replicates, axis=1)
        out['cov'] = np.cov(y.T, ddof=0)*(n-1)
    return out
