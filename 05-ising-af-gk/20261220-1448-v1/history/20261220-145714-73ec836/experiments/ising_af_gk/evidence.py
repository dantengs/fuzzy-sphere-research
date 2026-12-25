"""Custodian-only verification of immutable inventories and decoded evidence."""
import numpy as np
from model import GRID, BLOCKS, CHAINS, LABELS
from spectrum import analyze, identity, solve, SECTORS
from transport import encode, decode
from supervisor import inventory


def require(test):
    if not test:
        raise ValueError('invalid evidence')


def numeric(value, shape):
    a = np.asarray(value, dtype=object)
    require(a.shape == shape and all(type(x) in (float, int) for x in a.flat))
    a = a.astype(float)
    require(np.isfinite(a).all())
    return a


def covariance(value, size):
    c = numeric(value, (size, size))
    require(np.max(abs(c-c.T)) <= 1e-12 and np.linalg.eigvalsh(c).min() >= -1e-12)
    return c


def reader(folder, box, lock):
    require(inventory(folder) == lock['files'])
    require(all(p.is_file() and not p.is_symlink() for p in folder.iterdir()))
    remaining = set(lock['files'])

    def read(name):
        filename = name+'.box'
        remaining.remove(filename)
        return decode(box.decrypt((folder/filename).read_bytes()))
    return read, remaining


def load_mc(folder, box, lock):
    read, remaining = reader(folder, box, lock)
    run = lock['manifest']
    require(read('environment') == dict(run=run, origins=lock['origins']))
    require(read('complete') == dict(run=run))
    predictions = []
    for i in range(len(GRID)):
        meta = identity(run, i)
        raw = np.empty((CHAINS, BLOCKS, 2, 4, 4), complex)
        mass = np.empty((CHAINS, BLOCKS, 4))
        for j in range(CHAINS):
            for b in range(BLOCKS):
                d = read(f'block-{i}-{j}-{b}')
                a = numeric(d.pop('real'), (2, 4, 4))
                z = numeric(d.pop('imag'), (2, 4, 4))
                raw[j, b].real = a
                raw[j, b].imag = z
                den = mass[j, b] = numeric(d.pop('mass'), (4,))
                require((den+1e-12 >= abs(raw[j, b, 0].diagonal())).all())
                require(encode(d) == encode(dict(identity=meta, chain=j, block=b)))
        p = read(f'prediction-{i}')
        require(encode(p) == encode(analyze(raw, mass, run, i)))
        covariance(p['matrix_cov'], 32)
        if p['axes']:
            c = covariance(p['cov'], len(p['axes']))
            se = np.array([x for s in LABELS for x in p['sectors'][s].get('se', [])])
            require(np.max(abs(c.diagonal()-se**2)) <= 1e-12)
        predictions.append(p)
    require(not remaining)
    return predictions


def close(x, y):
    return bool(np.linalg.norm(x-y) <= 1e-10)


def check_ed(ref, matrices, diagnostics):
    require(set(matrices) == {'H0', 'projected', 'finite'})
    d = diagnostics
    require(set(d) == {'dimension', 'multiplicities', 'residuals', 'failures'})
    keys = 'hermiticity commutators orthonormality projection completeness eigenpairs imaginary exponential spectral'
    require(set(d['residuals']) == set(keys.split()))
    norms = numeric(list(d['residuals'].values()), (9,))
    require((norms >= 0).all() and (norms <= 1e-10).all() and d['failures'] == [])
    require(encode(d['multiplicities']) == encode({'L0+': 2, 'L0-': 1, 'L1-': 3}))
    require(type(d['dimension']) is int and d['dimension'] == 6)
    h = numeric(matrices['H0'], (4, 4))
    require(close(h, h.T) and close(h[:2, 2:], 0) and abs(h[2, 3]) <= 1e-10)
    e, v = np.linalg.eigh(h)
    require(len(matrices['finite']) == 2)
    for t, f in zip((.02, .04), matrices['finite']):
        require(set(f) == {'beta', 'G', 'K', 'metric', 'roots'})
        require(f['beta'] == t)
        g, k = [numeric(f[key], (4, 4)) for key in ('G', 'K')]
        require(close(g, (v*np.exp(-t*e)) @ v.T) and close(k, h @ g))
        for obj in (ref, matrices['projected'], f['metric'], f['roots']):
            require(set(obj) == set(LABELS))
        for label, s in zip(LABELS, SECTORS):
            r = np.linalg.eigvalsh(h[s, s])
            test = solve((g[s, s], k[s, s]))
            require(not test['missing'] and test['residual'] <= 1e-10)
            for obj, target in ((ref, r), (matrices['projected'], r),
                                (f['metric'], test['metric']), (f['roots'], test['energies'])):
                a = numeric(obj[label], r.shape)
                require((np.diff(a) >= 0).all() and np.max(abs(a-target)) <= 1e-10)
            require(np.max(abs(r-test['energies'])) <= 1e-10)
