"""Custodian-only verification of immutable inventories and decoded evidence."""
import numpy as np
from model import GRID, BLOCKS, CHAINS, LABELS, WIDTHS, N, CELL, DIM, ENTRIES
from spectrum import analyze, identity, solve, SECTORS
from transport import encode, decode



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


def collect(role, box, lock):
    """Only fixed names are opened. Authenticate bytes before decoding."""
    import hashlib
    from pathlib import Path
    names = {'spectra', 'matrices', 'diagnostics'}
    if role == 'mc':
        names = {'environment', 'complete'}
        names.update(f'prediction-{i}' for i in range(len(GRID)))
        names.update(f'block-{i}-{j}-{b}' for i in range(len(GRID))
                     for j in range(CHAINS) for b in range(BLOCKS))
    detail = dict(absent=[], invalid={}, quarantined=[], unexpected=[], failed={})
    records = {}
    try:
        folder = Path(lock['folder'])
        registered = lock['files']
        require(isinstance(registered, dict) and folder.is_absolute() and not folder.is_symlink())
        require(len(bytes.fromhex(lock['manifest'])) == 32)
        actual = {p.name for p in folder.iterdir()}
    except Exception:
        detail.update(unavailable=True, absent=sorted(names))
        return records, detail
    allowed = {n+'.box' for n in names | {'failure'}}
    detail['unexpected'] = sorted((actual | set(registered))-allowed)
    detail['receipt_only'] = sorted(set(registered)-actual)
    detail['quarantined'] = sorted(actual-set(registered))
    for name in sorted(names | {'failure'}):
        filename = name+'.box'
        if filename not in actual:
            if name != 'failure':
                detail['absent'].append(name)
            continue
        try:
            path = folder/filename
            require(not path.is_symlink() and path.is_file())
            data = path.read_bytes()
            require(hashlib.sha256(data).hexdigest() == registered[filename])
        except Exception:
            if filename not in detail['quarantined']:
                detail['quarantined'].append(filename)
            continue
        try:
            obj = decode(box.decrypt(data))
            if name == 'failure':
                detail['failed'][name] = obj
            else:
                records[name] = obj
        except Exception as exc:
            detail['invalid'][name] = type(exc).__name__
    return records, detail


def recover(records, detail, lock):
    """Replay complete grids separately. Never manufacture a missing lock."""
    run = lock.get('manifest')
    invalid = detail['invalid']
    if records.get('environment') != dict(run=run, origins=lock.get('origins')) or not lock.get('origins'):
        invalid['environment'] = 'missing or inconsistent origins'
    if records.get('complete') != dict(run=run):
        invalid['complete'] = 'missing or inconsistent marker'
    predictions = []
    detail['grids'] = []
    for i in range(len(GRID)):
        meta = identity(run, i)
        raw = np.empty((CHAINS, BLOCKS, 2, DIM, DIM), complex)
        mass = np.empty((CHAINS, BLOCKS, DIM))
        count = 0
        for j in range(CHAINS):
            for b in range(BLOCKS):
                name = f'block-{i}-{j}-{b}'
                if name not in records:
                    continue
                try:
                    d = records[name].copy()
                    raw[j, b].real = numeric(d.pop('real'), (2, DIM, DIM))
                    raw[j, b].imag = numeric(d.pop('imag'), (2, DIM, DIM))
                    den = mass[j, b] = numeric(d.pop('mass'), (DIM,))
                    require((den >= 0).all() and
                            (den+1e-12 >= abs(raw[j, b, 0].diagonal())).all())
                    require(encode(d) == encode(dict(identity=meta, chain=j, block=b)))
                    count += 1
                except Exception as exc:
                    invalid[name] = type(exc).__name__
        name = f'prediction-{i}'
        p = records.get(name)
        info = dict(grid=i, verified_blocks=count, locked=p, source='unavailable')
        detail['grids'].append(info)
        selected = {}
        if name in records:
            try:
                require(encode(p['identity']) == encode(meta))
                require(isinstance(p['sectors'], dict))
                selected = p
                info['source'] = 'locked-only'
            except Exception:
                invalid[name] = 'identity or schema'
        if count == CHAINS*BLOCKS:
            try:
                replay = decode(encode(analyze(raw, mass, run, i)))
                info['identical'] = encode(replay) == encode(p)
                selected = replay
                info['source'] = 'verified' if info['identical'] else 'recovered'
                if not info['identical']:
                    invalid[name] = 'missing or replay mismatch'
                covariance(replay['matrix_cov'], ENTRIES)
                axes = [f'{label}/{j}' for label, n in zip(LABELS, WIDTHS)
                        if label in replay['sectors'] and replay['sectors'][label].get('unstable') is False
                        for j in range(n)]
                require(replay['axes'] == axes)
                if replay['axes']:
                    c = covariance(replay['cov'], len(replay['axes']))
                    se = np.array([x for s in LABELS for x in replay['sectors'][s].get('se', [])])
                    require(np.max(abs(c.diagonal()-se**2)) <= 1e-12)
            except Exception as exc:
                invalid['analysis-'+str(i)] = type(exc).__name__
        predictions.append(selected)
    return predictions


def intact(detail):
    return not any(v for k, v in detail.items() if k != 'grids') and all(
        g['source'] == 'verified' for g in detail.get('grids', []))


def close(x, y):
    return bool(np.linalg.norm(x-y) <= 1e-10)


def check_ed(ref, matrices, diagnostics):
    require(set(matrices) == {'H0', 'projected', 'finite'})
    d = diagnostics
    require(encode(d['cell']) == encode(CELL))
    require(set(d) == {'cell', 'dimension', 'multiplicities', 'residuals', 'failures'})
    keys = 'hermiticity commutators orthonormality projection completeness eigenpairs imaginary exponential spectral'
    require(set(d['residuals']) == set(keys.split()))
    norms = numeric(list(d['residuals'].values()), (9,))
    require((norms >= 0).all() and (norms <= 1e-10).all() and d['failures'] == [])
    counts = d['multiplicities']
    expected = ({'L0+': 2, 'L0-': 1, 'L1+': 0, 'L1-': 3} if N == 2
                else dict(zip(LABELS, (2, 3, 5, 2, 3, 5))))
    require(isinstance(counts, dict) and counts.keys() == expected.keys())
    require(all(type(n) is int and n >= 0 for n in counts.values()))
    require(counts == expected and type(d['dimension']) is int)
    require(sum(counts.values()) == d['dimension'] == (6 if N == 2 else 20))
    h = numeric(matrices['H0'], (DIM, DIM))
    groups = np.repeat(np.arange(len(WIDTHS)), WIDTHS)
    require(close(h, h.T) and close(h[groups[:, None] != groups], 0))
    e, v = np.linalg.eigh(h)
    require(len(matrices['finite']) == 2)
    for t, f in zip((.02, .04), matrices['finite']):
        require(set(f) == {'beta', 'G', 'K', 'metric', 'roots'})
        require(f['beta'] == t)
        g, k = [numeric(f[key], (DIM, DIM)) for key in ('G', 'K')]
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
            # Agreement with a common target does not imply pairwise agreement.
            full = np.asarray(ref[label], dtype=float)
            for supplied in (matrices['projected'], f['roots']):
                require(np.max(abs(full - supplied[label])) <= 1e-10)
