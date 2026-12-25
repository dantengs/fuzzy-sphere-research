"""Custodian-only verification of immutable inventories and decoded evidence."""
import numpy as np
from model import GRID, BLOCKS, CHAINS, LABELS, WIDTHS, DIM, ENTRIES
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


def inspect_ed(ref, matrices, diagnostics):
    """Evaluate independent requirements even if other inputs failed."""
    log = {}

    def compute(key, fn, *deps):
        if any(v is None for v in deps):
            log[key] = 'unattempted: unavailable prerequisite'
            return None
        try:
            result = fn(*deps)
            if result is None:
                raise ValueError
            log[key] = 'passed'
            return result
        except Exception as exc:
            log[key] = 'invalid or unavailable: '+type(exc).__name__
            return None

    def test(key, fn, *deps):
        ok = compute(key, fn, *deps)
        if ok is not None and not ok:
            log[key] = 'failed'

    def labels(key, obj):
        test(key+'.labels', lambda: isinstance(obj, dict) and set(obj) == set(LABELS))
        result = {}
        for name, width in zip(LABELS, WIDTHS):
            k = key+'.'+name
            a = compute(k, lambda: numeric(obj[name], (width,)))
            test(k+'.sorted', lambda x: (np.diff(x) >= 0).all(), a)
            result[name] = a
        return result

    def compare(key, a, b):
        test(key, lambda x,y: np.max(abs(x-y)) <= 1e-10, a, b)

    m = matrices if isinstance(matrices, dict) else {}
    d = diagnostics if isinstance(diagnostics, dict) else {}
    test('matrices.keys', lambda: set(m) == {'H0','projected','finite'})
    test('diagnostics.keys', lambda: set(d) == {'dimension','multiplicities','residuals','failures'})
    keys = 'hermiticity commutators orthonormality projection completeness eigenpairs imaginary exponential spectral'
    norms = d.get('residuals')
    test('residuals.keys', lambda: isinstance(norms, dict) and set(norms) == set(keys.split()))
    for key in keys.split():
        test('residuals.'+key, lambda: 0 <= numeric(norms[key], ()) <= 1e-10)
    test('failures', lambda: d['failures'] == [])
    counts = d.get('multiplicities')
    expected = {'L0+':2, 'L0-':1, 'L1+':0, 'L1-':3}
    test('counts.labels', lambda: isinstance(counts, dict) and set(counts) == set(expected))
    for label, n in expected.items():
        test('counts.'+label, lambda: type(counts[label]) is int and counts[label] == n)
    test('dimension', lambda: type(d['dimension']) is int and d['dimension'] == 6)
    test('total', lambda: sum(counts.values()) == d['dimension'] == 6)
    shape = (DIM, DIM)
    h = compute('H0', lambda: numeric(m['H0'], shape))
    hermitian = lambda x: close(x, x.T)
    test('H0.hermitian', hermitian, h)
    test('H0.blocks', lambda x: close(x[:2,2:], 0), h)
    test('H0.singletons', lambda x: abs(x[2,3]) <= 1e-10, h)
    # Test the supplied entries together before a solver selects one triangle.
    groups = np.repeat(np.arange(len(WIDTHS)), WIDTHS)
    outside = groups[:, None] != groups
    test('H0.off_sector', lambda x: close(x[outside], 0), h)
    if log['H0.hermitian'] != 'passed' or log['H0.off_sector'] != 'passed':
        h = None
    eig = compute('H0.decomposition', np.linalg.eigh, h)
    full = labels('full', ref)
    projected = labels('projected', m.get('projected'))
    targets = {}
    for label, s in zip(LABELS, SECTORS):
        r = compute('H0.'+label, lambda x: np.linalg.eigvalsh(x[s,s]), h)
        targets[label] = r
        compare(label+'.full-H0', full[label], r)
        compare(label+'.projected-H0', projected[label], r)
        compare(label+'.projected-full', projected[label], full[label])
    entries = m.get('finite')
    test('finite.count', lambda: isinstance(entries, list) and len(entries) == 2)
    for i,t in enumerate((.02,.04)):
        prefix = f'finite-{i}.'
        f = entries[i] if isinstance(entries,list) and len(entries)>i else {}
        f = f if isinstance(f,dict) else {}
        test(prefix+'keys', lambda: set(f) == {'beta','G','K','metric','roots'})
        test(prefix+'beta', lambda: f['beta'] == t)
        g = compute(prefix+'G', lambda: numeric(f['G'], shape))
        k = compute(prefix+'K', lambda: numeric(f['K'], shape))
        test(prefix+'G.hermitian', hermitian, g)
        test(prefix+'K.hermitian', hermitian, k)
        def exact(pair, power):
            e,v = pair
            return (v*(e**power*np.exp(-t*e))) @ v.T
        g0 = compute(prefix+'G*', lambda pair: exact(pair,0), eig)
        k0 = compute(prefix+'K*', lambda pair: exact(pair,1), eig)
        test(prefix+'G.absolute', close, g, g0)
        test(prefix+'K.absolute', close, k, k0)
        test(prefix+'K.cross', lambda a,b,c: close(a,b@c), k,h,g)
        # Direct comparisons above still apply to asymmetric input. Do not
        # let a triangular solver silently discard the offending entries.
        if log[prefix+'G.hermitian'] != 'passed':
            g = None
        if log[prefix+'K.hermitian'] != 'passed':
            k = None
        metrics = labels(prefix+'metric',f.get('metric'))
        roots = labels(prefix+'roots',f.get('roots'))
        for label,s in zip(LABELS, SECTORS):
            key = prefix+label+'.'
            a,b = metrics[label], roots[label]
            for name, matrix in [('G',g),('G*',g0)]:
                vals = compute(key+name, lambda x: np.linalg.eigvalsh(x[s,s]), matrix)
                compare(key+'metric-'+name, a, vals)
            test(key+'support', lambda x: x[0] > max(1e-12,1e-9*x[-1]), a)
            compare(key+'roots-H0', b, targets[label])
            compare(key+'roots-full', b, full[label])
            p = compute(key+'pencil',lambda x,y: solve((x[s,s],y[s,s])),g,k)
            test(key+'rank',lambda z: z['missing']==0,p)
            test(key+'residual',lambda z: z['residual'] <= 1e-10,p)
            e = compute(key+'retained',lambda z: numeric(z['energies'],(s.stop-s.start,)),p)
            compare(key+'metric-pencil',a,p['metric'] if p else None)
            compare(key+'roots-pencil',b,e)
            compare(key+'pencil-H0',targets[label],e)
    return log


def check_ed(ref, matrices, diagnostics, log=None):
    checks = inspect_ed(ref, matrices, diagnostics)
    if log is not None:
        log.update(checks)
    require(all(v == 'passed' for v in checks.values()))
