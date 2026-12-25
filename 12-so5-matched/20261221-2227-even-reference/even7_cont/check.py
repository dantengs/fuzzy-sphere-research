"""Seal all four curves before opening independent curves; never print physics."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np

SOURCE = Path(__file__).resolve().parent
REF5 = SOURCE.parent.parent / 'ed01' / 'continuum'
DIGEST = {
    200: '5afeee0923ebb819d5e5d67981a5ada348be625c8837307339fbba3099174019',
    300: '3ce6532516289bd06ccfad26dc70e4c712b52774b6624fbedd64f38cfdf59f1b',
}
FIELDS = ('one', 'late', 'two', 'conn', 'j', 'energy')
LENGTHS = (200, 300)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def write(path, obj):
    with open(path, 'x') as stream:
        json.dump(obj, stream, allow_nan=False, indent=2)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def audit_weights(n):
    from operators import _pair_tables
    ks = tuple(range(0,n,2))
    expected, _ = _pair_tables(n,ks)
    # W[f, k//2, p, a], with f=0 for P03 and f=1 for P12.
    w = np.zeros((2,)+expected.shape)
    for row in np.loadtxt('weights.txt'):
        k,p,f,a,b = map(int,row[:5])
        require(np.all(row[:5] == [k,p,f,a,b]) and k in ks and f in (0,1) and
                0 <= a < n and 0 <= b < n and a+b == p and w[f,k//2,p,a] == 0.,
                'weight indexing')
        w[f,k//2,p,a] = row[5]
    require(np.isfinite(w).all(), 'weight finiteness')
    per_k = {}
    for i,k in enumerate(ks):
        # Each (k,p) permits one common sign across the two flavours.
        sign = np.where(np.sum(w[0,i]*expected[i],axis=1)<0.,-1.,1.)
        err = np.max(np.abs(w[:,i]-sign[:,None]*expected[i]))
        support = np.arange(k,2*n-1-k)
        require(np.array_equal(np.flatnonzero(np.linalg.norm(w[0,i],axis=1)>.5),support),
                'weight support')
        per_k[k] = float(err)
    completeness = 0.
    for p in range(2*n-1):
        a = np.arange(max(0,p-n+1),min(n-1,p)+1)
        q = w[0,:,p][:,a]
        ideal = (np.eye(len(a))+np.fliplr(np.eye(len(a))))*.5
        completeness = max(completeness,float(np.max(np.abs(q.T @ q - ideal))))
    ok = max(completeness,*per_k.values()) <= 1.e-11
    write('coefficients.json',dict(passed=ok,per_k=per_k,completeness=completeness))
    require(ok,'weight mismatch')
    print('WEIGHTS PASS')


def seal(n):
    c = len(range(0,n,2))
    shapes = [(12,c), (12,c), (12,c,c), (12,c,c), (12,), ()]
    seal = {}
    for branch in ('main', 'audit'):
        root = Path(branch)
        root.mkdir()
        for length in LENGTHS:
            raw = np.loadtxt(f'raw{length}_{int(branch == "audit")}.txt')
            require(raw.shape == (12, 2*c + 2*c*c + 2), 'row shape')
            require(np.isfinite(raw).all() and np.ptp(raw[:,-1]) == 0., 'invalid raw')
            arrays = {}
            pos = 0
            for key, shape in zip(FIELDS[:-1], shapes[:-1]):
                width = int(np.prod(shape[1:]))
                arrays[key] = raw[:,pos:pos+width].reshape(shape)
                pos += width
            arrays['energy'] = np.asarray(raw[0,-1])
            dest = root / f'curve{length}.npz'
            np.savez(dest, **arrays)
            seal[str(dest)] = sha(dest)
    with open('sealed.json', 'x') as stream:
        json.dump(seal, stream, indent=2)
    return seal


def compare(path, ref):
    errors = {}
    with np.load(path, allow_pickle=False) as a, np.load(ref, allow_pickle=False) as b:
        require(tuple(a.files) == tuple(b.files) == FIELDS, 'field order')
        for key in FIELDS:
            x, y = a[key], b[key]
            require(x.shape == y.shape and x.dtype == y.dtype == np.float64, 'schema')
            d = np.abs(x-y)
            require(np.isfinite(d).all(), 'nonfinite difference')
            errors[key] = dict(max_abs=float(np.max(d)),
                               max_scaled=float(np.max(d/np.maximum(1., np.abs(y)))))
    return errors


def run(n):
    locked = seal(n)
    report = {}
    for length in LENGTHS:
        name = f'curve{length}.npz'
        paths = [Path(b)/name for b in ('main','audit')]
        for p in paths:
            require(sha(p) == locked[str(p)], 'seal mismatch')
        report[f'cross{length}'] = compare(*paths)
        if n == 5:
            ref = REF5 / name
            require(sha(ref) == DIGEST[length], 'reference changed')
            for path in paths:
                report[f'{path.parent}{length}'] = compare(path,ref)
    maxima = [max(row[k] for test in report.values() for row in test.values())
              for k in ('max_abs','max_scaled')]
    passed = bool(max(maxima)<=1.e-9)
    with open('errors.json','x') as stream:
        json.dump(dict(passed=passed, errors=report), stream, allow_nan=False, indent=2)
    print('max_abs %.12g max_scaled %.12g %s' % (*maxima,'PASS' if passed else 'FAIL'))
    require(passed, 'curve regression')


if __name__ == '__main__':
    n = int(sys.argv[1])
    require(n in (5,7), 'invalid size')
    {'weights':audit_weights,'run':run}[sys.argv[2]](n)
