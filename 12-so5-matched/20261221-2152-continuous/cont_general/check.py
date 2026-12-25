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


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def seal(n):
    c = 2 if n == 4 else 3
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


def direct4():
    # Entire fixed-charge Fock basis, no symmetry reduction. Propagate
    # between the two insertions in one step instead of using midpoint legs.
    from scipy.sparse.linalg import expm_multiply
    from basis import sector, contact, current, trial
    src = sector(4,4,4,0)[0]
    dst = sector(4,5,3,0)[0]
    h, ops = contact(4,src,(0,2))
    hj, _ = contact(4,dst,(0,))
    q = current(4,src,dst,0)
    v = trial(4,src)
    for length in LENGTHS:
        mid = expm_multiply(-.02*length*h, v)
        z = mid @ mid
        one,late,two,jj = [],[],[],[]
        for j in range(12):
            u = expm_multiply(-.04*(length//2-j)*h, v)
            uc = np.column_stack([op @ u for op in ops])
            r = expm_multiply(-.08*j*h,np.column_stack((u,uc)))
            one.append((u @ r[:,1:])/z)
            late.append((uc.T @ r[:,0])/z)
            two.append((uc.T @ r[:,1:])/z)
            f = q @ u
            jj.append(f @ expm_multiply(-.08*j*hj,f)/z)
        one,late,two = map(np.asarray,(one,late,two))
        np.savez(f'reference{length}.npz', one=one, late=late, two=two,
                 conn=two-late[:,:,None]*one[:,None,:], j=jj, energy=mid @ (h @ mid)/z)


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
    require(n in (4,5,8), 'invalid size')
    locked = seal(n)
    if n == 4:
        direct4()
    report = {}
    for length in LENGTHS:
        name = f'curve{length}.npz'
        paths = [Path(b)/name for b in ('main','audit')]
        for p in paths:
            require(sha(p) == locked[str(p)], 'seal mismatch')
        report[f'cross{length}'] = compare(*paths)
        if n < 8:
            ref = REF5 / name if n == 5 else Path(f'reference{length}.npz')
            if n == 5:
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
    run(int(sys.argv[1]))
