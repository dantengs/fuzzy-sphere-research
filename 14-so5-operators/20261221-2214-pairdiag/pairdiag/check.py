"""No spectral data or current fields are loaded. Report criteria only."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

PROJECT = Path(__file__).resolve().parents[2]
REF = {
    5: (PROJECT / 'ed01/continuum',
        '5afeee0923ebb819d5e5d67981a5ada348be625c8837307339fbba3099174019',
        '3ce6532516289bd06ccfad26dc70e4c712b52774b6624fbedd64f38cfdf59f1b'),
    8: (PROJECT / 'cont_general/r1/attempt-43228/N8/main',
        'fe35077fb42fffcc5bca92b295b636fdbed37b70062084463637940c9ed2f9e1',
        '7a1ded2ba89f1f29fbbb73227b855dab9cc53ca4d1a9e9c55604d2028b73bcab'),
}
BRANCHES = ('main', 'audit')
LENGTHS = (200, 300)
MODES = ('mirror', 'fixed')
FIELDS = ('one', 'late', 'two', 'conn')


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


def path(branch,mode,length):
    name = f'curve{length}.npz' if mode == 'mirror' else f'P{length//50}.npz'
    return Path(branch)/mode/name


def seal(n):
    c = len(range(0,n,2))
    shapes = [(12,c),(12,c),(12,c,c),(12,c,c)]
    hashes = {}
    for a,branch in enumerate(BRANCHES):
        for mode in MODES:
            (Path(branch)/mode).mkdir(parents=True)
            for length in LENGTHS:
                raw = np.loadtxt(f'{mode}{length}_{a}.txt')
                require(raw.shape == (12,2*c+2*c*c) and np.isfinite(raw).all(),'raw rows')
                arrays = {}
                pos = 0
                for key,shape in zip(FIELDS,shapes):
                    width = int(np.prod(shape[1:]))
                    arrays[key] = raw[:,pos:pos+width].reshape(shape)
                    pos += width
                dest = path(branch,mode,length)
                np.savez(dest, **arrays)
                hashes[str(dest)] = sha(dest)
    write('sealed.json',hashes)
    return hashes


def reference5():
    # Independent unreduced scalar basis. A single exp(-tau H) between
    # the two insertions (or identities) evaluates the original ratio.
    from scipy.sparse.linalg import expm_multiply
    from basis import sector, contact, trial
    np.random.seed(20261221)  # optional internal SciPy norm estimation
    src = sector(5,5,5,0)[0]
    h, ops = contact(5,src,(0,2,4))
    trial5 = trial(5,src)
    (Path('direct')/'fixed').mkdir(parents=True)
    for length in LENGTHS:
        u = expm_multiply(-.02*length*h,trial5)
        u /= np.linalg.norm(u)
        bare = np.column_stack([u]+[v @ u for v in ops])
        gram = []
        for j in range(12):
            b = bare.T @ expm_multiply(-.08*j*h,bare)
            require(np.isfinite(b).all() and b[0,0]>0.,'direct denominator')
            gram.append(b/b[0,0])
        g = np.array(gram)
        one,late,two = g[:,0,1:],g[:,1:,0],g[:,1:,1:]
        np.savez(path('direct','fixed',length),one=one,late=late,two=two,
                 conn=two-late[:,:,None]*one[:,None,:])


def compare(left,right,original=False,zero=False):
    errors = {}
    with np.load(left,allow_pickle=False) as x, np.load(right,allow_pickle=False) as y:
        require(tuple(x.files)==FIELDS,'fields')
        for key in FIELDS:
            a,b = x[key], y[key]
            if original:
                a = a[:,:3] if a.ndim==2 else a[:,:3,:3]
            if zero:
                a,b = a[:1],b[:1]
            require(a.shape==b.shape and a.dtype==b.dtype==np.float64,'shape')
            d = np.abs(a-b)
            require(np.isfinite(d).all(),'nonfinite difference')
            errors[key] = dict(max_abs=float(np.max(d)),
                               max_scaled=float(np.max(d/np.maximum(1.,np.abs(b)))))
    return errors


def check(n):
    hashes = seal(n)
    if n == 5:
        reference5()
    for p,digest in hashes.items():
        require(sha(Path(p))==digest,'seal mismatch')
    report = {}
    for i,length in enumerate(LENGTHS):
        original = REF[n][0] / f'curve{length}.npz'
        require(sha(original)==REF[n][i+1],'original digest')
        for mode in MODES:
            report[f'cross_{mode}_{length}'] = compare(*(path(b,mode,length) for b in BRANCHES))
        for b in BRANCHES:
            mirror,fixed = (path(b,mode,length) for mode in MODES)
            report[f'{b}_original_{length}'] = compare(mirror,original,original=True)
            report[f'{b}_j0_{length}'] = compare(mirror,fixed,zero=True)
            if n==5:
                report[f'{b}_fixed5_{length}'] = compare(fixed,path('direct','fixed',length))
    ok = all(max(row.values())<=1.e-9 for test in report.values() for row in test.values())
    write('checks.json',dict(passed=ok,errors=report))
    require(ok,'pair diagnostics')
    print('PAIRS PASS')


if __name__ == '__main__':
    n = int(sys.argv[1])
    require(n in REF,'unregistered size')
    {'weights':audit_weights,'run':check}[sys.argv[2]](n)
