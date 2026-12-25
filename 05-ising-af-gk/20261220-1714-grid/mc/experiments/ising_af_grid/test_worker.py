"""Disposable module imports and artificial arrays only."""
from contextlib import contextmanager
from unittest import TestCase
from unittest.mock import patch
import sys
from pathlib import Path
import numpy as np
from cell import canonical, cell, streams
from transport import encode, decode


@contextmanager
def isolated(x):
    original = Path.read_bytes

    def staged(path):
        return canonical(x) if path.name == 'cell.json' else original(path)

    with patch.dict(sys.modules), patch.object(Path,'read_bytes',staged):
        for name in ('model','evidence','spectrum','audit'):
            sys.modules.pop(name,None)
        import model, evidence, spectrum
        yield model, evidence, spectrum


def stub_eigh(a):
    d = a.diagonal()
    if not np.array_equal(a,np.diag(d)):
        raise ValueError('dummy diagonal only')
    order = np.argsort(d)
    return d[order],np.eye(len(d))[:,order]


class WorkerTests(TestCase):
    def test_identity_and_wire(self):
        for n in (2,3):
            x = cell(0,n,2)
            with isolated(x) as (m,e,s), patch.multiple(
                    np.linalg, eigh=stub_eigh, eigvalsh=lambda a:stub_eigh(a)[0]):
                meta = s.identity('dummy',3)
                self.assertEqual(meta['streams'],streams(x,3))
                self.assertEqual(meta['cell'],x)
                widths = [2,1,1] if n == 2 else [2,1,1,2,1,1]
                names = ['L0+','L0-','L1-'] if n == 2 else [
                    'L0+','L1+','L2+','L0-','L1-','L2-']
                self.assertEqual(tuple(widths),m.WIDTHS)
                self.assertEqual(tuple(names),m.LABELS)
                values = 30.+np.arange(sum(widths))
                def groups(a):
                    return {label:sorted(v) for label,v in
                            zip(names,np.split(a,np.cumsum(widths)[:-1]))}
                finite = []
                for t in (.02,.04):
                    weights = np.exp(-t*values)
                    finite.append(dict(beta=t,G=np.diag(weights),K=np.diag(weights*values),
                                       metric=groups(weights),roots=groups(values)))
                matrices = dict(H0=np.diag(values),projected=groups(values),finite=finite)
                counts = ({'L0+':2,'L0-':1,'L1+':0,'L1-':3} if n==2 else
                          dict(zip(names,[2,3,5,2,3,5])))
                keys = ('hermiticity commutators orthonormality projection completeness '
                        'eigenpairs imaginary exponential spectral').split()
                diag = dict(cell=x,dimension=sum(counts.values()),multiplicities=counts,
                            residuals=dict.fromkeys(keys,0),failures=[])
                full, mat, diag = decode(encode([groups(values),matrices,diag]))
                e.check_ed(full,mat,diag)
                with self.assertRaises(ValueError):
                    e.check_ed(full,mat,dict(diag,cell=cell(1,n,2)))
                full['L0+'][0] += 8e-11
                for obj in [mat['projected']]+[f['roots'] for f in mat['finite']]:
                    old = obj['L0+'][0]
                    obj['L0+'][0] -= 8e-11
                    with self.assertRaises(ValueError):
                        e.check_ed(full,mat,diag)
                    obj['L0+'][0] = old

    def test_dummy_polynomial_insertions(self):
        from estimator import measure
        rng = np.random.default_rng(69396)
        for n in (2,3):
            left = np.eye(2*n,dtype=complex)[:,:n]
            right = left.copy()
            right[:,0] = np.eye(2*n)[:,-1]
            t = rng.normal(size=(2*n,2*n))
            result = measure(left[None,None],right[None,None],t,np.zeros((n,)*4),np.eye(1))
            self.assertEqual(result[0,0,0,0],0)
            self.assertAlmostEqual(result[0,1,0,0],t[0,-1])
