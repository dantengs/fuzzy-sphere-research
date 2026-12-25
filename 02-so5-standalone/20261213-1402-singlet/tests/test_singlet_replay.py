"""Check independent fixed-field Fock propagation and oblique overlap geometry."""
import unittest
import numpy as np
from validation import fock, path, singlet_overlap, singlet_paths


class SingletReplay(unittest.TestCase):
    def test_oblique(self):
        rng = np.random.default_rng(153)
        left,right = (np.linalg.qr(rng.normal(size=(6,3))+1j*rng.normal(size=(6,3)))[0]
                      for _ in range(2))
        d = right @ np.linalg.solve(left.conj().T@right,left.conj().T)
        rotations = path.bridges(3,.9)
        got = singlet_overlap.geometry(d,rotations)
        det = abs(np.linalg.det(left.conj().T@rotations@right))**2
        for j,x in enumerate(det):
            self.assertAlmostEqual(got["d"+str(j)],x)
        self.assertAlmostEqual(got["r_geom"],det[0]/(det[0]+.125*sum(det[1:])))
        with self.assertRaises(ArithmeticError):
            singlet_overlap.geometry(np.eye(6),rotations)

    def test_complex_fock(self):
        rng = np.random.default_rng(103)
        n = 2
        fields = rng.standard_normal((32,48))
        b = path.layers(n,1.,.04,fields)
        z = fock.trial(n)
        op = fock.contact(n,(n,n),1.)[1][0]
        def transfer(i,j):
            t = path.exterior(path.segment(b,i,j),n)
            return np.kron(t,t)
        got = singlet_paths.evaluate(n,fields,0.)
        den = z @ transfer(0,32) @ z
        self.assertAlmostEqual(got["weight"],1.)
        self.assertAlmostEqual(got["target"],np.log(abs(den)),places=10)
        for j in (0,8,16):
            x,y = 16-j,16+j
            l,r = z @ transfer(y,32),transfer(0,x) @ z
            np.testing.assert_allclose(got["two"][j,0,0],
                        l @ op @ transfer(x,y) @ op @ r / den,rtol=1e-10)
            np.testing.assert_allclose(got["one"][x,0],
                        z @ transfer(x,32) @ op @ r / den,rtol=1e-10)
