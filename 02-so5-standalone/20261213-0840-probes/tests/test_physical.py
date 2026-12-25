"""Independent half-filled matrix elements, including time order and signs."""
from math import sqrt
import unittest

import numpy as np

from frontend import physical, vertices
from validation import fock as f
from validation.path import exterior, layers, segment
from validation.variational import CHANNELS, pair_symmetries


def reference(n, g):
    """No production vertices or Wick contractions enter these matrices."""
    counts = n, n
    h, p = f.contact(n, counts, g, contact_only=True)
    h1, p1 = f.contact(n, (n+1,n-1), g, contact_only=True)
    ys = {(l,m):y for l,m,y in f.projected(n)}

    def flip(y, v=f.Z, offset=0):
        return f.bilinear(n, (n+offset,n-offset), np.kron(y,v), 0, 1)

    def z(y, offset):
        nn = n+offset, n-offset
        a = np.kron(y,f.Z)
        return f.bilinear(n,nn,a,0,0)-f.bilinear(n,nn,a,1,1)

    jgroup = []
    a = ys[0,0]
    for m in range(-2,3):
        b = ys[2,m]
        j = flip(b,f.I)
        wedge = .5*(flip(a)@z(b,0)+z(b,1)@flip(a)-flip(b)@z(a,0)-z(a,1)@flip(b))
        jgroup.append((j, h1@j-j@h, wedge, p1[0]@j-j@p[0]))
    old = flip(a,offset=1)@flip(a)
    dip = sum((-1)**(1-m)/sqrt(3)*(flip(ys[1,m],offset=1)@flip(ys[1,-m]))
              for m in range(-1,2))
    # Integrate the actual local squared density, independent of the pair map.
    contact = sum((2*n-1)*w*(flip(proj,offset=1)@flip(proj)) for _,_,w,proj in f.grid(n))
    return dict(dJ=jgroup, tensor_T=[(old,dip,contact)])


def insertion(n, path, ops, a, b):
    states = f.occ(2*n,n)
    up = states.index(tuple(range(0,2*n,2)))
    dn = states.index(tuple(range(1,2*n,2)))
    full = exterior(segment(path,0,len(path)), n)
    norm = full[up,up]*full[dn,dn]
    l = exterior(segment(path,b,len(path)), n)
    r = exterior(segment(path,0,a), n)
    left = np.kron(l[up],l[dn])
    right = np.kron(r[:,up],r[:,dn])
    middle = segment(path,a,b)
    for name, rows in ops.items():
        k = CHANNELS[name][-1]
        x,y = exterior(middle,n+k), exterior(middle,n-k)
        for m, probes in enumerate(rows):
            bra = np.stack([(op@left.conj()).conj() for op in probes])
            ket = np.stack([op@right for op in probes])
            propagated = x@ket.reshape(len(probes),len(x),len(y))@y.T
            yield name, m, bra@propagated.reshape(len(probes),-1).T/norm


class Physical(unittest.TestCase):
    def test_quantum_numbers_and_rank(self):
        for n in (3,4,5,8,12):
            lift,casimir,parity,lp,lz = pair_symmetries(n)
            sz = lift(np.kron(f.Z/2,np.eye(2*n)))
            for channel, group in physical.basis(n,1.).items():
                ell,c2,sign,delta = CHANNELS[channel]
                self.assertEqual(len(group),2*ell+1)
                for idx,parts in enumerate(group):
                    self.assertEqual(len(parts),len(physical.NAMES[channel]))
                    with self.subTest(n=n,channel=channel,m=idx-ell):
                        columns = []
                        for z,(one,two) in enumerate(parts):
                            q = lift(one)+two
                            columns.append(q.toarray().ravel())
                            m = idx-ell
                            x,y = parity(one,two)
                            ladder = lp@q-q@lp
                            if m<ell:
                                t,u = group[idx+1][z]
                                ladder -= sqrt((ell-m)*(ell+m+1))*(lift(t)+u)
                            for result in (casimir(q)-c2*q, lz@q-q@lz-m*q, sz@q-q@sz-delta*q,
                                           x-sign*one, y-sign*two, ladder):
                                self.assertLess(abs(result).max(),1.e-11)
                        self.assertEqual(np.linalg.matrix_rank(np.stack(columns),tol=1.e-10),
                                         len(columns))

    def test_equaltime_and_asymmetric_half_filled(self):
        for n,g in ((3,.7),(4,1.)):
            rnd = np.random.default_rng(351+n)
            path = layers(n,g,.04,rnd.normal(size=(7,8*n*(2*n-1))))
            ops = reference(n,g)
            for a,b in ((1,4),(3,3)):
                r = segment(path,0,a)[:,::2]
                l = segment(path,b,len(path))[::2]
                fwd = segment(path,a,b)
                h = r@np.linalg.solve(l@fwd@r,l)
                packed = np.array([[fwd@h,h@fwd,fwd-fwd@h@fwd,h]])
                actual = physical.measure(n,g,packed)
                for name,m,ref in insertion(n,path,ops,a,b):
                    with self.subTest(n=n,channel=name,m=m,a=a,b=b):
                        np.testing.assert_allclose(actual[name][0,m],ref,atol=2e-11,rtol=2e-11)

    def test_trial_and_large_doublets(self):
        for n in (8,12):
            rng = np.random.default_rng(20261213+n)
            x,y = rng.normal(size=(2,1,4,2*n,2*n))
            d = np.diag([1.,0.]*n)
            packed = np.concatenate([np.array([[d,d,np.eye(2*n)-d,d]]), .1*(x+1j*y)])
            old = vertices.measure(n,1.,packed)
            full = physical.measure(n,1.,packed)
            for key,data in full.items():
                np.testing.assert_allclose(data[...,:2,:2],old[key],atol=1e-11,rtol=1e-11)
            # Independence of operators does not imply independence on a state.
            np.testing.assert_allclose(full["tensor_T"][0,:,:,2],0.,atol=1e-11)
            np.testing.assert_allclose(full["dJ"][0,:,:,2],2*n*full["dJ"][0,:,:,0],atol=1e-11)
