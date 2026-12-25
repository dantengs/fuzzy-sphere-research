"""Exact centered Gaussian transfer in the fixed valley-0 sector.

The spin parameter s=0,1 fixes N_up=n+s, N_down=n-s. In each block
r=s..n the four flavor counts are (r,n+s-r,n-r,r-s). Each axis uses
ascending integer orbital masks and the last axis varies fastest.
"""
import ctypes as ct
from functools import lru_cache
from math import comb, sqrt
from pathlib import Path
from threading import Lock
from weakref import finalize
import numpy as np


def dimension(n, spin):
    return sum(comb(n, k)**2*comb(n, k-spin)**2 for k in range(spin,n+1))


def trial(n):
    x = np.zeros(dimension(n, 0), np.complex128)
    # r=n is one-dimensional. In this basis the filled determinant has
    # the same sign as up0 followed by down1 in spin-major order.
    x[-1] = 1.
    return x


@lru_cache(maxsize=1)
def lib():
    so = ct.CDLL(str(Path(__file__).resolve().with_name("libtg.so")))
    p, i, f, e = ct.c_void_p, ct.c_int, ct.c_double, ct.POINTER(ct.c_char)
    so.tg_create.argtypes = [i, i, f, p, p, i, ct.POINTER(i), e]
    so.tg_create.restype = p
    so.tg_free.argtypes = [p]
    so.tg_free.restype = None
    so.tg_steps.argtypes = [p,p,i,e]
    so.tg_steps.restype = i
    so.tg_operator.argtypes = [p,i,p,i,p,p,e]
    so.tg_operator.restype = i
    return so


def check_ket(x, dim, writable=False):
    if not isinstance(x, np.ndarray) or x.dtype != np.complex128 or x.shape != (dim,):
        raise ValueError("expected a complex128 ket in the specified spin/valley sector")
    if not x.flags.c_contiguous or not x.flags.aligned or (writable and not x.flags.writeable):
        raise ValueError("invalid memory layout or read-only ket")
    if not np.isfinite(x).all():
        raise FloatingPointError("nonfinite ket")


@lru_cache(None)
def pair_weights(n, k):
    from exact.basis import pair_coefficients
    if k not in range(0, n, 2):
        raise ValueError("inadmissible singlet relative momentum")
    w = np.zeros((2*(n-1-k)+1, n, n))
    for t, terms in enumerate(pair_coefficients(n,k)):
        for i,j,value in terms:
            w[t,i,j] = value
    return w


@lru_cache(None)
def current_weights(n, m):
    if m not in (-1,0,1):
        raise ValueError("inadmissible current component")
    w = np.zeros((1,n,n))
    s = (n-1)/2
    for j in range(n):
        if not 0 <= j+m < n:
            continue
        coeff = (j-s if m==0 else -m*sqrt((s-m*(j-s))*(s+1+m*(j-s))/2))
        w[0,j+m,j] = sqrt(3)/(s+1)*coeff
    return w


class Transfer:
    def __init__(self, n, spin, dt=.04, threads=1):
        if (type(n) is not int or not 2 <= n <= 8 or spin not in (0,1) or
                type(threads) is not int or not 1 <= threads <= 256 or
                not np.isfinite(dt) or dt <= 0):
            raise ValueError("unsupported transfer parameters")
        self.n, self.spin, self.dt = n, spin, float(dt)
        self.dim = dimension(n, spin)
        self._mutex = Lock()
        z,w = [np.ascontiguousarray(v, dtype=np.float64)
               for v in np.polynomial.legendre.leggauss(n)]
        err = ct.create_string_buffer(256)
        actual = ct.c_int()
        p = lib().tg_create(n, spin, dt, z.ctypes.data, w.ctypes.data, threads,
                            ct.byref(actual), err)
        if not p:
            raise RuntimeError(err.value.decode())
        self._p = p
        finalize(self, lib().tg_free, p)
        if actual.value != self.dim:
            raise RuntimeError("flavor-sector dimension mismatch")

    def advance(self, x, steps=1):
        """In-place, centered scalar exp(+2*(2*n-1)*dt) retained per slice."""
        check_ket(x, self.dim, True)
        if type(steps) is not int or not 0 <= steps < (1<<31):
            raise ValueError("invalid step count")
        err = ct.create_string_buffer(256)
        with self._mutex:
            if lib().tg_steps(self._p, x.ctypes.data, steps, err):
                raise RuntimeError(err.value.decode())
        check_ket(x, self.dim)
        return x

    def apply(self, x, mode, component=0):
        """P gives O_k, Q gives the M current, density gives H+O_0."""
        if self.spin != 0:
            raise ValueError("all insertions start in the spin-balanced sector")
        check_ket(x, self.dim)
        code = {"P":0, "Q":1, "density":2}[mode]
        if mode == "density" and component != 0:
            raise ValueError("contact interaction uses k=0")
        w = (current_weights if mode=="Q" else pair_weights)(self.n,component)
        y = np.zeros(dimension(self.n, int(mode=="Q")), dtype=np.complex128)
        err = ct.create_string_buffer(256)
        if lib().tg_operator(self._p, code, w.ctypes.data, len(w),
                             x.ctypes.data, y.ctypes.data, err):
            raise RuntimeError(err.value.decode())
        check_ket(y, len(y))
        return y
