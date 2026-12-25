"""One exact Gaussian-averaged g=1 slice. Build libdiscrete.so with make here."""
import ctypes as ct
from functools import lru_cache
from math import comb, isfinite
from numbers import Integral, Real
from pathlib import Path
from weakref import finalize

import numpy as np


@lru_cache(maxsize=1)
def _library():
    lib = ct.CDLL(str(Path(__file__).resolve().with_name("libdiscrete.so")))
    lib.discrete_create.argtypes = [
        ct.c_int, ct.c_int, ct.c_int, ct.c_double, ct.c_void_p, ct.c_void_p,
        ct.POINTER(ct.c_int), ct.POINTER(ct.c_char),
    ]
    lib.discrete_create.restype = ct.c_void_p
    lib.discrete_destroy.argtypes = [ct.c_void_p]
    lib.discrete_destroy.restype = None
    lib.discrete_apply.argtypes = [
        ct.c_void_p, ct.c_size_t, ct.c_void_p, ct.c_void_p, ct.POINTER(ct.c_char),
    ]
    lib.discrete_apply.restype = ct.c_int
    return lib


def make_step(n, nu, nd, dt):
    """Return step(batch), applying the full palindromic transfer to each ket.

    A row stores ket coefficients in lexicographic combinations of the
    occupied up modes (outer) and down modes (inner), each with mode 2*j+v.
    Input is a C-contiguous complex128 array of shape (number_of_kets, dim).
    The returned array is independent, in the same order. No normalization
    or conjugation of ket coefficients is performed.

    The transfer retains the centered-density constant. Its physical
    counterpart with that constant removed is exp(-2*(2*n-1)*dt) times
    this step, in both supported spin sectors. g is fixed to 1.
    """
    if not all(isinstance(x, Integral) and not isinstance(x, bool)
               for x in (n, nu, nd)):
        raise TypeError("n, nu and nd must be integers")
    n, nu, nd = int(n), int(nu), int(nd)
    if not 2 <= n <= 5 or (nu, nd) not in ((n, n), (n+1, n-1)):
        raise ValueError("need 2 <= n <= 5 and (nu,nd)=(n,n) or (n+1,n-1)")
    if not isinstance(dt, Real) or isinstance(dt, bool) or not isfinite(dt) or dt <= 0:
        raise ValueError("dt must be finite and positive")
    dim = comb(2*n, nu) * comb(2*n, nd)
    nodes, weights = np.polynomial.legendre.leggauss(n)
    z, w = (np.require(a, dtype=np.float64, requirements=["C", "A"])
            for a in (nodes, weights))
    lib = _library()
    error = ct.create_string_buffer(256)
    actual_dim = ct.c_int()
    handle = lib.discrete_create(n, nu, nd, float(dt), z.ctypes.data, w.ctypes.data,
                                 ct.byref(actual_dim), error)
    if not handle:
        raise RuntimeError(error.value.decode())
    if actual_dim.value != dim:
        lib.discrete_destroy(handle)
        raise RuntimeError("inconsistent Fock dimension")

    def step(batch):
        x = np.asarray(batch)
        if x.ndim != 2 or x.shape[1] != dim:
            raise ValueError(f"need shape (nvec, {dim})")
        if x.dtype != np.complex128 or not x.flags.c_contiguous:
            raise TypeError("expected C-contiguous complex128 ket rows")
        if not x.flags.aligned:
            x = np.require(x, requirements=["A", "C"])
        if not np.isfinite(x).all():
            raise FloatingPointError("nonfinite input to discrete step")
        out = np.empty_like(x, order="C")
        message = ct.create_string_buffer(256)
        if lib.discrete_apply(handle, len(x), x.ctypes.data, out.ctypes.data, message):
            raise RuntimeError(message.value.decode())
        if not np.isfinite(out).all():
            raise FloatingPointError("nonfinite output of discrete step")
        return out

    finalize(step, lib.discrete_destroy, handle)
    return step
