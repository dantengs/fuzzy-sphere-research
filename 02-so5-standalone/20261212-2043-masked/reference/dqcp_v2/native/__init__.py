"""C ABI loader for the v2 quadrature layer. Libraries are built independently."""
import ctypes
from functools import lru_cache
import os
from pathlib import Path
import sys

import numpy as np


def _library_path():
    configured = os.environ.get("DQCP_V2_LAYER_LIB")
    if configured:
        return Path(configured).expanduser().resolve()
    filename = {"win32": "dqcp_v2_layer.dll", "darwin": "libdqcp_v2_layer.dylib"}.get(
        sys.platform, "libdqcp_v2_layer.so"
    )
    return Path(__file__).with_name(filename)


@lru_cache(maxsize=8)
def _load(path):
    try:
        dll = ctypes.CDLL(str(path))
        version = dll.dqcp_v2_layer_abi
        version.restype = ctypes.c_int
        version.argtypes = []
        abi = version()
        if abi != 1:
            raise RuntimeError(f"unsupported dqcp_v2 layer ABI {abi} in {path} (expected 1)")
        layer = dll.dqcp_v2_layer
    except (OSError, AttributeError) as exc:
        raise RuntimeError(f"cannot load the dqcp_v2 C++ layer from {path}: {exc}") from exc
    ptr = ctypes.c_void_p
    layer.argtypes = [ctypes.c_int, ctypes.c_int, ptr, ctypes.c_size_t, ptr, ptr,
                      ctypes.c_double, ctypes.c_double, ptr]
    layer.restype = ctypes.c_int
    return layer


def resolve_backend(name, has_numba):
    """Return the effective backend and the verified native library path, if used."""
    if name not in ("auto", "cpp", "numba", "numpy"):
        raise ValueError("backend must be auto, cpp, numba, or numpy")
    if name in ("auto", "cpp"):
        path = _library_path()
        if name == "cpp" or os.environ.get("DQCP_V2_LAYER_LIB") or path.exists():
            _load(path)
            return "cpp", path
        name = "numba" if has_numba else "numpy"
    if name == "numba" and not has_numba:
        raise RuntimeError("the requested Numba layer backend requires numba")
    return name, None


def quadrature_layer(path, prop, fields):
    x = np.ascontiguousarray(fields, dtype=np.float64)
    u = np.ascontiguousarray(prop.u_hat, dtype=np.complex128)
    rho = np.ascontiguousarray(prop.rho, dtype=np.float64)
    points = prop.n * (2 * prop.n - 1)
    if x.ndim != 2 or u.shape != (points, prop.n) or rho.shape != (points,):
        raise ValueError("quadrature arrays do not match the layer dimensions")
    out = np.empty((len(x), 2 * prop.n, 2 * prop.n), dtype=np.complex128)
    if not len(x):
        return out
    if max(prop.n, len(x)) > np.iinfo(np.int32).max:
        raise ValueError("C++ layer dimensions exceed the supported C int range")
    rc = _load(path)(prop.n, len(x), x.ctypes.data, x.shape[1], u.ctypes.data,
                     rho.ctypes.data, prop.g, prop.dt, out.ctypes.data)
    if rc == 2:
        raise ValueError("auxiliary fields must be finite")
    if rc == 3:
        raise FloatingPointError("nonfinite C++ quadrature propagation layer")
    if rc == 4:
        raise MemoryError("unable to allocate the C++ quadrature workspace")
    if rc:
        raise ValueError(f"invalid arguments to C++ quadrature layer (status {rc})")
    return out
