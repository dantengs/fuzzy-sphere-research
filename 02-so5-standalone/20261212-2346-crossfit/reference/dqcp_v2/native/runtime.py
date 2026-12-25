"""Independent selection of the slice sampler and measurement implementations."""
import ctypes as ct
from functools import lru_cache
from hashlib import sha256
import os
from pathlib import Path


def tensor_mode():
    mode = os.getenv("DQCP_V2_TENSOR_MODE", "guarded")
    if mode not in ("guarded", "plain"):
        raise ValueError("DQCP_V2_TENSOR_MODE must be guarded or plain")
    return mode


def _numpy_openblas():
    import numpy  # Ensure NumPy's BLAS is loaded before enumerating libraries.
    from threadpoolctl import threadpool_info
    libs = {p["filepath"] for p in threadpool_info()
            if p["internal_api"] == "openblas" and p.get("filepath")}
    preferred = {p for p in libs if any(part.lower() in ("numpy", "numpy.libs")
                                        for part in Path(p).parts)}
    if not preferred:
        # A system OpenBLAS shared with NumPy can live outside site-packages.
        preferred = {p for p in libs if "scipy.libs" not in Path(p).parts}
    if len(preferred) != 1:
        raise RuntimeError("cannot identify NumPy's OpenBLAS library for dqcp_v2 compute")
    return preferred.pop()


@lru_cache(maxsize=8)
def _load(path):
    try:
        dll = ct.CDLL(str(path))
        dll.dqcp_v2_compute_abi.argtypes = []
        dll.dqcp_v2_compute_abi.restype = ct.c_int
        if dll.dqcp_v2_compute_abi() != 1:
            raise RuntimeError(f"unsupported dqcp_v2 compute ABI in {path}")
        for symbol in ("history", "local_pass", "spin", "spin_current"):
            getattr(dll, "dqcp_v2_" + symbol)
        err = dll.dqcp_v2_transport_error
        err.argtypes, err.restype = [], ct.c_char_p
        init = dll.dqcp_v2_init_blas
        init.argtypes, init.restype = [ct.c_char_p], ct.c_int
        blas = _numpy_openblas()
        if init(os.fsencode(blas)):
            raise RuntimeError(f"cannot bind {blas} ({err().decode(errors='replace')})")
        dll.blas_path = blas
        dll.sha256 = sha256(path.read_bytes()).hexdigest()
        return dll
    except (OSError, AttributeError) as exc:
        raise RuntimeError(f"cannot load dqcp_v2 compute library {path} ({exc})") from exc


def _path():
    config = os.environ.get("DQCP_V2_COMPUTE_LIB")
    if config:
        return Path(config).expanduser().absolute()
    return Path(__file__).with_name("libdqcp_v2_compute.so")


def get_library():
    return _load(_path())


def _resolve(backend, key, supported):
    name = os.environ.get(key, "auto") if backend is None else backend
    if name not in ("auto", "python", "cpp"):
        raise ValueError(f"{key} must be auto, python or cpp")
    if name == "python":
        return name
    if not supported:
        if name == "cpp":
            if key == "DQCP_V2_MEASUREMENT_BACKEND":
                raise ValueError("C++ spin multiplets require N >= 2")
            raise ValueError("C++ sampling requires Gaussian slice pCN")
        return "python"
    if name == "auto" and not os.getenv("DQCP_V2_COMPUTE_LIB") and not _path().exists():
        return "python"
    get_library()  # Explicit requests and incompatible libraries must fail visibly.
    return "cpp"


def resolve_sampler(backend=None, *, supported=True):
    return _resolve(backend, "DQCP_V2_SAMPLER_BACKEND", supported)


def resolve_measurement(backend=None, *, supported=True):
    return _resolve(backend, "DQCP_V2_MEASUREMENT_BACKEND", supported)


def compute_provenance(sampler_backend, measurement_backend):
    info = dict(sampler_backend=sampler_backend, measurement_backend=measurement_backend,
                tensor_mode=tensor_mode() if measurement_backend == "cpp" else None)
    if "cpp" in (sampler_backend, measurement_backend):
        dll = get_library()
        info.update(compute_library=dll._name, compute_library_sha256=dll.sha256,
                    compute_abi=dll.dqcp_v2_compute_abi(), openblas_library=dll.blas_path)
    return info
