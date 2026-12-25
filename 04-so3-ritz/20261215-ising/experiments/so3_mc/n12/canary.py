"""Infrastructure-only synthetic probe. No physical inputs or observables."""
import base64
import json
import os
from pathlib import Path
import sys


def run(label, out):
    import numpy as np
    import scipy
    import numba
    from cryptography.fernet import Fernet, InvalidToken
    assert label == "fixture" and sys.flags.isolated and sys.flags.no_site and __debug__
    assert not (Path.cwd()/"inputs").exists()
    assert not list(Path.cwd().glob("**/ed.py"))
    assert not list(Path.cwd().glob("**/reference.py"))
    assert not list(Path.cwd().glob("**/operators.py"))
    assert numba.get_num_threads() == 1
    assert all(os.environ[k] == "1" for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS",
               "NUMBA_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS",
               "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"))
    cipher = Fernet(Fernet.generate_key())
    b = cipher.encrypt(b"fixture")
    assert cipher.decrypt(b) == b"fixture"
    corrupted = bytearray(base64.urlsafe_b64decode(b))
    corrupted[-33] ^= 1
    for invalid in (b[:12]+b"!"+b[13:], base64.urlsafe_b64encode(corrupted)):
        try:
            cipher.decrypt(invalid)
        except InvalidToken:
            pass
        else:
            raise RuntimeError("tamper not rejected")
    for op in (lambda p: p.read_bytes(), lambda p: os.listdir(p)):
        try:
            op(Path.cwd().parent/"__synthetic_probe__")
        except PermissionError:
            continue
        raise RuntimeError("unexpected read")
    arr = np.arange(20, dtype=np.float64).reshape(4, 5)
    np.savez_compressed(out/"raw.npz", values=arr)
    with np.load(out/"raw.npz", allow_pickle=False) as z:
        assert arr.tobytes() == z["values"].tobytes()
    (out/"audit.json").write_text(json.dumps(dict(type="fixture", isolated=True,
        tamper_rejected=True, mac_checked=True, numba=numba.__version__, numpy=np.__version__, scipy=scipy.__version__)))
