"""Shared serialization. All calls inside isolated workers or custody."""
import json
import os
from pathlib import Path
import numpy as np
from cryptography.fernet import Fernet


def key(fd):
    with os.fdopen(fd, 'rb') as src:
        value = src.read(45)
    if len(value) != 44:
        raise ValueError
    return Fernet(value)


def encode(obj):
    return json.dumps(obj, default=lambda x: x.tolist(), allow_nan=False,
                      sort_keys=True, separators=(',', ':')).encode()


def unique(pairs):
    out = dict(pairs)
    if len(out) != len(pairs):
        raise ValueError
    return out


def decode(data):
    value = json.loads(data.decode('utf8'), object_pairs_hook=unique)
    encode(value)
    return value


def save(folder, name, box, value):
    data = box.encrypt(encode(value))
    with (Path(folder)/(name+'.box')).open('xb') as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    fd = os.open(folder, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def preflight():
    import sys
    import scipy
    import cryptography
    from scipy.linalg import expm
    if (sys.version_info[:3], np.__version__, scipy.__version__,
            cryptography.__version__) != ((3, 9, 25), '2.0.2', '1.13.1', '36.0.1'):
        raise RuntimeError
    box = Fernet(Fernet.generate_key())
    if box.decrypt(box.encrypt(b'probe')) != b'probe':
        raise RuntimeError
    if expm(np.zeros((3, 2, 2), complex)).shape != (3, 2, 2):
        raise RuntimeError
    return [m.__file__ for m in (np, scipy, cryptography)]
