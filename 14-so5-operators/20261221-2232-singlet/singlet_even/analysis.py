"""PQMC combined.npz adapter. Row 0 is full. Row i+1 omits chain i."""
from hashlib import sha256
from math import prod
from pathlib import Path
import sys

import numpy as np


def _engine():
    # Frozen sources are vendored unchanged. expanded imports its sibling
    # moments by its original absolute name. Scope this alias to this import.
    root = Path(__file__).resolve().parent
    for name, value in (
        ("frozen/expanded.py", "55039da0bf11c2a6f332253d0bf461c17561d6ca81b90b164fc94cc0a1943f6b"),
        ("frozen/moments.py", "eb23f5844058557961e5a1ba66a7dcfbfd2cf9468aa9bbbaa777a01b51f27ced"),
        ("blind2/extract.py", "3562de2c9169e9238af80e3f66fa7a7eacac511a039d41090a80864b154d6e99"),
    ):
        if sha256((root/name).read_bytes()).hexdigest() != value:
            raise ImportError("changed estimator: "+name)
    from .frozen import moments
    if Path(moments.raw.__file__).resolve() != root/"blind2/extract.py":
        raise ImportError("unexpected current estimator")
    prior = sys.modules.get("moments")
    sys.modules["moments"] = moments
    try:
        from .frozen import expanded
    finally:
        if prior is None:
            del sys.modules["moments"]
        else:
            sys.modules["moments"] = prior
    return expanded


E = _engine()
CHAINS = E.RULES["chains"]


def modes(n):
    """Measured V_k order. The frozen fit discards only V0."""
    if type(n) is not int or n < 5:
        raise ValueError("n must supply at least two non-contact channels")
    return tuple(range(0, n, 2))


def shapes(n, *, current=True, energy=True):
    d = len(modes(n))
    out = dict(one=(12,d), late=(12,d), two=(12,d,d), conn=(12,d,d))
    if current:
        out["j"] = (12,)
    if energy:
        out["energy"] = ()
    return out


def family_size(n, **options):
    """Both real and imaginary components. The disconnected product is diagnostic."""
    return 2*sum(prod(s) for s in shapes(n, **options).values())


def _array(source, key, shape, *, real=False):
    x = np.asarray(source[key])
    if x.shape != shape or x.dtype.kind not in "fc":
        raise ValueError("invalid layout: "+key)
    y = np.ascontiguousarray(x.real, dtype=np.float64) if real else x
    if not np.isfinite(y).all():
        raise ValueError("nonfinite data: "+key)
    return y


def validate_family(n, source, **options):
    """Separate raw comparison check. Only use outside the blind fit."""
    for k, shape in shapes(n, **options).items():
        _array(source, k, (CHAINS+1,)+shape)
    return family_size(n, **options)


def prepare(n, source, *, relatives=None):
    """Accept the p05 weighted combined arrays after each connected subtraction."""
    if relatives is not None and tuple(relatives) != modes(n):
        raise ValueError("wrong relative-angular-momentum order")
    layout = shapes(n)
    c, j = (_array(source, k, (CHAINS+1,)+layout[k], real=True) for k in ("conn", "j"))
    return dict(c=c[0], j=j[0], loo_c=c[1:], loo_j=j[1:])


def predict(n, handoff):
    if set(handoff) != {"c","j","loo_c","loo_j"}:
        raise ValueError("only real connected singlet and current are permitted")
    return E.extract_mc(n, **handoff)


def exact(n, conn, j):
    return E.extract(n, conn, j)
