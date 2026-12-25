"""Read operator Terms exported from FuzzifiED/Tcc (text: re im k1 o1 k2 o2 ...), normal order into Op.

FuzzifiED convention: k=1 creation, k=0 annihilation, k=-1 identity sentinel; orbitals 1-based
o = 4(m-1)+f, identical to fsdmrg.model (0-based o-1).
"""
from __future__ import annotations

from .model import Op


def _normal_order(coeff, ops, acc):
    """ops: list of (kind, site); accumulate coeff * product into acc dict {tuple(ops): coeff}
    in normal order (creators left), using {c_i, c+_j} = delta_ij."""
    for i in range(len(ops) - 1):
        (k1, s1), (k2, s2) = ops[i], ops[i + 1]
        if k1 == 0 and k2 == 1:                        # c_a c+_b = delta_ab - c+_b c_a
            swapped = ops[:i] + [ops[i + 1], ops[i]] + ops[i + 2:]
            _normal_order(-coeff, swapped, acc)
            if s1 == s2:
                _normal_order(coeff, ops[:i] + ops[i + 2:], acc)
            return
    key = tuple(ops)
    acc[key] = acc.get(key, 0.0) + coeff


def read_terms(path) -> Op:
    acc = {}
    for line in open(path):
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split()
        re_, im_ = float(f[0]), float(f[1])
        if abs(im_) > 1e-12:
            raise ValueError(f"complex coefficient in {path}: {line}")
        c = [int(x) for x in f[2:]]
        ops = [(c[i], c[i + 1] - 1) for i in range(0, len(c), 2) if c[i] != -1]
        _normal_order(re_, ops, acc)
    op = Op()
    for ops, v in acc.items():
        kinds = [k for k, _ in ops]
        sites = [s for _, s in ops]
        if not ops:
            op.const += v
        elif kinds == [1, 0]:
            op.add_one(sites[0], sites[1], v)
        elif kinds == [1, 1, 0, 0]:
            op.add_two(*sites, v)
        elif len(ops) == 4 and kinds.count(1) == 2:
            raise ValueError(f"unexpected order {kinds}")
        else:
            raise ValueError(f"unsupported operator string {ops}")
    return op.pruned(1e-15)
