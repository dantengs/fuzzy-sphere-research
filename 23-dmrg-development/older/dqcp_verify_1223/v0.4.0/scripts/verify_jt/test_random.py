"""Test the sector split on deliberately mixed states against explicit Fock action."""
from collections import Counter
from functools import partial
from tempfile import TemporaryDirectory
import json
import os
import sys

import numpy as np

from fsdmrg import ab, ed, verify_reduced as qr, verify_state as fock
from fsdmrg.run import op_builders
from fsdmrg.targets import TARGETS_AB
from spin_dmrg import jt_sectors, jt_verify, stream_verify as sv
from verify_join import native_advance, native_form


def check(role):
    n, g = 4, .613
    if role not in ("current", "stress"):
        raise ValueError(role)
    sector = [TARGETS_AB[role][k] for k in ("twos_a", "twos_b", "two_lz")]
    target = (2*n, *sector)
    basis = ed.sector_states(n, (2*n, sector[2], *sector[:2]))
    seed = 1223040 + int(role == "stress")
    base = op_builders(n, g)
    fixed = {**base, **jt_sectors.builders(n, target)}
    stats = Counter()
    form = native_form(sv._form, stats, True, None)
    append = partial(jt_verify.packed_append, form=form, words=64)
    assemble = native_advance(stats)
    with TemporaryDirectory(prefix="qr-random-") as tmp:
        d = ab.make_driver(n, *sector, scratch=tmp, n_threads=int(os.environ["SLURM_CPUS_PER_TASK"]),
                           stack_mem=1 << 30, n_mkl_threads=1)
        d.bw.b.Random.rand_seed(seed)
        ket = d.get_random_mps(tag="KET", bond_dim=4096, center=0, dot=1, full_fci=False)
        vector = fock._expand(d, ket, "FOCK", basis, target)
        norm = np.linalg.norm(vector)
        vector /= norm
        states = [qr._state(d, ket, "QR", target)]
        rows = {}
        for key in ("H", "L2", "C2"):
            # The Fock reference is the full unmodified operator.
            action = ed.matrix(base[key](), basis) @ vector
            mean = float(vector @ action)
            residual = float(np.linalg.norm(action-mean*vector))
            if residual < .01:
                raise AssertionError(f"insufficient leakage in {role} {key}")
            op = qr._raw_mpo(d, key, fixed[key])
            for cut in (n-1, n, n+1):
                x, y = jt_verify.columns(states, target, op, append=append,
                                         assemble=assemble, cut=cut)
                length = np.linalg.norm(x)
                x, y = x/length, y/length
                value = float(np.sum(x*y))
                diff = float(np.linalg.norm(y-value*x))
                error = max(float(abs(length-norm)), abs(mean-value), abs(residual-diff))
                if not error < 1.e-10:
                    raise AssertionError((role, key, cut, length, norm, mean, value, residual, diff))
                rows[f"{key}@{cut}"] = dict(mean=mean, residual=residual, computed_mean=value,
                                            computed_residual=diff, norm=float(norm), max_error=error)
            del op
    print("RANDOM", json.dumps(dict(role=role, n=n, g=g, seed=seed, size=len(basis),
                                     rows=rows), allow_nan=False))


if __name__ == "__main__":
    check(sys.argv[1])
