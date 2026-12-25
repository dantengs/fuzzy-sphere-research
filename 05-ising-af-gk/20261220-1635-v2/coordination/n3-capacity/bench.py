"""Allocated synthetic shape timing only. No experiment imports."""
import contextlib
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import resource
import signal
import socket
import sys
import time

import numpy as np
import scipy
from scipy.linalg import expm

clock = time.perf_counter
THREADS = ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS',
           'BLIS_NUM_THREADS', 'NUMEXPR_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')
DEPTHS = (2, 4, 4, 8)
SEED = 63009411

def spectator(d):
    # Cross product is bilinear, without conjugation. Flatten (up,down).
    rows = np.cross(d[..., ::2, None, :], d[..., None, 1::2, :])
    return rows.reshape(*d.shape[:-2], 9, 3) @ d.swapaxes(-1, -2)


def triple(a, b, c):
    return (np.cross(a, b)*c).sum(axis=-1)


def contract(left, right, field, interaction, q):
    bra = left.conj().swapaxes(-1, -2)[:, :, None]
    a, b, c = np.moveaxis(bra @ right[:, None], -1, 0)
    u, v, w = np.moveaxis(bra @ (field @ right)[:, None], -1, 0)
    g = triple(a, b, c)
    k = triple(u, b, c) + triple(a, v, c) + triple(a, b, w)
    l = spectator(left).reshape(*left.shape[:2], 54)
    r = (interaction.reshape(9, 9) @ spectator(right)).reshape(*right.shape[:2], 54)
    k += l.conj() @ r.swapaxes(-1, -2)
    return q.T @ np.stack((g, k), axis=1) @ q


def block(rng, depth):
    def noise(shape):
        return (rng.normal(size=shape)+1j*rng.normal(size=shape))*.05

    bare, up, down = noise((8, 6, 3)), noise((9, 3, 3)), noise((9, 3, 3))
    q, field, tensor = rng.normal(size=(8, 8)), noise((6, 6)), noise((3,)*4)
    f = np.eye(6)+rng.normal(size=(6, 6))*.01
    p = np.broadcast_to(np.eye(6), (1024, 6, 6))
    v = np.zeros_like(p, dtype=complex)
    steps = []
    for _ in range(depth):
        start = clock()
        a, b = rng.standard_normal((2, 1024, 9))
        z = (a+1j*b)*.12
        for i, (w, basis) in enumerate(((z, up), (-z.conj(), down))):
            v[:, i::2, i::2] = np.einsum('nr,rij->nij', w, basis)
        split = clock()
        p = f @ expm(v) @ f @ p
        end = clock()
        steps.append([split-start, end-split])
    start = clock()
    left, right = np.split(p[:, None] @ bare, 2)
    mid = clock()
    x = contract(left, right, field, tensor, q)
    end = clock()
    if x.shape != (512, 2, 8, 8) or not np.isfinite(x).all():
        raise ValueError('dummy shape or finiteness')
    avg = x.mean(axis=0)
    mass = abs(x[:, 0].diagonal(axis1=1, axis2=2)).mean(axis=0)
    if avg.shape != (2, 8, 8) or mass.shape != (8,):
        raise ValueError('reduction')
    return dict(depth=depth, steps=steps, apply=mid-start, contraction=end-mid,
                reduction=clock()-end, exponentials=1024*depth, pairs=512*8*8)


def environment():
    keys = THREADS+('SLURM_JOB_ID','SLURM_JOB_NODELIST','SLURMD_NODENAME',
                    'SLURM_CPUS_PER_TASK','SLURM_JOB_PARTITION','SLURM_MEM_PER_NODE')
    with contextlib.redirect_stdout(io.StringIO()) as buf:
        np.show_config()
        scipy.show_config()
    return dict(host=socket.gethostname(), platform=platform.platform(),
                cpu=Path('/proc/cpuinfo').read_text().split('\n\n')[0],
                affinity=sorted(os.sched_getaffinity(0)), python=sys.version,
                executable=sys.executable, flags=str(sys.flags), paths=sys.path,
                modules={m.__name__: [m.__version__, m.__file__] for m in (np, scipy)},
                config=buf.getvalue(), env={k:os.getenv(k) for k in keys},
                libraries=sorted({s.split()[-1] for s in Path('/proc/self/maps').read_text().splitlines()
                                  if '.so' in s}),
                sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())


def main():
    from checks import check
    signal.alarm(120)
    start = clock()
    if (len(sys.argv) != 3 or not os.getenv('SLURM_JOB_ID')
            or os.getenv('SLURMD_NODENAME') != sys.argv[1]
            or socket.gethostname().split('.')[0] != sys.argv[1].split('.')[0]
            or any(os.getenv(k) != '1' for k in THREADS)
            or len(os.sched_getaffinity(0)) != 1):
        raise SystemExit('allocation or threads')
    rng = np.random.Generator(np.random.PCG64(SEED))
    warmup = block(rng, 1)
    rows = [block(rng, d) for d in DEPTHS*2]
    check(rows)
    report = dict(environment=environment(), seed=SEED, warmup=warmup, blocks=rows,
                  buffer_bytes=dict(overlap=512*64*9*16, slab=1024*36*16,
                                    spectator=512*8*54*16, output=512*128*16),
                  peak_rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                  wall=clock()-start)
    with open(sys.argv[2], 'x') as out:
        json.dump(report, out, allow_nan=False)


if __name__ == '__main__':
    main()
