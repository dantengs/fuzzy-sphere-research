"""Run only from an approved immutable cluster snapshot."""
import os
import sys


def run(target, key):
    import io
    import traceback
    import resource
    import time
    import numpy as np
    import scipy
    import nacl
    from nacl.public import PublicKey, SealedBox
    from model import CHAINS, BLOCKS, BATCH, GRID, SEED
    from sampler import sample
    from estimator import measure
    from spectrum import analyze

    box = SealedBox(PublicKey(bytes.fromhex(key)))

    def save(name, **items):
        buf = io.BytesIO()
        np.savez(buf, **items)
        with open(name+'.box', 'xb') as f:
            f.write(box.encrypt(buf.getvalue()))
            f.flush()
            os.fsync(f.fileno())

    os.mkdir(target, 0o700)
    os.chdir(target)
    start = time.monotonic()
    try:
        import json
        np.seterr(over='raise', invalid='raise', divide='raise')
        save('environment', versions=[sys.version, np.__version__, scipy.__version__,
                                      nacl.__version__], grid=GRID, seed=SEED)
        for i, params in enumerate(GRID):
            raw = np.empty((CHAINS, BLOCKS, 2, 4, 4), complex)
            mass = np.empty((CHAINS, BLOCKS, 4))
            for j in range(CHAINS):
                rng = np.random.Generator(np.random.PCG64([SEED, i, j]))
                for b in range(BLOCKS):
                    data = measure(*sample(rng, *params))
                    if not np.isfinite(data).all():
                        raise ArithmeticError
                    raw[j, b] = data.mean(axis=0)
                    mass[j, b] = abs(data[:, 0].diagonal(axis1=1, axis2=2)).mean(axis=0)
                save(f'blocks-{i}-{j}', raw=raw[j], mass=mass[j], draws=BATCH)
            result = analyze(raw, mass)
            save(f'prediction-{i}', payload=json.dumps(
                result, default=lambda a: a.tolist(), allow_nan=False))
        save('complete', seconds=time.monotonic()-start,
             usage=list(resource.getrusage(resource.RUSAGE_SELF)))
    except BaseException:
        save('failure', diagnostic=traceback.format_exc())
        raise


if __name__ == '__main__':
    public = os.dup(1)
    with open(os.devnull, 'w') as sink:
        for fd in (1, 2):
            os.dup2(sink.fileno(), fd)
    ok = False
    try:
        if len(sys.argv) == 4 and sys.argv[1] == 'authorized-mc':
            run(sys.argv[2], sys.argv[3])
            ok = True
    except BaseException:
        pass
    os.write(public, b'{"process":"sealed"}\n' if ok else b'{"process":"failed"}\n')
    sys.exit(0 if ok else 1)
