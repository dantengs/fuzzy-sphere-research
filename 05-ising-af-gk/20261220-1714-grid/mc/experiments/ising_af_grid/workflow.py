"""Invoked only through private supervisor pipes."""
import os
import sys
import traceback


def run(folder, run_id, box):
    import numpy as np
    from model import CHAINS, BLOCKS, GRID, N, DIM, H, boundaries, interaction, channels
    from sampler import sample
    from estimator import measure
    from spectrum import analyze, identity
    from transport import preflight, save

    save(folder, 'environment', box, dict(run=run_id, origins=preflight()))
    np.seterr(over='raise', invalid='raise', divide='raise')
    bare, q = boundaries()
    potential = interaction()
    up, down = channels(potential)
    field = -H*np.kron(np.eye(N), [[0, 1], [1, 0]])
    for i, params in enumerate(GRID):
        meta = identity(run_id, i)
        raw = np.empty((CHAINS, BLOCKS, 2, DIM, DIM), complex)
        mass = np.empty((CHAINS, BLOCKS, DIM))
        for j, seed in enumerate(meta['streams']):
            rng = np.random.Generator(np.random.PCG64(seed))
            for b in range(BLOCKS):
                data = measure(*sample(rng, *params, bare, up, down), field, potential, q)
                if not np.isfinite(data).all():
                    raise ArithmeticError
                x = raw[j, b] = data.mean(axis=0)
                d = mass[j, b] = abs(data[:, 0].diagonal(axis1=1, axis2=2)).mean(axis=0)
                save(folder, f'block-{i}-{j}-{b}', box, dict(
                    identity=meta, chain=j, block=b, real=x.real, imag=x.imag, mass=d))
        save(folder, f'prediction-{i}', box, analyze(raw, mass, run_id, i))
    save(folder, 'complete', box, dict(run=run_id))


if __name__ == '__main__':
    ok = False
    try:
        from transport import key, save
        if len(sys.argv) != 3 or sys.argv[1] != 'authorized-mc':
            raise ValueError
        folder = sys.argv[2]
        if not os.path.isabs(folder):
            raise ValueError
        box = key(3)
        os.mkdir(folder, 0o700)
        try:
            run(folder, os.environ['GK_MANIFEST'], box)
            ok = True
        except BaseException:
            save(folder, 'failure', box, dict(diagnostic=traceback.format_exc()))
            raise
    except BaseException:
        if os.environ.get('GK_PRIVATE_PIPE') == 'yes':
            traceback.print_exc()
    print('{"process":"sealed"}' if ok else '{"process":"failed"}')
    sys.exit(0 if ok else 1)
