"""Time direct singlet measurements and raw joint reduction independently."""
import argparse
import os
from pathlib import Path
from statistics import median
import sys
from time import perf_counter

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
from scipy.linalg import expm

from cpp_cpu.ope import (CompiledTriplePlan, TripleSpinRaisingPairSinglet,
                         build_time_triples, standard_ope_specs)
from cpp_cpu.wrapper import Engine, _OpeMeasurement, measure_triple_cpp
from so5_sphere_qmc.correlators import PropagatorCache


def median_seconds(measure, repeat):
    measure()
    timings = []
    for _ in range(repeat):
        start = perf_counter()
        measure()
        timings.append(perf_counter() - start)
    return median(timings)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--n', type=int, default=12)
    parser.add_argument('--chains', type=int, default=64)
    parser.add_argument('--sweeps', type=int, default=200)
    parser.add_argument('--repeat', type=int, default=7)
    args = parser.parse_args()
    if min(args.n, args.chains, args.sweeps, args.repeat) < 1:
        parser.error('sizes and repeat must be positive')
    rng = np.random.default_rng(533)
    engine = Engine(args.n, 1., .04)
    fields = rng.normal(scale=.25, size=(5, engine.ch.n_fields))
    layers = np.stack([expm(matrix) for matrix in engine.ch.assemble(fields)])
    cache = PropagatorCache(layers[:, None])
    greens = [v for t in (0, 2, 4) for v in cache.equal_time(t)]
    for a, b in ((0, 2), (2, 4), (0, 4)):
        greens.extend(cache.displaced_pair(a, b)[4:])
    for rank in (1, 2):
        plan = CompiledTriplePlan(args.n, [TripleSpinRaisingPairSinglet('S', rank)])
        seconds = median_seconds(lambda: measure_triple_cpp(args.n, 1., .04, greens,
                                                            ope_operators=plan), args.repeat)
        print(f'N={args.n} singlet_r{rank} direct call = {1000 * seconds:.3f} ms')

    triples, pairs = build_time_triples(32, [1, 2, 3], [1, 2, 3], n_anchors=2)
    joint = _OpeMeasurement(engine, 32, standard_ope_specs(args.n), triples)
    samples = (args.sweeps, args.chains)
    weights = rng.uniform(.5, 1.5, samples)
    corr = rng.standard_normal(samples + (len(pairs), 3, joint.pair_plan.width))
    joint.raw = rng.standard_normal(samples + (len(triples), 3, joint.plan.width))
    seconds = median_seconds(lambda: joint.result(corr, weights, pairs, .04), args.repeat)
    print(f'{len(pairs)} pairs × {joint.pair_plan.width} slots, '
          f'{len(triples)} triples × {joint.plan.width} slots, '
          f'{corr.nbytes + joint.raw.nbytes:,} raw bytes')
    print(f'Dense synthetic joint.result median = {seconds:.4f} s')


if __name__ == '__main__':
    main()
