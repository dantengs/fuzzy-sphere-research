"""Time isolated operations on identical inputs; includes one N=59 layer."""

import argparse
import json
import os
from pathlib import Path
from statistics import median
from time import perf_counter

import numpy as np
from scipy.linalg import expm

from .afqmc import DenseChannels
from .banded import BandedChannels
from .contact_measure import ContactMeasurement


def milliseconds(fn, repeats=7):
    fn()
    samples = []
    for _ in range(repeats):
        start = perf_counter()
        fn()
        samples.append((perf_counter() - start) * 1000)
    return median(samples)


def benchmark(n):
    rng = np.random.default_rng(37075 + n)
    channels = BandedChannels(n, 1.0, 0.05)
    measure = ContactMeasurement(n, 1.0)
    fields = rng.normal(size=(1, channels.n_fields))
    kernels = rng.normal(size=(1, 2*n, 2*n)) + 1j*rng.normal(size=(1, 2*n, 2*n))
    q = np.linalg.qr(kernels[:, :, :n])[0]
    density = q @ q.conj().swapaxes(-1, -2)
    a = channels.assemble(fields)
    contractions = channels.traces(kernels)
    pairing_error = abs(np.sum(fields * contractions) - np.sum(a * kernels.transpose(0, 2, 1)))
    row = {"n": n, "fields": channels.n_fields, "orbital_factor_bytes": sum(x.nbytes for x in channels.bands),
           "contact_table_bytes": measure.quartets.nbytes + measure.weights.nbytes,
           "trace_pairing_abs_error": float(pairing_error)}

    def time_backend(ops, observable):
        return {"assemble_ms": milliseconds(lambda: ops.assemble(fields)),
                "trace_ms": milliseconds(lambda: ops.traces(kernels)),
                "measure_ms": milliseconds(lambda: observable(density))}

    row["banded"] = time_backend(channels, measure)
    row["expm_ms"] = milliseconds(lambda: expm(a))
    if n <= 16:
        dense = DenseChannels(n, 1.0, 0.05)
        row["dense"] = time_backend(dense, dense.measure)
        row["assemble_error"] = float(np.max(abs(dense.assemble(fields) - a)))
        row["trace_error"] = float(np.max(abs(dense.traces(kernels) - contractions)))
        row["measure_error"] = float(np.max(abs(dense.measure(density) - measure(density))))
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    results = {"chains": 1, "measured_repetitions": 7, "statistic": "median",
               "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS"),
               "rows": [benchmark(n) for n in (8, 12, 16, 24, 36, 48, 59)]}
    document = json.dumps(results, indent=2, allow_nan=False)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(document + "\n", encoding="utf-8")
    else:
        print(document)
