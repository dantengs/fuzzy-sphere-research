"""Time the two calls in the locked replay without changing their data."""
from functools import wraps
from pathlib import Path
from time import perf_counter
import json
import sys
import fixed_replay

times = {}


def measure(function):
    @wraps(function)
    def elapsed(*args):
        start = perf_counter()
        try:
            return function(*args)
        finally:
            times[function.__name__] = perf_counter()-start
    return elapsed


if __name__ == "__main__":
    root, destination, blas, chain, path = sys.argv[1:]
    fixed_replay.reconstruct = measure(fixed_replay.reconstruct)
    fixed_replay.unpack_driver = measure(fixed_replay.unpack_driver)
    if int(chain) not in range(1, 64):
        raise ValueError("timer applies only to the remaining 63 records")
    try:
        fixed_replay.run(Path(root), Path(destination), blas, int(chain))
    finally:
        with Path(path).open("x") as f:
            json.dump(times, f, allow_nan=False)
