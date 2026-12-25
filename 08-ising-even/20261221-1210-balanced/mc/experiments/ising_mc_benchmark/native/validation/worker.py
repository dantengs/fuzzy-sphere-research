"""Internal worker. Each backend runs in a fresh, single-threaded process."""
import importlib
import os
import sys
import sysconfig
import time
import types
from contextlib import contextmanager
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from driver import TRIALS, encode, environment, load, require, timed, write


def rejection_checks(mc, sector, extension):
    """A broken first draw must leave exactly one null-moment record."""
    import unittest
    from unittest.mock import patch
    import numpy as np

    case = unittest.TestCase()
    if extension:
        select = sys.modules["boundary"].measurement_backend
        require(select(mc._python_measure) is extension.measure)
        with patch.dict(sys.modules, native=None):
            with case.assertRaises(ImportError):
                select(mc._python_measure)
            with patch.dict(os.environ, ISING_MC_BACKEND="python"):
                require(select(mc._python_measure) is mc._python_measure)
        with patch.dict(os.environ, ISING_MC_BACKEND="invalid"):
            with case.assertRaises(ValueError):
                select(mc._python_measure)

    orders = [1] + [0] * 18 + [-1]
    path = Path("failure.jsonl")
    config = mc.STAGES["pilot"]
    coeff = mc.interaction()
    with patch.object(np.random, "PCG64", return_value=object()), \
            patch.object(np.random, "Generator") as generator:
        rng = generator.return_value
        rng.poisson.return_value = np.array(orders, dtype=np.int64)
        rng.integers.return_value = np.int64(0)
        args = (0, config, coeff) if sector == "boundary" else (config, coeff)
        with case.assertRaises((ArithmeticError, ValueError)):
            mc.sample(path, *args)
        rng.poisson.assert_called_once()
        rng.integers.assert_called_once_with(3 if sector == "boundary" else 2)
    halves = [1, -1] if sector == "boundary" else [None, None]
    require(encode(load(path)) == encode([-64, orders, *halves, 0, None, None]))


def precheck(mc, extension, tests, review, sector):
    """Signed algebra and scripted records only. No production stream."""
    import unittest
    from unittest.mock import patch
    import numpy as np

    np.seterr(all="raise")
    rejection_checks(mc, sector, extension)
    sys.path.insert(0, str(tests))
    checks = importlib.import_module("test_" + sector)
    require(Path(checks.__file__) == tests / ("test_" + sector + ".py"))
    require(Path(sys.modules["test_series"].__file__) == tests / "test_series.py")
    if extension:
        sys.path.insert(0, str(review))
        edges = importlib.import_module("test_native_edges")
        require(Path(edges.__file__) == review / "test_native_edges.py")
        suite = unittest.defaultTestLoader.loadTestsFromModule(edges)
        result = unittest.TestResult()
        suite.run(result)
        if not result.wasSuccessful():
            for _, details in result.errors + result.failures:
                print(details, file=sys.stderr)
            raise ValueError("native synthetic check failed")
        require(result.testsRun > 0 and not result.skipped and not result.expectedFailures)

    case = checks.TestBoundary() if sector == "boundary" else checks.TestVector()
    with patch.object(mc, "moments", extension.moments if extension else mc.moments):
        if sector == "boundary":
            case.test_physics_and_kernel()
        else:
            case.test_signed_physics()
            case.test_rate_and_moments()
    # Retain the legacy injection point for tests that replace Python moments.
    with patch.dict(os.environ, ISING_MC_BACKEND="python"):
        case.test_fail_closed()
    with patch.object(checks, "STAGES", {"pilot": checks.STAGES["pilot"]}):
        if sector == "boundary":
            case.test_scripted_path()
        else:
            case.test_scripted_records()

    coeff = mc.interaction()
    models = {}
    for j, name in enumerate(TRIALS[sector]):
        if sector == "boundary":
            H, t, q, _, b = mc.model(1 - 2 * j, coeff, .5)
        else:
            H, t, q, _, b = mc.model(coeff, .5)
        models[name] = [H.tolist(), t.tolist(), float(q), b]
    write(Path("models.json"), models)


def run(mc, sector, elapsed, counts):
    class TimedPath(type(Path())):
        def open(self, *args, **kwargs):
            stream = super().open(*args, **kwargs)
            if self.suffix != ".jsonl":
                return stream
            require(self.stem in TRIALS[sector])
            return raw_stream(stream)

    @contextmanager
    def raw_stream(stream):
        with stream:
            start = time.perf_counter_ns()
            yield stream
            elapsed["draw"] += time.perf_counter_ns() - start
            counts["draw"] += 1

    mc.Path = TimedPath
    for name in ("sample", "main"):
        timed(mc, name, elapsed, counts)
    mc.main("pilot", Path.cwd() / "output")
    n = len(TRIALS[sector])
    require(counts["main"] == 1 and counts["sample"] == counts["draw"] == n)
    write(Path("timing.json"), elapsed)


def main(mode, backend, sector, source, *extra):
    require(mode in ("precheck", "replay", "timing"))
    require(backend in ("python", "native") and sector in TRIALS)
    require("ISING_MC_BACKEND" not in os.environ)
    source = Path(source)
    sys.path.insert(0, str(source))
    mc = importlib.import_module(sector)
    for module in {"series", "boundary", sector}:
        require(Path(sys.modules[module].__file__) == source / (module + ".py"))
    config = environment()
    keys = {"main", "sample", "draw"}
    extension = None
    if backend == "native":
        extension = importlib.import_module("native")
        cpp = importlib.import_module("native._ising_mc")
        suffix = sysconfig.get_config_var("EXT_SUFFIX")
        require(Path(extension.__file__) == source / "native" / "__init__.py")
        require(Path(cpp.__file__) == source / "native" / ("_ising_mc" + suffix))
        require(type(cpp.measure) is types.BuiltinFunctionType)
        require(extension.measure is cpp.measure and extension.moments is cpp.moments)
        keys.add("measure")
    elapsed, counts = dict.fromkeys(keys, 0), dict.fromkeys(keys, 0)
    if extension:
        timed(extension, "measure", elapsed, counts)
    if mode == "precheck":
        precheck(mc, extension, *map(Path, extra), sector)
    else:
        require(not extra)
        run(mc, sector, elapsed, counts)
    if extension:
        require(counts["measure"] == len(TRIALS[sector]))
    else:
        require("native" not in sys.modules)
    require(environment() == config)
    write(Path("runtime.json"), config)


if __name__ == "__main__":
    main(*sys.argv[1:])
