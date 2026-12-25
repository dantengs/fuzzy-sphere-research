"""CF1 synthetic-only scoring. Run with python -B -m validation.crossfit_synthetic NEW_DIR.

The estimator gets weighted matrices, chain weights and dt only. Each score is
relative to the lowest positive generator energy in V0 units. In particular,
the discrepancy of a finite-window slope also includes excited-state bias.
These examples do not model autocorrelation or establish PQMC coverage.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
from hashlib import sha256
from pathlib import Path

import numpy as np

from frontend import archive, protocol


SEED, CHAINS, NT, DT = 20261212, 128, 17, .2
RHO, SIGMA = .72, .008
# Independent innovations times MIX.T, indexed by 00, 01, 11.
MIX = np.array([[1., 0., 0.], [.5, .8, 0.], [.25, -.45, .85]])
# Keep case indices fixed so adding repetitions never changes earlier streams.
CASES = {
    "two": ([.55, 1.95], [[1., .45], [.65, -.95]]),
    "three": ([.55, 1.75, 3.9], [[1., .45], [.65, -.95], [.55, .4]]),
    "near": ([.55, .565, 3.9], [[1., .45], [.85, .4], [.55, -.75]]),
    "weak": ([.25, .85, 2.8], [[.025, -.015], [.9, .42], [.65, -.95]]),
}
PROJECTION = ("raw", "gevp", "raw_gls", "constrained", "constrained_gls")
SPECTRUM = ("half_K2_full", "half_K3_full", "adaptive_K2_full", "adaptive_K3_full", "average")


def _signal(case):
    energies, overlaps = CASES[case]
    decay = np.exp(-np.outer(np.arange(NT) * DT, energies))
    # Form each outer product first so 01 and 10 are bitwise identical.
    residues = np.einsum("ia,ib->iab", overlaps, overlaps)
    return np.einsum("ti,iab->tab", decay, residues)


def generate(case, repeat):
    """Each row is a separate chain. Only times and matrix entries share noise."""
    seed = np.random.SeedSequence(SEED, spawn_key=(tuple(CASES).index(case), repeat))
    rng = np.random.Generator(np.random.PCG64(seed))
    w = rng.uniform(.25, 1., CHAINS)
    noise = SIGMA * rng.standard_normal((CHAINS, NT, 3)) @ MIX.T
    for t in range(1, NT):
        noise[:, t] = RHO * noise[:, t - 1] + np.sqrt(1 - RHO**2) * noise[:, t]
    matrix = _signal(case) + noise[..., [[0, 1], [1, 2]]]
    return w[:, None, None, None] * matrix, w


def _score(row, truth):
    value, se = row["value"], row["se"]
    failures = []
    if value is None or not np.isfinite(value):
        value = None
        failures.append("missing_value")
    if se is None or not np.isfinite(se) or se <= 0 or "unresolved_error" in row["warnings"]:
        se = None
        failures.append("missing_or_unresolved_se")
    error = None if value is None else float(value - truth)
    return dict(value=value, se=se, error=error, failures=failures, warnings=row["warnings"],
                failed_rows=row.get("failed_rows", []), failed_deletes=row.get("failed_deletes", []),
                covered_2se=None if failures else bool(abs(error) <= 2 * se))


def _summary(rows):
    """Keep warned values. Missing SE cannot improve unconditional coverage."""
    errors = [r["error"] for r in rows if r["error"] is not None]
    se = [r["se"] for r in rows if not r["failures"]]
    n = len(rows)
    covered = sum(r["covered_2se"] is True for r in rows)
    warnings = sum(bool(r["warnings"]) for r in rows)
    incomplete = sum(bool(r["failed_rows"] or r["failed_deletes"] or r["failures"]) for r in rows)
    return dict(attempts=n, estimates=len(errors), intervals=len(se), covered=covered,
                failures=n-len(se), failure_rate=1-len(se)/n, warning_rate=warnings/n,
                pipeline_failures=incomplete, pipeline_failure_rate=incomplete/n,
                bias=float(np.mean(errors)) if errors else None,
                rmse=float(np.sqrt(np.mean(np.square(errors)))) if errors else None,
                empirical_sd=float(np.std(errors, ddof=1)) if len(errors) > 1 else None,
                mean_se=float(np.mean(se)) if se else None,
                coverage_2se=covered/len(se) if se else None, covered_per_attempt=covered/n)


def run(destination, repeats, analyze, pool=None):
    """Stage complete trials and publish once. The callable is injected for testing."""
    if type(repeats) is not int or repeats < 1:
        raise ValueError("expected positive repetitions")

    def write(folder):
        trials, cases = [], {}
        design = dict(schema="cf1-synthetic/1", seed=SEED, generator="PCG64", repeats=repeats,
                      chains=CHAINS, nt=NT, dt=DT, rho=RHO, sigma=SIGMA, mix=MIX.tolist(),
                      weight_uniform=[.25, 1.], spectra=CASES, unit="V0",
                      source_sha256=archive.digest(Path(__file__)), runtime=protocol.runtime())
        archive.write_json(folder / "design.json", design)
        jobs = {(case, i): pool.submit(analyze, *generate(case, i), DT)
                for case in CASES for i in range(repeats)} if pool else {}
        for index, (case, (energies, _)) in enumerate(CASES.items()):
            for repeat in range(repeats):
                c, w = generate(case, repeat)
                inputs = sha256(c.tobytes() + w.tobytes()).hexdigest()
                try:
                    result = jobs.pop((case, repeat)).result() if pool else analyze(c, w, DT)
                except (ArithmeticError, np.linalg.LinAlgError) as exc:
                    failed = dict(value=None, se=None, warnings=[f"{type(exc).__name__}: {exc}"])
                    result = dict(projection=dict(center=dict.fromkeys(PROJECTION, failed)),
                                  spectrum=dict.fromkeys(SPECTRUM, failed))
                # Retain the complete diagnostics, including every failed deletion.
                detail = folder / f"{case}-{repeat}.json"
                detail.write_bytes(archive.canon(result))
                scores = {name: _score(rows[name], energies[0]) for rows, methods in
                          ((result["projection"]["center"], PROJECTION),
                           (result["spectrum"], SPECTRUM)) for name in methods}
                trials.append(dict(case=case, spawn_key=[index, repeat], truth=energies[0],
                                   input_sha256=inputs, detail=detail.name,
                                   detail_sha256=archive.digest(detail), scores=scores))
            cases[case] = {name: _summary([t["scores"][name] for t in trials if t["case"] == case])
                           for name in PROJECTION + SPECTRUM}
        archive.write_json(folder / "trials.json", trials)
        archive.write_json(folder / "summary.json", dict(status="SYNTHETIC_ONLY", cases=cases,
                           trials_sha256=archive.digest(folder / "trials.json"),
                           design_sha256=archive.digest(folder / "design.json")))
        return archive.digest(folder / "summary.json")

    return protocol.publish(destination, write)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--repeats", type=int, default=6)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    from frontend.crossfit import analyze
    with (ProcessPoolExecutor(args.workers) if args.workers != 1 else nullcontext()) as pool:
        print(run(args.out, args.repeats, analyze, pool))


if __name__ == "__main__":
    main()
