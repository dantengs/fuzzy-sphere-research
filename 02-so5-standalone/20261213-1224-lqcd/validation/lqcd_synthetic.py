"""LQ1 synthetic-only recovery check for all.avg at frozen revision e3ed4fe.

16 separate experiments in each scenario, 128 train + 256 independent held
chains. PCG64 seed 2026121321 with spawn key (scenario, replica, role). The
two cases differ only in the strength of the lowest state. All 27 frozen fits
are executed per role. Only the 15 full-band models contribute to all.avg.
No measured data, previous fits, reference spectrum or tuning inputs.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import gzip
from hashlib import sha256
import os
from pathlib import Path
import time
import traceback

import numpy as np
from scipy.stats import beta

from frontend import archive, lqcd_study as s, protocol


MODEL = dict(
    revision="e3ed4fe8fd903def5cc5a3fdf2b86c5222771655",
    cases={"ordinary": 1., "weak": .03}, replicas=16, seed=2026121321,
    chains=[128, 256], step=.08, q=[.90, .65, .40],
    vectors=[[1., .4, -.2], [.3, 1., .2], [-.1, .2, 1.]],
    weight=[.25, 1.], noise_sd=.02, temporal=.75, component=.25,
    shrink=.5, groups=16, estimator="all.avg", interval="two-sided 95% t(15)",
)
SOURCES = {
    "lqcd_fit.py": "aca5b83c2a2c9af0ea809087f296d9b67ccaa5c4e22ebf9ceb9b739cb10277f7",
    "lqcd_study.py": "de10d4dc2c2b367d1e3247dbb2a27087d8c3d66284f2d5177897de1ba7c2c6b2",
    "masked_spectrum.py": "c14b11ffae3155079eaa832bb8b4a7cfe910948f8a72816914d1d70d45cdaaa8",
    "physical_statistics.py": "3ffaeeeed9c1cd8d54c619829778eb885ae6758a09444e49242f39436a4c20c0",
}


def _sample(case, replica, role):
    """Centered Gaussian noise on six independent coordinates before correlation."""
    key = (list(MODEL["cases"]).index(case), replica, role)
    r = np.random.Generator(np.random.PCG64(np.random.SeedSequence(MODEL["seed"], spawn_key=key)))
    n = MODEL["chains"][role]
    w = r.uniform(*MODEL["weight"], n)
    t = np.arange(17)
    vectors = np.array(MODEL["vectors"])
    vectors[0] *= MODEL["cases"][case]
    c = sum(q**t[:, None, None]*np.outer(z, z) for q, z in zip(MODEL["q"], vectors))
    lt = np.linalg.cholesky(MODEL["temporal"]**abs(t[:, None]-t))
    p = MODEL["component"]
    lc = np.linalg.cholesky((1-p)*np.eye(6)+p)
    e = MODEL["noise_sd"]*(lt@r.normal(size=(n, 17, 6))@lc.T)
    a, b = np.triu_indices(3)
    noise = np.empty((n, 17, 3, 3))
    noise[:, :, a, b] = noise[:, :, b, a] = e
    return w[:, None, None, None]*(c+noise), w


def _fit(data):
    """Cache identical training results across held deletions, never across train deletions."""
    tr, held = data
    training = s.train(*tr, MODEL["shrink"])
    center = s.evaluate(training, *held)
    deletes = {"train": [], "held": []}
    trials = [dict(deleted=None, group=None, train=training[0], held=center)]
    for role in deletes:
        for g in range(MODEL["groups"]):
            if role == "train":
                local = s.train(*s._drop(tr, g), MODEL["shrink"])
                ev = s.evaluate(local, *held)
            else:
                ev = s.evaluate(training, *s._drop(held, g))
            deletes[role].append(ev["values"]["all.avg"])
            trials.append(dict(deleted=role, group=g,
                               train=local[0] if role == "train" else None, held=ev))
    result = s.estimate(center["values"]["all.avg"], deletes, family=1)
    if np.isfinite(result["se"]):
        # Independent direct check of the two jackknife contributions.
        squared = sum(15/16*sum((x-np.mean(v))**2 for x in v) for v in deletes.values())
        np.testing.assert_allclose(result["se"]**2, squared, rtol=1e-12, atol=1e-22)
    return result, trials


def _replicate(root, case, replica, pin):
    start = time.monotonic()
    tag = f"{case}-{replica:02d}"
    data = [_sample(case, replica, i) for i in range(2)]
    estimate, trials = _fit(data)
    # No target is passed to the estimator. Recovery is scored after the fits.
    truth = -np.log(max(MODEL["q"]))/MODEL["step"]
    lo, hi = estimate["interval"]
    covered = bool(lo <= truth <= hi) if np.isfinite([lo, hi]).all() else None
    fits = [row for trial in trials for info in (trial["train"], trial["held"]) if info is not None
            for name, row in info["models"].items() if name.startswith("all.")]
    assert len(fits) == 15*(17+33)
    summary = dict(case=case, replica=replica, truth=truth, estimate=estimate, covered=covered,
                   center_error=estimate["value"]-truth, central=trials[0]["held"]["quality"]["all"],
                   all_band_fits=len(fits), failed_fits=sum(r["energy"] is None for r in fits),
                   failed_starts=sum(a["status"] <= 0 for r in fits for a in r["attempts"]))
    record = dict(plan=pin, summary=summary, trials=trials,
                  sample_sha256=[sha256(archive.pack(dict(x=x, w=w))).hexdigest()
                                 for x, w in data])
    path = root/f"{tag}.json.gz"
    archive.atomic(path, gzip.compress(archive.canon(s._clean(record)), compresslevel=3, mtime=0))
    return s._clean(dict(summary, file=path.name, sha256=archive.digest(path),
                         seconds=time.monotonic()-start))


def _summary(rows):
    """Failures stay in the trial denominator. Only complete sets receive error summaries."""
    n = len(rows)
    hit = sum(r.get("covered") is True for r in rows)
    result = dict(n=n, count_covered=hit, coverage=hit/n,
                  failed_intervals=sum(r.get("covered") is None for r in rows),
                  coverage_definition="unconditional count, invalid intervals scored as misses",
                  coverage_binomial_95=[0. if not hit else beta.ppf(.025, hit, n-hit+1),
                                        1. if hit == n else beta.ppf(.975, hit+1, n-hit)])
    if all(r.get("center_error") is not None for r in rows):
        e = np.array([r["center_error"] for r in rows])
        result.update(bias=e.mean(), empirical_sd=e.std(ddof=1),
                      bias_mcse=e.std(ddof=1)/np.sqrt(n), rmse=np.sqrt(np.mean(e**2)))
    if not result["failed_intervals"]:
        result["mean_se"] = np.mean([r["estimate"]["se"] for r in rows])
    return s._clean(result)


def run(root, jobs):
    if not 1 <= jobs <= 3 or any(os.environ.get(k) != "1" for k in
                                ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")):
        raise ValueError("set all three BLAS/OpenMP thread counts to 1 and use 1 to 3 workers")
    runtime = protocol.runtime()
    if any(runtime["frontend"][f] != h for f, h in SOURCES.items()):
        raise ValueError("requires the frozen e3ed4fe fit sources")
    if protocol.SOURCE in (root, *root.parents):
        raise ValueError("keep synthetic outputs outside source")
    root.mkdir(parents=True, exist_ok=False)
    plan = dict(schema="synthetic-lq1/1", design=MODEL, script=archive.digest(__file__),
                jobs=jobs, runtime=runtime, cases_in_rng_order=list(MODEL["cases"]))
    archive.write_json(root/"plan.json", plan)
    pin = archive.digest(root/"plan.json")
    print("registered", pin, flush=True)
    began = time.monotonic()
    results = []
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        pending = {pool.submit(_replicate, root, case, i, pin): (case, i)
                   for i in range(MODEL["replicas"]) for case in MODEL["cases"]}
        for job in as_completed(pending):
            case, i = pending[job]
            try:
                row = job.result()
            except Exception:
                row = dict(case=case, replica=i, error=traceback.format_exc())
            results.append(row)
            print(f"{len(results)}/{len(pending)} {case} {i} wall={time.monotonic()-began:.1f} "
                  f"error={'error' in row}", flush=True)
    results.sort(key=lambda r: (r["case"], r["replica"]))
    groups = {c: _summary([r for r in results if r["case"] == c]) for c in MODEL["cases"]}
    report = dict(plan=pin, synthetic_only=True, groups=groups, rows=results)
    archive.write_json(root/"summary.json", report)
    if any("error" in r for r in results):
        raise RuntimeError("incomplete synthetic study, see summary.json")
    archive.atomic(root/"COMPLETE", archive.digest(root/"summary.json").encode())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    options = parser.parse_args()
    run(options.root.resolve(), options.jobs)
