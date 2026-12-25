# Ground statistics r2 | prospective N5 follow-up

This study uses new samples. The coordinator has historical exposure.
The source author used only definitions, source and prospective rules.
Prior judgments stand. GROUND_CONTRACT.md and PLAN_GROUND.md remain
unchanged. This supplement replaces the stream, measurement lengths,
derived counts and execution pins only. Reuse the independent exact
targets after lock. No historical MC rows enter any calculation.

## Fixed design and cost

Run tasks 0..287 with task=((4p+b)*2+d)*4+c. Use all nine contract
points p, total beta=(.5,1,2,4)[b], theta=beta/2, dt=(.025,.0125)[d].
In c order use cold 512, hot 512, cold 2048, hot 2048 warmup sweeps.
Use PCG64([2026123001,5,p,b,d,c]) once per task. Retain every one of
131072 subsequent sweeps including repeats. No early look, extension,
stream replacement, pooling or selective retries.

Design calculation in (total energy, polarization) order. For equal
independent full-chain SE s, four quadrature SE plus the allowed
(.04,.008) must fit inside (.14,.028) to avoid an even tighter
absolute cutoff for step and depth pairs. This gives a planning scale
(.10,.020)/(4 sqrt(2)). Aim for s=(.015,.003), one quarter of the
full SE ceilings. It also fits the start caps since 4 sqrt(2) s is
below (.18,.036), and disjoint halves since 8 s is below (.24,.048).
For a fixed reference 4 s + allowance is below (.14,.028).
These are design scales only. Using the frozen 8192-count precision
ceiling as a hypothetical variance budget, finite long-run variance
and stationary inverse-square-root scaling suggest 16 times the count.
This gives 512 primary blocks per chain and 256 per half. Doubling
again costs another full production run for only a sqrt(2) gain.

No empirical variance assumption is verified. Hundreds of comparisons
can fail by chance even with calibrated SE. Standardized spread and
four-SE tests need not pass more often with larger samples. Neither
fixed blocking nor longer production guarantees thermalization, finite
ratio variance, absence of rare poles, or negligible projection and
step bias. The unchanged gates decide the result.

Scheduled totals are 37,748,736 measurements and 368,640 warmup sweeps.
The sum of layer counts across tasks is 32,400. Including warmup,
4,288,204,800 layer proposals plus 32,400 initial layers each require
one exponential. Each layer costs two QR advances plus half an advance
on average during measurement. Longest task has 42,598,400 proposals.
Verify allocated time and storage before launch. No throughput assumed.

## Checks and execution

Apply every gate and failure rule under PLAN_GROUND.md, Fixed mechanical
comparison after lock. Recompute first 65536, second 65536 and full
131072 separately at blocks 128 and 256, primary 256. Keep all phase,
deletion support, bias, covariance, precision, acceptance, g, ESS and
block consistency checks. At g<=64 the implied ESS is at least 1024
per half and 2048 full. Preserve all half, start/warmup, spread, step,
projection, finite reference and ground comparisons including descriptive
depths. Any failure blocks progression to sectors or G/K.

After independent source review verify identical kernel and statistics
functions, runtime, task mapping, count divisibility and fresh paths.
Reuse unchanged core preflight for identical sources and runtime. If
needed run python -B test_ground.py only on an allocated node. Freeze
before production. ResearchCluster normal, epyc9755, one CPU per task,
Python 3.9.25, NumPy 2.0.2, SciPy 1.13.1. From experiments/ising_mc_benchmark
set REV to the sampler commit recorded as MC_PIN in the separate
comparator commit. Use a fresh OUT. Run the last command separately
by the comparison role after both sides are final.

    export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
    python -B ground.py "$SLURM_ARRAY_TASK_ID" "$OUT" --source "$REV"
    python -B ground_compare.py "$OUT" "$ED" "$TABLES"

Keep the same six scalar columns (12 MiB per complete task, 3.375 GiB
total before headers and summaries), no fields. Independently recompute
jackknife, phase support and autocorrelation from the ordered rows on
epyc9755 before any scalar cleanup. Preserve all failures, partial data,
settings and compact summaries.
