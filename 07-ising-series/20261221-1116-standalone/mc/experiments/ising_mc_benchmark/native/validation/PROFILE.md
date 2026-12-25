# Python profile lock

This is a development replay only. It does not update any scientific decision.
Use the result-free ONEGAP and VECTOR contracts, BOUNDARY_PLAN and VECTOR_PLAN
with the frozen functions at commit `b4512513e3816ed1af1f253fc01e4a49e5cc3602`.
No historical output, exact reference, reference state or solved quantity
enters the worker. Do not submit without separate ROOT approval and independent
review of this file and driver.py. Preserve a dated, hashed snapshot of both.

## One authorized replay

Use only the first sector separately approved by ROOT. The initial scope is
`boundary pilot`. A `vector pilot` invocation needs a new approval. No other
stage is provided. The fixed pilot uses N = Ne = 5, h = 3.160, V0 = 9.5,
V1 = 2.0, beta = 0.5, dt = 0.025 and 20 layers. Each original trial retains
its own PCG64 seed [20261221, stream, trial], 64 discards and 512 retained
records. Scalar even and odd use stream 301 and trial IDs 0 and 1. Vector
uses stream 401 and trial ID 2. Every raw order, label, paired denominator
and full insertion, summary and failure follows the original source. No
extra draws, independent realizations, changed windows, inference, pooled
data, automatic retries or step to another stage.

Use one ResearchCluster epyc9755 compute task with one CPU and pinned Python
3.9.25, NumPy 2.0.2 and SciPy 1.13.1. Verify availability, thread settings
and source locks before launching. BASE contains exactly the three LF
blobs boundary.py, vector.py and series.py extracted from the pin. V holds
the locked driver. ATTEMPT is a fresh absolute path with existing private
parent. Use canonical paths throughout. Run under an external private log
capture, including startup errors, from a result-free working directory.

```sh
umask 077
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -I -B -W error "$V/driver.py" profile boundary pilot "$BASE" "$ATTEMPT"
python -I -B -W error "$V/driver.py" read profile boundary pilot "$ATTEMPT"
```

Record both exit statuses independently. The second command is a validator.
Only its allowlisted JSON may be released. A failed or missing receipt, a
non-successful job, a failed check, private log output or absent completion
evidence blocks a timing claim. No automatic retry. Retain the entire
attempt including partial evidence under private permissions. Never display
logs, exception details, random objects, output sizes, checksums or values
from the private attempt. ROOT checks the Slurm state independently.

## Interpretation fixed before execution

One replay, timed with the monotonic wall clock perf_counter_ns. Python
wrappers accumulate inclusive times and check the expected call counts.
`main` includes setup, all samples and all file writes through close.
It excludes interpreter startup, imports, wrapper installation and later
verification. `interaction` and `sample` are within main. `model` and
`moments` are within sample. `propagate` is within moments. `encode`
covers raw records and the final summary. Nested times overlap. Timing
wrappers perturb this profile. Use it only to locate work, with no
cross-backend speedup calculation. Do not inspect scientific content to
guide optimization. Only scheduling metadata and the validated performance
receipt may exit the sealed environment.

Success fields are mode, sector, stage, status and timings_ns. Timing
keys are exactly the seven names above. Values are positive integer
nanoseconds. Failure replaces timings_ns with one of the fixed reason
strings environment, snapshot, execution, evidence or timing. Exit code
2 without a receipt means insufficient evidence.
