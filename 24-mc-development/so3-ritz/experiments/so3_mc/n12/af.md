# Blind N=12 auxiliary-field pilot v1

Freeze af.py, the exact bytes of af.json and this protocol together
with fields.py and the isolated model, propagator and native stub
based on 4ecd75f.

Use only the dispatcher's masked and sealed worker. Keep outputs,
exceptions and logs private, including all tests and replays.
Exclude ED, eigenstates, reference results and occupation-basis inputs.

## Estimand

Use the shell-krylov/1 sources at half filling with g=1 and V0=1.

The vac seed is the uniform S4 average of the filled shell.
With m=j-(N-1)/2, J is the sum over orbitals of m times the
(1,1,-1,-1) density acting on vac, with the ten-generator average.
The phi seed uses (1,-1,-1,1) without m.

Use fields.weights unchanged, with centered charge, seven normalized
Gauss-Jacobi (1,1) nodes, both signs of the relative rotation and
exact K(0)=1 for every channel.

Propagate using Gaussian QuadratureStrang2 with Numba, 276 quadrature
points and 2208 normals per walker and layer.

Keep the overlap condition gate 1e9 and metric error gate 1e-8.
Use fields.group unchanged, with positive squared determinant guide,
shuffled systematic resampling and measurements before selection.

A positive guide alone does not establish projected sign quality.

## Budget and streams

Four jobs, one process and one thread each. Allow 45 minutes and
4 GiB per job, totaling at most three CPU-hours for the pilot,
excluding independent audits. This allocation has no timing
validation yet.

Set OPENBLAS_NUM_THREADS, MKL_NUM_THREADS, NUMBA_NUM_THREADS,
OMP_NUM_THREADS, BLIS_NUM_THREADS, NUMEXPR_NUM_THREADS and
VECLIB_MAXIMUM_THREADS to 1 before import.

Versions in summary order are Python 3.9.25, NumPy 2.0.2,
SciPy 1.13.1 and Numba 0.60.0. Pin CPU, BLAS, libraries and
source bytes for replay.

Use af.json without overrides. At each dt, a and b are independent
replications. Each job has 64 independent groups with 96 walkers,
8 layers at dt=0.04 or 16 layers at dt=0.02.

The pilot contains exactly 256 groups and 294912 walker-layers,
plus one byte replay per job totaling 4608 additional walker-layers.

Use Generator(PCG64DXSM(SeedSequence(
[seed,12,round(dt*10000),group]))), with group indices 0 through 63.

Keep times and channels paired within a group. Replay never increases
the sample size.

## Analysis locked before sampling

For each channel use the real part of the mean over equally weighted
groups as K. The sign is K divided by the pooled mean modulus.

For every statistic compute the full estimate and all G
delete-one-group estimates, redoing every nonlinear operation.

With b the mean of the deleted estimates, SE squared is (G-1)/G
times the sum of squared deviations from b. Report
jack_bias=(G-1)(b-full) without correcting the estimate.

Take all adjacent windows on (0,0.08,0.16,0.24,0.32).

The sole primary window [0,0.08] starts at the exactly normalized
endpoint to limit propagation and sampling noise. Preserve
[0.16,0.24] as the legacy diagnostic.

For J and phi compute the decrease of log(K_channel/K_vac)
divided by the window width.

At both endpoints require all of the following for target and vac.

- Full and deletion means strictly positive.
- Amplitude and average sign each at least 5 SE.
- Every group mean modulus strictly positive.
- Maximum absolute group mean imaginary part divided by that
  group's mean modulus at most 1e-8.
- For normalized group mean moduli w, 1/sum(w^2) >= 32.
- Maximum w <= 0.1.

The origin passes analytically. Keep point estimates and flags.
Withhold slopes failing these endpoint checks.

For eight primary comparisons, two targets by four independent
streams, form approximate two-sided Student intervals using
63 degrees of freedom and Bonferroni family alpha 0.05.

A target is resolved only if all four slopes are reportable,
every SE is positive, absolute jackknife bias is at most 0.5 SE,
every interval excludes zero in the same direction, and all six
pairwise absolute differences are at most 3 times the quadrature
sum of the two SEs.

Bias and agreement checks are empirical vetoes.

No pooling, window substitution, sample extension or step-size
extrapolation. Report all flags and signed estimates including
non-detections.

Missing reportable endpoints mean unreportable. Other vetoes
mean not resolved.

The intervals assume well-behaved independent groups and may
undercover with rare large weights. Family loss and peak weights
remain diagnostics.

No test establishes a spectral gap, plateau or continuum limit.
Finite time, trial-state admixture and discretization remain
separate uncertainties.

## Artifacts and independent audit

run(label, out) takes an existing empty directory.

raw.npz contains only C-order arrays.

- data is little-endian float64 [64,4,3,5], ordered by group,
  positive theta, (vac,J,phi), then walker means of real part,
  imaginary part, modulus, fraction with negative real part,
  and maximum modulus.
- diag is little-endian float64 [64,4,3] for guide normalization,
  surviving ancestor count and metric error.
- keys is little-endian uint64 [64,4] in seed order above.
- config_sha256 is uint8 [32] on af.json bytes.

summary.json contains configuration, runtime metadata, raw digest,
point diagnostics, windows and replay status.

All saved arrays are read back and checked bytewise. Group zero is
regenerated and checked on both data and diag.

Whole-job replay uses the same label in a fresh isolated attempt.
Compare every array's dtype, shape and C-order bytes, including
signed zero.

On error retain the attempt, phase, completed prefix, keys and
any replay in failed.npz when possible. Propagate the exception
to the masked launcher. Quarantine interruptions and partial
archives.

Never combine attempts, replace groups, retry selectively or score
an incomplete set. A flagged observable is a scientific outcome.

After verifying all four seals, labels, source pins, successful
statuses and raw SHA-256 digests, supply aggregate(paths) with
a dictionary mapping every label in JOBS to its raw.npz path.

Persist the returned object privately with allow_nan=False.
Compare every recomputed window to the sealed summary and to an
independently implemented reduction.

Never send values or diagnostic flags to the console.

After every test require independent source review AND independent
raw verification.

Suggested separate checks include manufactured correlated group
means with explicit deletion and boundary flags, zero-field
normalization, reversal and metric preservation, tiny-N direct
determinant minors and independent orientation integration, and
full byte replay under pinned libraries.

Check stream uniqueness, shapes, family monotonicity, finite
values, exclusions and every reported non-detection.

Any disagreement blocks interpretation pending blind audit.
