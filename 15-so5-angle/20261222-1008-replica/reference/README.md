# Independent finite-projection reference for N=5, g=1

The sole problem uses the trial determinant, Hamiltonian, transfer and mirror
geometry in the pinned `p03/plan.json`. The two central cuts are separated by
τ = 0.08j at fixed total projection Θ = 8 or 12. The discrete reference uses
Θ = 8 with Δτ = 0.04. Only the existing Gaussian-averaged palindromic step
is used. The continuum ground-state series uses its exact lowest eigenvector.

## Conventions

The operator order is V0, V2, V4, D0, D1, D2, D3, D4. Each D sums the squared
pair annihilation operator over ordered flavours and all orbital projections,
with the same normalized ladder coefficients as the earlier scalar-pairs audit.
Equal-flavour pairs occur for odd relative momentum. H = D0 − V0 and ∑D = 90 I.

Let w be the normalized uninserted midpoint and m_i the ket after insertion
of operator i at the early cut and evolution to the midpoint, divided by
the same uninserted norm. Continuum propagation uses H − E₀ throughout.
The one-point values are w†m_i and m_i†w. The connected matrix is the Gram
matrix of the residuals r_i = m_i − w(w†m_i).

Each complete production attempt writes four NPZ files under `sealed/`.
The files are `continuous200.npz`, `continuous300.npz`, `discrete200.npz`
and `ground.npz`. They share `labels[8]`, `offset[12]`, `tau[12]`,
`one[12,8]` (early), `late[12,8]`, `two[12,8,8]` and `conn[12,8,8]`.
Matrix indices run over offset j, late operator, then early operator.
Continuum arrays use float64. Discrete arrays use complex128.

For each continuum file, `first[j,i,k]` is r_i† P r_k. P is the orthogonal
projector onto the first excited L² = C² = 0 eigenspace with the same
particle-hole parity as the ground state. C² denotes the SO(5) quadratic
Casimir. The basis comes from the simultaneous symmetry null space inside the
whole energy cluster returned by the original target selector. A prelocked
direction x has fractional contribution (x† first x)/(x† conn x) whenever
the denominator is positive and numerically resolved. Finite Θ changes the
outer states with j, so a single-exponential interpretation applies only to
the ground-state series.

## Frozen checks and execution

Only `parents.sha256` inputs from the earlier calculation are copied by
`stage.sh`. It extracts the pure ladder and assertion functions to isolate
the fixed-field audit runner. The old three-channel curves enter only as
checks after writing each new array. No prediction, measured field, spectrum
file or fitter is read. The unchanged discrete one_cut also evaluates its
standard current diagnostic internally. No current series is exported.

Preflight job 43351 under v1 failed before Python started. The compute
node lacks /usr/bin/time. The retained v1 lock, job directory, and scheduler
record document this attempt. v2 uses the original p03run/cluster/timed.py
timer. The scientific script, all thresholds and the other inputs are unchanged.

Use a new `reference/v2/` source directory, run `bash stage.sh` once there,
then submit from `reference/` using the printed digest of `v2/LOCK.sha256`.
Use Slurm normal, epyc9755, one node and one task.

1. Submit `sbatch -c1 --mem=2G -t 00:05:00 v2/job.sbatch preflight LOCK_DIGEST`.
   Verify the one-step return from the stored neighbouring outer leg, all
   operator identities and the equal-time discrete eight-channel matrix.
   The one-row preflight file is isolated by job ID and stage.
2. Require completed Slurm state, exit 0, COMPLETE and valid seal. Submit
   `sbatch -c12 --mem=6G -t 00:05:00 v2/job.sbatch compute LOCK_DIGEST PRE_ID PRE_SEAL_DIGEST`.
   The continuous sector runs once. Twelve single-threaded processes share
   the discrete sparse operators and split the twelve cuts.
3. Retain every attempt, including failures. Stop on failure, investigate
   before targeted retry, and preserve the original lock. Verify the seal
   and scheduler state before any release. Keep all numerical files closed
   until the prediction and independent review are locked and release is authorized.

Use the original absolute tolerance 1e−9 for matrix regressions, particle
number and Hamiltonian checks. Use 1e−10 for Hermiticity and positive
semidefiniteness, 2e−10 for continuous subtraction and 1e−10 for discrete
subtraction. The original eigensolver, degeneracy test, label tolerances,
dark-state and lower-state leakage checks apply. The first projection and
its complement must be positive semidefinite. Ground H has zero connected
row, the ground Gram series decreases in the semidefinite order, and
its first contribution obeys the exact single-exponential law. No sample,
level, time offset or analysis window may be chosen from these outputs.
