# Minimal Ising MC benchmark r1 — prospective settings

Use BENCHMARK_CONTRACT.md at 4cf505c75a68e8df489eadfcd289346ccb511c14.
These choices precede physical calculations. Freeze this source revision
and environment after the independent physics review and before either
role runs. Start with N=5. Keep reference and MC authors and outputs
separate until the two final sets for that size are locked. No pilot,
retuning, substitutions or extension of the sample. Slurm provides limits.

## Run

On epyc9755 use the designated Python environment with NumPy and SciPy.
In this directory, with REV the frozen commit and OUT a fresh absolute
private directory dedicated to this size, run the following after review.

    python -B benchmark.py 5 "$OUT" --source "$REV"

Alternatively use nine independent ordinary Slurm tasks with indices 0–8
and one collection command after all finish, including failed jobs.

    python -B benchmark.py 5 "$OUT" --source "$REV" --point "$SLURM_ARRAY_TASK_ID"
    python -B benchmark.py 5 "$OUT" --source "$REV" --combine

Use a single BLAS/OMP thread per task. Only point completion goes to stdout.
Save private scheduler errors on failure. Run the same protocol with a
new directory for 10, then 15, only if each preceding size clears the
gate below. No timing or memory guarantee is inferred from shape counts.
The independent nonphysical check is python -B test_synthetic.py.

## Physics

Use exactly the nine fixed inputs in the contract. This is a truncated
trial calculation even at N=5. At M=0 the single-flip basis has L−L+
equal to a weighted path Laplacian. Neighboring unequal spinors allow
one upward hop, with opposite signs under their interchange. Edge i has
weight (i+1)(N-1-i). Acting on the constant, linear and traceless quadratic
columns gives L(L+1) for L=0,1,2. The all-plus filled determinant is
annihilated by L+. X parity counts minus spinors modulo two. These
arguments fix the four columns without reference states. No claim of
full-sector completeness, ground identity or CFT dimensions.

For trace-orthonormal Hermitian orbital matrices F, expand the ordered
pair tensor in F_r tensor F_s. Its real symmetric coefficient matrix C
has scalar direction I/sqrt(N) by rotation invariance. Diagonalize the
traceless block. Multiply each rotated matrix by sqrt(abs(lambda)) for
A and additionally by sign(lambda) for B. Check sum A tensor B = U
before sampling. With independent circular complex z of unit variance,
use flavor blocks sum z A and −sum conjugate(z) B in a sqrt(dt)
exponential, between two field half steps. On lifting to Fock space only
cross contractions survive at quadratic order. Normal ordering gives
−dt V. Noncommutation permits O(dt²) local and O(dt) accumulated error.

Integrate just the imaginary identity mode analytically. Its generator
is i Im(z) sqrt(lambda_0/N) Ne times the identity at fixed number.
It commutes with every factor. Variance 1/2 gives exp(−dt lambda_0 N/4)
per slice at Ne=N. The two independent halves together have beta/dt
slices, so multiply every G and K by exp(−beta lambda_0 N/4) once.
Keep the real scalar spin difference. This preserves absolute normalization.
The remaining Gaussian paths can still have phases. Record Re mean G_aa
divided by mean abs(G_aa) after this integration. No positivity guarantee.

For each boundary pair factor D†E=U S V†. Rotate occupied columns to
D U and E V. Multiply the diagonal-overlap result by det(U)det(V†).
G uses all singular values, the field insertion omits one, and the pair
insertion omits two. For occupied i<j contract the up/down antisymmetric
two-column minor against every sqrt(V_channel)-weighted pair vector on
each side, conjugating the bra. The omitted products are polynomial
cofactors, so no inverse or division by an overlap is required.
Apply the ordered boundary transformation to both ends before reduction.

## Fixed design and decisions

Grid order (beta,dt) is (.01,.0025), (.01,.00125), (.02,.0025),
(.02,.00125). Last primary. These short times bound propagation length
to eight slices per half and test time-step and projection-time sensitivity
separately. No extrapolation. Independent PCG64 streams use
[2026122606,N,point,grid] with zero-based point and grid. Use 64 IID
blocks of 64 independent half-pairs per grid. Batch sizes 16,4,1 for
N=5,10,15 bound temporary SVD and pair tensors. Per slice draw one real
standard-normal array (2,2*batch,N*N), real then imaginary, left then
right, retaining draw order even for the integrated mode. Each size costs
147456 half-pairs and 1327104 individual slice exponentials, before
(N+1)^2 overlap factorizations per pair. This fixes effort without a
claim of adequate precision.

Use real symmetric averages for inference. Each sector has one column.
Report K_aa/G_aa for positive metric, gaps relative to L0+, and phase.
Delete each block jointly, recomputing ratios and gaps. Report uncorrected
central estimates, 63 times the deletion mean minus central (difference
first) for bias, and 63 times population covariance of deletions for
uncertainties. Keep available estimates on failure. Require central and
all deletion G_aa above max(1e-12,1e-9 times largest central diagonal).
Condition is max/min across positive central diagonals, infinite on
nonpositive support. Never discard a noisy path or select a subset.

Prospective engineering tolerances in the fixed Hamiltonian units:

* For every grid and label require phase ≥0.1, energy and nontrivial
  gap SE in (0,0.1] and absolute jackknife bias ≤0.5 SE. The identically
  zero self-gap is exempt. Require every symmetrized G entry SE ≤0.01
  and K entry SE ≤0.05 N. These bound overlap error on the unit scale
  and insertion error per particle. They are resolution goals.
* After locks compare every matrix entry to continuous FuzzifiED G,K
  at matching beta within four SE plus the respective matrix allowance.
  Require every energy and gap versus its continuous finite-time target
  within four SE + 0.05. Require both step halvings and the fine-step
  beta change within four combined independent SE + 0.05. The beta
  change is a projection stability gate, not a discretization error.
* Separately report signed MC minus sector-minimum energies and
  differences, and the exact finite-time Ritz offsets. For advancement
  require primary energies and gaps within four SE + 0.10 of their
  sector-minimum counterparts. The 0.10 goal is small compared with
  the fixed microscopic field and interaction strengths. These allowances
  are not rigorous bias bounds or simultaneous confidence intervals.

All nine points, four labels and required checks must pass with complete
converged independent reference evidence. Otherwise report the whole
size and stop enlargement. A short-time single-column Ritz quotient
can retain excited-state admixture even with negligible sampling error.
Separate that limitation from phase loss, statistical failure and
disagreement at fixed beta. Flag unresolved signed gaps within four SE
of zero. Do not infer a level ordering there.

## Final tables

p0 through p8 each have CSV rows and JSON metadata, plus one NPZ of
aggregate arrays. levels.csv collects the size, including missing rows.
mc_issues is local only. The separate post-lock comparison must include
the ED checks above and every failure, without using ED to change inputs.

NPZ g0_ through g3_ use contract order. complex_mean is unsymmetrized
G,K and raw_cov covers real then imaginary flattened means. matrices,
matrix_se and matrix_cov use real symmetrized G then K row-major, with
block sample covariance divided by 64. mean_abs, imaginary,
antihermitian, condition and support diagnose phase and metric quality.
value, se, bias and cov use the 12 axes in JSON. d01_, d23_, d13_
give first minus second changes and summed independent covariances.
Undefined quantities are NaN. No trajectories or block files are written.
Keep final tables, compact aggregates, source and failure explanations.
