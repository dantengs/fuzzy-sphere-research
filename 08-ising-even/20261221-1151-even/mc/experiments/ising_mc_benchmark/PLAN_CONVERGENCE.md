# Projection convergence r1 — prospective N5-first design

Freeze these settings and the reviewed source before physical runs.
This is a follow-up with fresh MC streams and hidden new finite-time
targets. The coordinator already knows earlier sector minima. Agreement
with those minima is not a new unseen validation. Clean scientific authors
use no past numbers. Lock each role's final outputs before comparison.

Use CONVERGENCE_CONTRACT.md (7f72bca7ec883d2f5b57dea2a05726d81decce63).
All nine inputs, four analytic columns and absolute energy origin are
unchanged. This measures one Ritz quotient per sector. A column may
have arbitrarily small or zero overlap with the sector minimum.

## Jobs

One Slurm array per size, ResearchCluster normal partition, epyc9755 constraint,
one CPU/thread per task, Linux Python 3.9.25, NumPy 2.0.2, SciPy 1.13.1.
Start N=5 only. In experiments/ising_mc_benchmark use a fresh private OUT
per size, REV the reviewed commit and PY the designated Python executable.
Redirect both streams to private job logs. In array tasks 0 through 269:

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
    "$PY" -B convergence.py 5 "$SLURM_ARRAY_TASK_ID" "$OUT" --source "$REV"

After all tasks terminate, including failures, collect once:

    "$PY" -B convergence_table.py 5 "$OUT"

| Index | Values in zero-based order |
|---|---|
| p | 0 through 8, h outer and V1 inner as contracted |
| b | beta = .04, .08, .16, .32, .64 |
| d | dt = .0025, .00125 |
| r | independent repeat 0, 1, 2 |

Task = ((5p+b) × 2+d) × 3+r. Each point occupies 30 consecutive IDs.
Half-history slice counts in beta order are 8,16,32,64,128 at coarse
dt and twice those at fine dt. Thus the ladder spans below 1/V0 to
above both 1/h and 1/V1. This probes microscopic scales without assuming
an inverse many-body gap. The three deepest times span a factor of four.
The channel splitting admits O(dt) global bias. Check both steps directly.

Use Generator(PCG64([2026122707,N,p,b,d,r])). In each task take 128 blocks
of 64 IID half-pairs. Use batches of 16,4,1 respectively for N=5,10,15.
Draw in block, batch, slice order, real then imaginary, left then right,
unchanged channel order. No reuse between tasks. IID Gaussian integration
has no burn-in, Markov autocorrelation or tuning window. Two independent
4096-pair halves and their 8192-pair full estimate distinguish sample
sensitivity from repetition spread. At N5 each deepest fine task uses
8192 × 512 single-particle exponentials. Total 270 tasks per size.
These are work counts, with no throughput or power guarantee.

## Numerical choices

Reuse physics.py projectors, boundaries, channels and polynomial Slater
insertions. Keep the Gaussian spin term. As in the benchmark, analytic
integration of the imaginary identity mode gives exp(−beta lambda0 N/4)
across both histories. Every eight slices factor each bare Slater into
Q R, propagate Q and accumulate sign and log magnitude of det R. Restore
conjugated left and ordinary right determinants and the identity factor
before combining bare columns. No energy shift, reference vector, path
ratio, altered sampling density or step extrapolation. QR controls column
collapse but cannot eliminate cancellation or guarantee tail sampling.

Task files t000 through t269 use JSON for metadata or failure and NPZ
for final summaries. Groups first, second, full each store complex_mean
and real symmetrized matrices in G,K order, raw_cov (flattened real
then imaginary), matrix_cov and matrix_se (row-major G then K), plus
value, bias, se and cov in JSON axis order (energies, signed gaps from
L0+, phases). Only in-memory blocks. Use joint leave-one-block ratios,
central values uncorrected, bias (B−1)(mean deletion − central), covariance
(B−1) times population covariance of deletions. Matrix covariance is
block sample covariance divided by B. Invalid quotients stay unavailable.
levels.csv includes all groups, changes.csv gives independent differences
and quadrature SE. Never pool repetitions. Keep all flagged estimates.
The table generator does not read ED or decide overall acceptance.

## Predeclared gates

Every required test must pass at every point. A missing, nonfinite or
failed quantity vetoes advancement. A zero self-gap is definitional and
excluded from error tests. These are engineering tolerances in H units,
not simultaneous probability bounds. A large error bar cannot certify.

1. Require worst QR triangular condition ≤1e8 and restored log factors
   within [−300,300]. For every group and label require positive central
   and deletion G diagonals, max/min central diagonal ≤1e9, diagonal
   relative G SE ≤.05, and Re mean G / mean |G| minus four jackknife
   SE ≥.1. For both G and K diagonals require magnitude ESS
   (sum |x|)^2/sum |x|² ≥5% of draws and largest |x| share ≤1%.
   Require mean absolute bare-term bound / mean |x| ≤1e6 to flag
   trial cancellation. These diagnostics cannot exclude unseen rare tails.
2. For every energy and nontrivial gap require positive SE ≤.035 full
   and ≤.05 per half. Absolute jackknife bias and largest single-block
   deletion displacement must each be ≤.5 SE. The independent halves
   must agree within both four combined SE and .20. This compares the
   two contributions to the doubled sample without treating the nested
   first/full estimates as independent. Every pair of full repetitions
   must agree within both four combined SE and .15.
3. At every beta compare coarse/fine full estimates per repetition.
   At each step compare all three pairs among beta .16,.32,.64 per
   repetition. For energies and gaps require each difference ≤.10 in
   magnitude and ≤4 combined SE + .025. Earlier adjacent beta changes
   are descriptive. No moving the plateau.
4. After locks, compare every full repetition at each beta and dt with
   matching continuous FuzzifiED. Require absolute energy and gap
   discrepancies ≤.10 and ≤4 MC SE + .025. For every symmetrized matrix
   coordinate ij set S=sqrt(Gref_ii Gref_jj) using positive reference
   diagonals. Divide discrepancy and SE by S, including symmetry zeros.
   Require scaled SE ≤.05 for G and ≤.05 N for K. Require scaled absolute
   discrepancy ≤4 scaled SE plus .01 for G or .025 N for K. This tests
   absolute normalization without an exponentially rigid absolute SE cap.
5. At all three deepest times require the exact finite quotient and gap
   each within .05 of its true sector-minimum counterpart. Also require
   every corresponding full MC energy and gap at both steps within .10
   of the true target and within 4 SE + .05. Require converged independent
   reference evidence. Report signed finite-target and minimum discrepancies
   separately, so projection bias cannot hide behind sampling noise.

Report every coupling, missing label, uncertainty and failed gate. If the
depth or statistics are inadequate, stop at this size. Only after a pass
and full report may the next size use the same commands with 10 then 15.
No adaptive extension or selection. Preserve old studies. Retain final
tables and aggregate files. No path or checkpoint cleanup is needed.
