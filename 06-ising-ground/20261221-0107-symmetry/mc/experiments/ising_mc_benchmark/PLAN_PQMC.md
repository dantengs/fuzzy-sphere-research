# N5 importance-sampled finite-projection screen r1

Use PQMC_CONTRACT.md unchanged for all nine points and four columns.
This stage tests finite-time estimation only. It cannot authorize N10.
The coordinator knows historical results. The author used source and
algebra only. Require independent source review and freeze before runs.
Keep reference and sampler separate until both outputs are final.

## Distribution and estimators

Two independent half paths under the base product standard normal measure
mu serve all columns. For each time slice use z=sqrt(dt/2)(x+i y).
The one-body generators are sum z_r A_r up and -sum conj(z_r) B_r down,
where sum A_r tensor B_r = U with signed channel coefficients. Before
integrating out the scalar mode, E[zz]=0 and E[z conj(z)]=dt I, so the
second-order term in the exponential gives -dt times the interaction,
with no same-spin term. Sandwich with the transverse-field half steps.
Allow O(dt) global error from noncommuting channels. The positive identity
channel lambda has imaginary generator i y sqrt(dt lambda/(2N)) Ne.
At Ne=N it commutes with everything. Replace that component by its exact
Gaussian average, giving exp(-beta lambda N/4) across both halves.

Contract the propagated Slaters with the original H using singular-safe
exterior products. Every eight steps QR each bare column determinant,
restoring conjugated left and right determinant phases and log volumes
before trial mixing. Fail on triangular condition above 1e8 or combined
log factors outside [-300,300]. No clipping or dropping bad proposals.

For complex path matrices g,k use w=||g||F+||k||F/Escale, with
Escale=N h+floor(N²/4)V0 bounding field plus opposite-flavor pair norms.
This envelope bounds both reweighted contributions and covers singular
overlaps with nonzero k. Sample pi=mu w/Z. A simultaneous null has zero
target density. Stop on any encountered zero or invalid weight.
E_pi[(g,k)/w]=(G_dt,K_dt)/Z. Retain complex entries, then use real
symmetric means by conjugation and left/right exchange symmetry. Divide
both by the real G mean trace over the four boundaries. Z cancels.
Absolute G,K are unavailable. Absolute energies are ratios of real
diagonal means, gaps subtract L0+, and phase is Re mean(g_aa/w) divided
by mean(|g_aa|/w). No determinant square or sign-free assumption.

## Fixed array

Use the whole-path pCN rule from existing_sampler.py, without its SO5
weight. This is our implementation, not verified Meng group code.
Propose sqrt(1-s²) path + s independent normal noise for both halves.
Base Gaussian reversibility leaves log u < log w_new - log w_old.
Start s=.3. In warmup i=0..1023 add (i+10)^(-.6)(accepted-.45) to
logit(s). Freeze s and keep all 4096 subsequent states including repeats.

| index | values in order |
|---|---|
| p | 0..8 as in contract |
| b | beta .08, .16, .32 |
| d | dt .005, .0025 |
| c | zero, Gaussian, zero, Gaussian |

Task ((3p+b)*2+d)*4+c uses PCG64([2026122808,5,p,b,d,c]).
The depths span the inverse V0 scale and reach roughly 1/h. Halving dt
checks discretization at each depth. Four independent streams allow two
starts of each kind. Each task evaluates 5121 paths including initialization,
16 to 128 ten-dimensional matrix exponentials per path, 61,943,616 total.
No assumed throughput. Use ResearchCluster normal, constraint epyc9755, one CPU
each, array 0-215 inclusive (216 tasks). Python 3.9.25, NumPy 2.0.2,
SciPy 1.13.1. From experiments/ising_mc_benchmark with fresh shared OUT
and frozen commit REV run the first Python command per task, the second
once after all tasks terminate, including failures.

    export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
    python -B pqmc.py "$SLURM_ARRAY_TASK_ID" "$OUT" --source "$REV"
    python -B pqmc_table.py "$OUT"

## Fixed checks

Keep each chain separate. Save tNNN.json settings or failure and tNNN.npz
summaries for first 2048, second 2048 and full 4096. No trajectories.
Recompute all ratios in each contiguous delete-128 jackknife (16 or 32
blocks). Store joint covariance, SE and estimated bias for energies, gaps,
phases and row-major normalized G,K. Use central estimates without bias
subtraction. Keep complex normalized means for inspection.

For log w, real G diagonals and linearized energy, nontrivial gap, phase
and normalized matrix ratios, estimate g=2 tau_int by FFT autocovariances
normalized at lag zero. Sum consecutive positive lag pairs starting (0,1)
through at most n/4 lags, double and subtract one, floor at one. Undefined
or no truncation fails. Require every g<=32 (block >=4g, ESS >=64 per
half and >=128 full). This diagnostic cannot exclude slower unseen modes.

Require full acceptance .10 to .95. For each half and full require finite
estimates and SE, positive metric diagonals, G condition <=1e8, diagonal
G block signal/noise >=5 and phase minus 3 SE >=.10. Each normalized G,K
entry SE <=.025,.25 respectively. Each energy and nontrivial gap needs
0 < SE <=.22 per half and <=.15 full, absolute bias <=.5 SE and maximum
deletion shift <=.8 SE. These precision caps resolve sub-field-scale
changes and limit sensitivity to single blocks.

For those energies and gaps require absolute differences within BOTH
the following caps and four quadrature SE (add .05 to the latter for dt).
Compare disjoint halves (.60 cap, approximate independence subject to
mixing checks), every full chain pair (.45), and matching c across steps
(.35). Require full chain SD <= twice RMS internal SE. Report levels.csv,
changes.csv and spread.csv. Adjacent beta changes are descriptive.

After lock the independent comparison must check every full chain against
continuous finite-time FuzzifiED. Limit absolute deviations to min(.35,
4 SE + .05) for energies and nontrivial gaps, min(.08,4 SE + .01) for
each normalized G entry and min(.8,4 SE + .05) for each normalized K entry.
Allowances are fixed discretization budgets. Report true sector minima
and finite projection biases separately. Any missing, failed or discordant
case fails the screen. Preserve all attempts without pooling or extension.
Require a separate reviewed convergence study demonstrating thermalization,
mixing, step and deep projection stability and accurate sector minima at
all nine points before enlargement.
