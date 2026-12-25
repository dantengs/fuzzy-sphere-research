# N=12 direct projected Hamiltonian pilot

## Scope / 范围

V0=1, half filling, g=1, M=0. The physical seed definitions and
target sectors follow plan.md.

No ED input, spectrum, eigenstate, fitted time window or full neutral
basis is required.

The two independent jobs are dmain and drep. Both use the same fixed
algorithm and sample count. The statistical unit is an independent group.

Primary outputs are vac2, J2, phi2, S2 and T1.
The numeral denotes the Krylov dimension.
S2 is the second scalar Ritz root, measured relative to vac2.
T1 is compared with vac1.
All other depth-one outputs are truncation diagnostics.

These quantities characterize the specified trial subspaces.
An exact spectral gap, convergence to the desired low-energy state,
and a rigorous truncation error remain uncertified.

## Hamiltonian / 哈密顿量

Let F occupy flavors 03 at every orbital.

Set U=2N-1 and C=H/U-I. In the notation of plan.md, C=B+I.
The affine change preserves each fixed-depth Krylov space and
cancels the pole diagonal before the next sparse multiplication.

For fixed t, let u_ab denote the normalized contact CG coefficient
in states.contact.

The directed two-body transition f→h has coefficient

    [2 δ(f,h) - 1(f,h both in {03,12})] u_ab u_cd.

Only identical flavor pairs and the cross transitions 03↔12 occur.
The CAR application order is removal a,b followed by creation d,c.
The parity mask represents the XOR sum of the four occupation prefixes.
A constant parity corrects for the preceding toggles.

The stress seed is the anticommutator specified in plan.md.
On the pole F its diagonal contributions sum to zero because

    Σ_t q_t = 0
    q_t = 3(t-N+1)² - N(N-1).

For the disjoint cross transition the two orders commute and give
equal contributions. Thus the off-diagonal TF coefficient is

    q_t u_ab u_cd / [N(N-1)].

The stress operator commutes with the flavor rotations. Its orbital
rank remains two.

## Relative rotation / 相对旋转

A is the uniform Spin(5) orbit average of F.

For invariant sandwiches fix the left pole and integrate the relative
orientation. Choose the rotation

    R0 = c0 - s2
    R2 = s0 + c2
    R3 = c3 + s1
    R1 = c1 - s3

with y=c²=(1+x)/2 and s²=1-y.

The normalized S⁴ measure for the relative coordinate is

    6y(1-y) dy,  0 ≤ y ≤ 1.

The vac and T kernels use weight one.

For a shell configuration, let p and q count the 03 and 12 orbital
pairs. The beta integral of the additional x factor gives

    E[x F_x] = (p-q) A/(N+4).

Since phi multiplies the shell amplitude by 2(p-q),

    phi = 2(N+4) E[x F_x].

Rotational isotropy then gives the relative kernel

    4(N+4)² x/5.

For J, trace over ten orthogonal sp(4) generators normalized by
Tr D²=4, then divide by ten. The generator in plan.md has this
normalization.

Six stabilizer generators annihilate F. Among the four tangent
generators, one is parallel to the relative rotation and the other
three are equivalent under its remaining stabilizer.

Pulling the generator on the right back through R gives coefficients
one and x for the parallel and transverse terms, modulo stabilizers.

Use σx⊗I, weighted by m_j, for the transverse pole seed JxF.

The parallel generator is i times the real rotation generator.
Its two pole flips have relative signs N_up-N=±1.
The Hamiltonian conserves this charge.

Consequently one sparse current table suffices, with pair kernel

    (spin_i spin_j + 3x)/10.

This reduction must be independently checked against the original
diagonal J operator applied to A.

## Analytic overlap / 解析重叠

Change fermion ordering from 0123 to 0213.
The exchange introduces a minus sign when flavors 1 and 2
are both occupied on the same orbital.

For singly occupied doublets choose bases (0,-2) and (3,1).
Both one-particle rotations then have rows

    (c,-s)
    (s, c).

The empty and doubly occupied doublets are invariant.

Group determinants by the 2N doublet occupations, stored in base 3.
The low 2N bits z identify the second member of each single.

At N=12 the largest possible packed-key bound is

    3^24 × 2^24 < 2^63.

For two matching determinants with d doubly occupied doublets and
2h differing singles, their overlap is

    (-1)^pop(z_right & ~z_left) y^(N-d-h) (1-y)^h.

The number of empty doublets is also d.
An odd Hamming distance is an error for the stored sectors.

Define

    a = N-d-h+2
    b = h+2.

Integrating the magnitude gives 6 Beta(a,b).
An x insertion multiplies this integral by (a-b)/(a+b).
The overlap sign is retained before the generator and channel weights.

## Sparse support and estimator / 稀疏支撑与估计量

Construct the following unprojected columns.

Scalar family

    F, CF, C²F, TF, CTF

Current family

    JxF, CJxF, C²JxF

Only two sparse Hamiltonian multiplications are required.
No deep per-configuration recursion is used.

For each selected left row, sum every compatible right row in its
rotation block using the integrated overlap kernel.

Partition all stored left rows into three exhaustive strata.

1. Core, where column zero is nonzero. Sum exactly.
2. Remaining rows with nonzero CF or TF, or CJxF for the current.
3. All remaining stored rows.

The third stratum includes the outside-shell support required by the
fourth moment and the stress residual.

For each sampled stratum R, define normalized column masses

    p_ij = v_ij² / Σ_{r in R} v_rj²

for columns with positive norm in R.

Mix these column distributions equally, then add the uniform floor.

    p_i = 0.98 mean_j(p_ij) + 0.02/|R|.

The cumulative probabilities are rounded upwards to the 53-bit
uniform grid. The actual resulting cell mass is used in the estimator.
Every stored row has positive proposal probability.

For row contraction D_i, the stratum contribution is the sample mean
of D_i/p_i. Add the two stratum means and the exact core.

This is an unbiased estimator of each projected bilinear moment,
subject to floating-point arithmetic and correctness of the analytic
rotation reduction.

Nonlinear Ritz roots, square roots and ratios have finite-sample bias.
Their jackknife bias is retained.

## Fixed random streams / 固定随机流

Use PCG64DXSM with

    SeedSequence([root, N, current, level, group]).

The root is 4122127301 for dmain and 4122127302 for drep.
Current takes values 0 and 1, level takes values 1 and 2.
Groups are numbered 0 through 63.

Each sampled stratum receives 1536 draws per group.
The two families use independent streams.
The scalar-family channels share their sampled rows.
Groups use paired deletion across all channels.

Each stratum replays group zero byte for byte.
Replay is excluded from the statistical sample.

The dispatcher freezes the snapshot and thread settings before import.
No automatic extension, replacement seed, pooled result or selection
between streams is allowed.

## Raw schema / 原始记录

raw.npz contains only numerical int64 and float64 arrays.

Prefix f denotes concatenated vac, phi, T.
Prefix j denotes J.

Suffix 0 denotes exact core records.
Suffix 1 and 2 denote sampled strata.

For a sampled stratum the statistic array axes are

    [group, draw, signed_or_absolute, moment].

The third axis is the signed peer sum and the sum of absolute
peer contributions, both already divided by the proposal mass.

The moment order for vac, phi and J is

    00, 01, 02, 11, 12, 22.

The order for T is

    00, 01, 11.

Core records omit the group axis and use no inverse probability.
The arrays ending in keys contain packed left determinant keys.
Arrays ending in p contain the actual sampled cell masses.

The canonical raw file SHA-256 and array shapes/dtypes are recorded
in summary.json together with the source hashes, package versions,
stream configuration, completion counters and replay status.

## Ritz and uncertainty / 变分与误差

For v in a channel define

    K_ab = <C^a v | C^b v>.

Use the exact-core K02 for the second moment.
Keep the independent K11-K02 insertion identity as a statistical
consistency test. T uses K11 directly.

The Hankel matrices of dimension d are

    G_ij = m_(i+j)
    D_ij = m_(i+j+1)
    W_ij = m_(i+j+2).

Normalize G by its diagonal norms. Retain eigenvalues greater than
1e-9 times its largest eigenvalue.

A missing rank in the full sample or any deletion prevents reporting
a root at the requested dimension.

Whiten G, diagonalize the symmetric Hamiltonian insertion and map
the reduced root e to E=U(1+e).

For the normalized Ritz coefficients c, retain the signed estimate

    r² = U² cᵀ (W - 2eD + e²G) c.

Negative squared residual estimates are preserved and flagged.
A residual norm is computed only when all relevant squared estimates,
including deletions, are nonnegative.

For each independent group deletion repeat all nonlinear operations.
Use same-deletion, same-depth differences from the scalar vacuum.

Let theta be the full estimate and theta_i the deleted estimates.

    SE² = (G-1)/G Σ_i (theta_i-mean(theta_i))²
    bias = (G-1)(mean(theta_i)-theta).

Store every deletion, the maximum absolute deletion shift, and the
corresponding group identifier.

The sign diagnostic uses the ratio of the estimated signed moment
to the estimated absolute peer mass. Its own deletion uncertainty
is computed independently.

The negative mass fraction is (1-sign)/2 after analytic orientation
and generator contraction. It does not characterize an unprojected
path-integral average sign.

The remaining gates are frozen in direct.json.

- Minimum moment, sign and positive-gap SNR of five.
- Effective groups at least half the group count.
- Maximum absolute group share 0.10.
- Maximum individual sampled draw share 0.02.
- Maximum deletion shift 0.50 jackknife SE.
- Maximum absolute jackknife bias 0.50 SE.
- Insertion identity discrepancy at most five SE plus roundoff.
- Independent replication discrepancy at most four combined SE
  plus roundoff.

Retain both estimates and all flags even when these screens fail.
MISSING denotes unavailable required rank.
UNRESOLVED denotes failed diagnostic conditions.
TRIAL_ONLY denotes a resolved signal within the chosen trial space.

These screening rules do not establish simultaneous confidence coverage.
Deterministic depth-one values have no Monte Carlo uncertainty in this
construction and do not constitute stochastic replication evidence.
S root ordering alone already implies nonnegative separation.
A positive trial separation does not identify an exact physical gap.

## Resource envelope / 资源预算

Let L=N(2N²+1)/3 count ordered orbital transfers.

The scalar sparse capacity is

    1 + L + floor(L²/2).

The current capacity is

    2[N + N binom(N,2)² + floor(N L²/2)].

The highest excitation shell requires two disjoint pair transfers
available in either order. The lower current shell follows from
orbital momentum conservation fixing one of the remaining indices.

At N=12 the larger capacity is below 16.2 million rows.
The current expansion uses 32 bytes per occupied row-capacity entry
plus a 2^25-entry int32 hash table.

Expansion, sorting and sampling workspaces are sequential.
The estimated principal array footprint is below 2 GiB.
The Slurm limit is 4 GiB per job.

Two single-CPU jobs are budgeted at 60 minutes each.
These are unmeasured engineering estimates. Actual peak RSS and CPU
cost require the separately authorized audited pilot.

No third Hamiltonian multiplication is planned.
The stress channel therefore uses a single-column Ritz estimate.

## Failure policy / 失败处理

A failed replay, nonfinite value, capacity violation, changed source
or invalid proposal fails the attempt.

The dispatcher retains and seals the entire failure directory.
Partial arrays can contain zero padding beyond the recorded completed
groups. They must never enter the estimator.

A scheduler timeout, OOM or interrupted seal is quarantined.
No automatic continuation, replacement or budget increase is allowed.

## Required independent audit / 必须独立核查

Before production use, a clean auditor should independently reconstruct
the following checks at N=3 and N=4.

1. Implement CAR transitions from the mathematical definition.
   Check all unprojected sparse columns, including signs and the
   diagonal shift. Check both orders of the stress anticommutator.

2. Construct A and the original diagonal J and phi seeds independently.
   Check charge, orbital angular momentum, Casimir, physical parity and
   the shell norm 6/[(N+2)(N+3)].

3. Independently integrate finite flavor rotations. Compare the
   doublet-order phase, packed keys, parallel/transverse J factors,
   phi normalization and beta kernels.

4. Sum contract(*env, rows) over every left row for small N.
   Compare the signed projected moments through degree four,
   and through degree two for T, with direct independent matrix
   multiplication on the shell seeds.

5. Check the insertion identity K02=K11, completeness of each
   stratum, positive proposal support, total proposal mass and
   the exact expectation Σ_i p_i D_i/p_i in each sampled stratum.

6. Require exact integer and key agreement. For finite direct
   moment checks require absolute difference at most
   1e-10 × max(1,abs(reference)). Preserve every mismatch.

7. After every separately authorized test, independently verify
   source AND raw outcomes. Check source hashes, RNG streams,
   keys, probabilities, sampled contractions, replay, moment
   reductions, jackknife deletions, metric ranks, residual signs,
   influence, summary flags and failure preservation.

8. Include manufactured rank-loss, negative-residual, overweight
   anchor and missing-group cases in the separate audited tests.

The auditor must have an independent input snapshot.
No reference vectors, eigenvalues or other reference results enter
the solver. Seal both sides before authorized comparison.

No numerical validation has been performed during development.

## Frozen implementation notes before any test

The T1 estimate uses sampled support. Only the depth-one vac, J and phi
energies come from the exact core alone. A zero empirical standard error
on a sampled quantity is flagged. Core contributions can dilute concentration
diagnostics. Review the sampled portion separately. The two scalar roots
are ordered by construction, so S2 positivity is not evidence of spectral
identification. The worker creates an exclusive empty output directory
before calling run(label, out). Numerical interpretation is deferred until
independent small-system controls and the raw replay are complete.
