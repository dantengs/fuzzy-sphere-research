# N3 complete-shell G/K freeze candidate, ising-af-gk-n3-r1

**Unfrozen.** Choose n=3 orbitals and n fermions, the smallest enlargement
at half filling. This adds a spectator to pair contractions and an L=2
sector while still allowing complete trial coverage. Test every representative
and every matrix entry. Full-space coverage grows combinatorially and gives
no evidence about truncated bases or large-n scalability.

The paused design used MC base 514e169bb10b17cb68e6bfdd775d6cc311833d2a.
Use cleared 392708389f66d4f1803faee8b9750f1491b70ed2 for reuse on a separate
branch. The only historical definitions used were basis, action and operators
in experiments/so3_deep/ising2/trial.py at
c07d8cabd6a35b7a2ba690488727dd95cbb08ba2, read statically.

No physical work until small-v2 certification and complete release, independent
ED agreement, independent mathematical and source review, a new timestamped
joint freeze and successful allocated preflight. Only gate clearance should
reach the new clean authors. Do not use measurements to choose settings.
Failure or insufficient evidence keeps execution closed.

## Fixed physics and changing geometry

Use orbital spin s=(n−1)/2, m=i−s, ascending i with up before down.
T is −3.16 times the flavor flip on each orbital. Use

    H = c† T c + sum_abij U_abij c†_au c†_bd c_jd c_iu .

At fixed a+b=i+j on ordered orbital pairs define
y_ij = sqrt(binomial(n−1,i) binomial(n−1,j)) and w_ij=(i−j)y_ij.
Use U = 9.5 yyᵀ/(yᵀy) + 2 wwᵀ/(wᵀw) in that block, omitting the w
term only for a zero vector. Other blocks vanish. Lowering the stretched
orbital pair gives y, and lowering the antisymmetric highest pair one
weight below gives w up to normalization. These are J=n−1 and n−2.
For n=3 the remaining J=0 channel has zero weight. Hold the field and
both pseudopotential strengths fixed. Rebuild the normalized projectors
and field decomposition for this shell. No two-orbital swap shortcut,
extra factor, same-flavor term, shift or trace normalization.

## Complete trial and label convention

M=0 requires three indices summing to three with at most two equal.
Only (0,1,2) is possible in ascending order. Use all eight products
of spinors ±=(up ± down)/sqrt(2), creators in ascending orbital order.
X swaps flavors with vacuum fixed, including the minus sign for each
double occupation. Each product has parity equal to its spinor sign product.

For p=+ then − let A_p have all signs p and B_p(i) have p at i and −p
elsewhere. Within each parity use bare order A,B0,B1,B2. Define the
columns of the real transformation Q in this order.

| Label | Ordered boundary columns |
|---|---|
| L0p | A, (B0+B1+B2)/sqrt(3) |
| L1p | (B0−B2)/sqrt(2) |
| L2p | (B0−2B1+B2)/sqrt(6) |

L+ annihilates A. Only unequal neighboring spinors allow an upward hop.
Interchanging them changes the sign of the created double. Thus on B,
L−L+ is twice the three-site path Laplacian. The columns above diagonalize
it with eigenvalues L(L+1). This fixes phases without spectral input.

## Auxiliary fields and phase

Use nine trace-orthonormal Hermitian F_r in order E_ii, then for i<j
lexicographically (E_ij+E_ji)/sqrt(2), −i(E_ij−E_ji)/sqrt(2).
For ordered pair U set C_rt=Tr[(F_r ⊗ F_t)U]. Hermiticity and pair
exchange give a real symmetric C. Rotations split this real operator
space into ranks k=0,1,2 once each. Construct orthogonal projectors P_k
from I/sqrt(3), the three spin-one generators individually normalized
in Frobenius norm, and the complement. Rotational invariance gives

    λ_k = Tr(P_k C)/(2k+1)        C = sum_k λ_k P_k
    R = sum_k sqrt(abs(λ_k)) P_k
    S = sum_k sign(λ_k) sqrt(abs(λ_k)) P_k
    A_r = sum_t R_tr F_t         B_r = sum_t S_tr F_t .

Here A_r,B_r denote channel matrices, distinct from the trial names.
RSᵀ=C implies sum_r A_r ⊗ B_r = U even for signed coefficients.
No fitted cutoff. At authorized startup require imaginary leakage,
projector algebra and both reconstructions within 1e−10 absolute
Frobenius error, sealed on failure.

For each slice use independent circular unit Gaussians z_r (component
variance 1/2). Sandwich the exponential of sqrt(dt) times the flavor
blocks sum z_r A_r and −sum conj(z_r) B_r between exp(−dt T/2) factors
in interleaved order. On lifting to Fock space only up/down cross terms
survive Gaussian averaging at quadratic order. Those bilinears commute
and normal order to the stated pair insertion, giving −dt V. This fixes
the generator. Noncommutation permits O(dt²) local and O(dt) accumulated
error. No extrapolation. Orthogonal channel rotations preserve the law.
In each rank exchange sends z to −sign(λ_k) conj(z) for active channels.
Complex conjugation reflects the imaginary basis directions and conjugates z.

The scalar coefficient Tr(U)/3 is positive. An imaginary scalar field
produces a common phase tripled on a ket. Against a zero-field other half
this permits negative real parts and complex overlaps in open neighborhoods.
Sample the Gaussian law directly, retaining phases. No determinant weighting,
phase quenching, ratios per path or positivity claim.

## Absolute G and K

Use independent left and right histories to beta/2, shared across all
bare boundaries on each side. For 6 by 3 Slaters D,E use m=D†E and h=D†TE.
G=det(m). For the field insertion sum the three determinants replacing
one column of m by the corresponding column of h. For the interaction use

    P_D(a,b,q) = det D[[2a,2b+1,q], :]
    K_V = sum_abijq conj(P_D(a,b,q)) U_abij P_E(i,j,q) .

The row order annihilates up first, then down. The six spectator modes
resolve the one-particle identity with no factorial. Repeated rows vanish.
Use alternating products without inverses, cutoffs or division by overlaps.
Apply Q† and Q to both matrices before diagonal absolute masses. Retain
complex block means, all off-sector entries and masses. Analyze the real
symmetric means. For an invertible averaged sector map W, the population
pencil (W†W,W†HW) is congruent to (I,H). Wrong propagation can therefore
reproduce roots. Direct matrix checks are mandatory.

## Standalone ED agreement required

Exchange only a separately frozen specification of physics, ordered
boundaries, wire schema and checks. No shared implementation, vectors or
data. Independently build the full three-fermion Hamiltonian using orbital
Clebsch–Gordan projectors and canonical fermionic signs. Resolve total
L, M and X, verify magnetic partners and compare the pooled repeated
spectrum with the unsplit space. Construct boundary columns V independently
and verify membership, orthonormality and completeness at M=0.

* Require exactly L0+, L1+, L2+, L0-, L1-, L2- in each successful map.
  Representative widths are (2,1,1,2,1,1). Diagnostics require magnetic
  multiplicities (2,3,5,2,3,5), summing to full dimension 20. Require
  strict JSON integers for counts, unique keys and finite numbers.
* spectra.box gives ascending absolute M=0 energies with repetitions.
  matrices.box gives H0=V†HV, projected sector roots, and ordered finite
  entries at beta 0.02 and 0.04 with beta,G,K,metric,roots. With sector
  projectors applied to exp(−beta H/2)V form W†W,W†HW and check against
  V†exp(−beta H)V and V†H exp(−beta H)V. All matrices are 8 by 8
  including cross blocks. No stochastic inputs.
* diagnostics.box retains v2 residual fields and failures. Require no
  failures and absolute Frobenius residuals ≤1e−10 for Hermiticity,
  commutators, orthonormality, projection, completeness, eigenpairs,
  imaginary leakage and exponential identities. Use max absolute sorted
  differences ≤1e−10 for spectral checks. Audit recomputes from H0,
  checks supplied matrices, metrics and roots, and directly compares
  supplied full against projected and each finite array per label.
  Preserve v2 staged failure envelopes and every partial checkpoint.

## Prospective numerical and statistical freeze

Carry forward the small design as a fixed comparison standard. Its precision
and phase requirements may prove unattainable here. No pilot or adaptation.

* In order (beta,dt) = (.02,.005), (.02,.0025), (.04,.005), (.04,.0025).
  Last primary, all mandatory. Per grid use eight independent PCG64
  streams seeded by [2026122303, zero-based grid, zero-based stream].
  Each has 64 consecutive blocks of 512 IID half-pairs. No burn-in or
  thinning. Draw standard normals once per half-step index in C order
  (2,1024,9) for real/imaginary, left then right batches, channels.
  Use complex128/float64, short unstabilized products, fixed reduction
  order. Nonfinite values fail the attempt.
* Whiten each real symmetric metric strictly above max(1e−12,1e−9 times
  largest eigenvalue). Preserve all metric and retained pencil roots,
  conditioning, imaginary and anti-Hermitian norms, and original pencil
  residuals. Require full central rank and residual ≤1e−10. Sort within
  label only. Central rank/count loss prevents ordinal matching there.
  Keep reduced values. ED gaps ≤1e−10 form unresolved groups. MC gaps
  ≤max(1e−10,4 times sum of adjacent SEs) are unresolved. Neither can pass.
* Delete one whole block jointly across labels and re-solve. For 512
  deletions use 511 times population covariance of ordered replicates,
  SE from its diagonal, bias 511 times (deletion mean − central).
  Also solve each stream. Any deletion or stream rank loss or solve
  failure invalidates that sector's uncertainty and vetoes certification.
  Preserve all replicates, labeled stable-subset covariance and available
  differences. Require symmetry, PSD and diagonal agreement with SE²
  within 1e−12. Independent grids have zero design cross covariance.
* Require each SE in (0,.05], absolute bias ≤0.5 SE, stream sample
  SD/sqrt(8) ≤2 SE. Compare uncorrected roots to both full and same-beta
  finite targets within 4 SE + .005. Both step halvings and fine-step
  beta change must agree within four times quadrature-combined SE + .005.
  Report signed differences and descriptive errors for unresolved roots.
* For each grid use sample covariance of 512 real symmetrized block
  vectors divided by 512, flattening G then K row-major (128 entries).
  Check covariance symmetry and PSD to 1e−12 and nonnegative diagonal.
  Require SE ≤.005 for G and ≤.05 for K and absolute same-beta discrepancy
  ≤4 SE plus the respective limit, including symmetry zeros. Each boundary
  requires strictly positive mean absolute diagonal G and real mean
  diagonal G divided by that mass ≥.2. Check block triangle inequality
  to 1e−12. These are engineering gates without a calibrated bias bound
  or simultaneous coverage guarantee.

Require every check, every grid, authenticated complete inventories and
identical canonical replay. No retries, extensions, dropped ordinals or
replacement seeds. Missing evidence is inconclusive. Preserve every attempt,
including interruptions, and report the union of labels and ordinals,
failed checks, uncertainties or reasons absent, correlations and all
computable values after independent locks and authorized audit. Replay
complete surviving grids descriptively only on failed attempts.

## Implementation, custody and resource envelope

Reuse the reviewed v2 transport, supervisor and custody design subject to
fresh review. Replace model, propagation channels and contractions.
Parameterize identity, sector slices, axis labels, matrix widths, masks,
failure recovery and audit dimensions. Remove all hard-coded small counts.
Require synthetic checks of polynomial minors at singular overlaps against
independent exterior algebra, label permutations, count and tie vetoes,
rank loss, replay, covariance indexing, missing stages and contradictory
authenticated arrays. Include a complete encrypted positive audit. Synthetic
fixtures must have no physical content and remain outside role snapshots.

Use separate preflight, MC, ED and audit Slurm jobs pinned to the same
actual epyc9755 node. Revalidate hostname, scheduler identity, runtime,
library origins, role-specific source hashes and single BLAS/OMP thread
each time. Pin /nfs/work/researcher/ising_af_gk_v2_20261220_ops/runtime/bin/python
with -B -E -s, Linux Python 3.9.25, NumPy 2.0.2, SciPy 1.13.1 and
cryptography 36.0.1 subject to fresh inventory verification. Any mismatch
vetoes execution or certification. Separate immutable snapshots, fresh
IDs, paths, keys and write-once inventories under shared researcher give procedural
isolation only. Seal both streams, exceptions, progress artifacts and
receipts. Expose process status only. Reconcile every job independently.
No access across roles. Only the private custodian compares after locks.

Budget by work count, without measured timings. Across all grids there
are 1,048,576 pairs, 9,437,184 individual half-history slices (one 6 by 6
exponential each), and 67,108,864 bare boundary pairs. Batch over 512
pairs, propagating a single matrix per half before applying boundaries.
Contract U into spectator tensors before contracting boundary pairs.
A complex (512,8,8,3,3) overlap buffer needs 4.5 MiB. The 2,048 complex
block pairs occupy 4 MiB before masses, JSON, encryption and replication.
Keep one block active during propagation and bound temporary arrays.

Propose one CPU per job, serial streams with batched operations for
deterministic replay. MC cap 24 h and 8 GiB, requiring about 110 slice
exponentials per second averaged over all overhead. Allow 1 h and 4 GiB
each for preflight and ED, 2 h and 8 GiB for audit, 8 GiB private storage
total plus independent custody copies. Verify capacity with nonphysical
shape-only benchmarks before freezing resource limits. No automatic
parallel fallback. A future stream-parallel variant would require separate
attempt accounting and a new freeze.

## Unresolved before execution

Independent reviewers must verify the pair recoupling, rank decomposition,
exchange and conjugation laws, boundary phases, spectator signs and ED
schema. No algebraic obstruction identified for this shell. Invertibility
of the finite-step mean map, actual phase and error control, conditioning,
throughput and queue limits are unverified. No physical validation has
been performed. This proposal authorizes no run or further enlargement.

## Reproduction and custody interface

Only PLAN_N3.md and CONTRACT_N3.md apply to this branch's N3 study.
The inherited PLAN.md, REFERENCE.md and CONTRACT.md belong to the small
study. Keep them out of N3 inputs. Do not import the coupling proposal.
The immutable independent wire contract is CONTRACT_N3.md from
7eef6bd95e38cc303be275ee580626f7cc21a065 with SHA-256
a8f0799fbd39c81659a2264d6815a16e54c1811c8d173f6370d375d562d1c305.
The ED author receives only that document and operational instructions.
Freeze the complete new source pin, configuration, declared resources,
runtime inventory, contract and signed review decisions together. Require
a separate eligibility record for the small-trial gate. The supervisor
cannot establish these external facts.

In a disposable source copy use the pinned interpreter and flags from
above for the following nonphysical test command.

    python -B -E -s -m unittest test_minors test_synthetic

The tests use unrelated tensors, dummy draws, diagonal algebra stubs and
disposable encrypted files. Windows substitutes a portable final writer.
Require Linux verification with real directory sync, startup paths, core
dump suppression, fd 3, private capture, dummy supervisor and both role
preflights before science. Verify venv, .pth, interpreter and image
against inventory. Run transport.preflight privately. Fail closed on
missing verification. Any capacity benchmark uses only unrelated arrays
on an allocated epyc9755 node. No model data or workflow launch for it.

Use read-only flat MC snapshot model, sampler, estimator, spectrum,
workflow, transport and supervisor (.py). Separate audit snapshot model,
spectrum, transport, evidence, audit and supervisor. ED uses independent
code and separately supplied launcher. No tests in these snapshots.
Use umask 077, private 0700 directories, no network or untrusted imports.
Only after all gates, infrastructure invokes the pinned executable as

    python -B -E -s supervisor.py MANIFEST_JSON NEW_PRIVATE_RECEIPT

Set GK_MANIFEST to lowercase SHA-256 of manifest bytes and GK_JOB to the
actual Slurm job ID or array_jobID_taskID in the form JOB_TASK. Supply
exactly 44 ASCII bytes of a fresh Fernet key then EOF via pipe fd 3.
Manifest fields are role (mc or ed), python (absolute pinned path),
entry (workflow.py for MC), target (fresh absolute output path), sources
(flat filename to SHA-256 map including launcher), attempt, image, config,
key_id and submitted. Bind config digest to this revision. Register all
before process creation. Capture both scheduler streams privately, seal
startup failures and reconcile host, timestamps, allocation, termination,
warnings, wall time, CPU and RSS, receipt tokens and every ciphertext
digest independently. Never infer authorship or certification from a key.

For grid i in order use (steps,dt) = (4,.005), (8,.0025), (8,.005),
(16,.0025). Instantiate Generator(PCG64([2026122303,i,j])) once per
stream j. Advance continuously over ascending blocks. Each slice uses
one float64 standard_normal call, multiply real + i imaginary by
sqrt(dt/2). Preserve multiplication order f @ expm(v) @ f @ product.
Blocks contain run manifest digest, version, grid identity and all stream
IDs in identity, chain, block, real, imag and mass. Matrix axis order
is G,K then row,column. Record environment, block-i-j-b, prediction-i,
complete and any failure as exclusive encrypted .box files. Preserve all
partial writes. Canonical replay re-analyzes blocks without new draws.

After independent locks register audit.audit_once at a fresh private
target with three distinct Fernet objects. Attestation requires reviewed,
attempts_reconciled, authorized, locks_verified, independent and
origins_verified true after external verification. scheduler_success
requires verified success of both jobs. mc and ed contain manifest digest,
folder and registered files (filename to ciphertext SHA-256), plus origins
for mc. Omit absent roles and document absence. Never invent a missing
digest. Account for unexpected, corrupt, missing and quarantined items.
Retain both prediction and replay, exact canonical JSON comparison,
labeled covariance, stage snapshots and conflicts. No recovery overrides
a failure. Seal audit.box, retain independent evidence on write failure
and require reconciliation of the audit job itself before release.


## Source review repair before freeze

Relative to 1d42a239fd97bf83a6ee34463c54ca6a985c6402 the audit now checks
G* and K* directly from the H0 decomposition, with spectral functions
exp(-beta E) and E exp(-beta E). It retains the H0 times supplied G
comparison. Check Hermiticity before using triangular solvers. Compare
each supplied metric to both metric targets and each supplied finite
energy to the H0 sector roots, supplied full roots and supplied pencil.
The original tolerances, seeds and sampling plan apply unchanged.

The private report retains ed_checks, gates, numerical_gates and their
exceptions. Failed comparisons, unavailable prerequisites and malformed
evidence have separate entries. A contradiction in reference evidence
vetoes certification even if all MC precision checks succeed. Unavailable
evidence is inconclusive. Mask arrays identify individual matrix failures.
Compute uncertainty and discrepancies independently when an operand is
missing. Root and matrix correlations use the recorded axis order.
Zero-variance axes give null correlations. Missing axes and unavailable
covariance have explicit reasons. Between independent grids the design
covariance is zero and correlation requires both variances positive.

Attempt central, stream and deletion solves independently. Keep each
exception or reduced solve. Only complete deletion sets supply descriptive
SE and covariance. Bias additionally requires a supported central result.
Stream SE requires all stream solves. Descriptive fields under unstable
sectors never enter inference or acceptance. Preserve all missing indices
and raw attempts. No reconstruction makes a failed attempt eligible.

The shared success and failure contract is unchanged. Pending independent
confirmation, the adapter can describe an optional failure.box partial
map for the failed stage only. It requires a consistent envelope, stage
prefix and inventory. Spectra and projected arrays must identify complete
ordered labels. Partial finite metric and root arrays require the matching
completed matrix checkpoint and beta, valid counts and sufficient metric
support. Keep original payloads, sources and conflicts. Unrecognized
encodings remain opaque. Any new shared field requirement or checkpoint
inventory needs a separately identified standalone agreement before freeze.

An in-memory notification is not durable. Before private destination
creation only independently captured diagnostics may survive. A handled
exception can preserve successfully sealed sections and a failure envelope
if that write succeeds. A kill, node loss or secondary write failure may
lose the active block, all unsealed ED snapshots and even the envelope.
File sync alone does not guarantee directory-entry persistence. Reconcile
surviving independently registered ciphertexts, scheduler records and
receipts, explicitly mark every absent item, and retain truncated files
without decoding. An absent envelope supplies no inferred stage history.
Require independent ED durability review and allocated verification.
