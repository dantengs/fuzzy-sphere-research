# Ising AF GK v3 prospective freeze candidate

Scope is the two-flavor model in REFERENCE.md. Execution follows joint freeze and independent review. No larger size,
fits, ED software or historical data in this snapshot.

## Definitions and sign analysis

Original basis provenance, as documented at the pinned base. Source inspected via git show only, c07d8cabd6a35b7a2ba690488727dd95cbb08ba2
experiments/so3_deep/ising2/trial.py basis, action and operators.
Adapted the orbital-major ordering, M constraint, field, exchange sign and
normalized pair projectors. At fixed i+j the symmetric binomial vector and
its (i-j) multiple select L=1 and 0 for two orbitals. Thus U = 5.75 I +
3.75 Swap. No four-flavor substitution or extrapolation of this identity
to other shells. All propagation, contractions and inference are new.

Write A_r=c_up^dag C_r c_up, B_r likewise down, with C_r the four
Hermitian orbital matrices in model.channels. Pauli completeness gives
sum C_r tensor C_r = U. Opposite flavors commute as bilinears and normal
ordering gives V=sum A_r B_r. With independent circular standard complex
Gaussians z (real and imaginary variances 1/2), a slice is

    exp(-dt T/2) exp(sqrt(dt) sum(z_r A_r - conj(z_r) B_r)) exp(-dt T/2)

where T is the field. The linear term averages to zero and the quadratic
term to -dt V. Noncommuting channels permit local O(dt^2) error, hence
global O(dt). Treat time refinement as a check only. No extrapolation.

The sampling density is positive. The fermionic observable has a phase.
Indeed a purely imaginary identity field with other channels zero supplies
a continuously variable common phase to both flavors, doubled on a
two-particle ket. With a zero-field opposite half this rotates any positive
diagonal boundary overlap through negative and complex values, persisting
in neighborhoods by continuity. This refutes configuration positivity for
these boundaries and this HS, without deciding other decompositions.
An antiunitary commuting with every propagator and squaring to -1, with
both boundaries ordered in corresponding Kramers pairs, would suffice
by conjugate pairing and even real multiplicities of the overlap matrix.
Flavor exchange alone supplies no such guarantee. Projector sums can also
introduce signs. Sample the Gaussian directly, without determinant
acceptance, phase quenching, ratios per path or overlap inverses.
Monitor Re mean diagonal G / mean absolute diagonal G per boundary.
Finite diagnostics cannot establish positivity.

## Basis and observable

In ascending orbital order take determinants of X-spinors (+,+), (-,-),
(+,-), (-,+), where +/-=(up +/- down)/sqrt(2). The first two have X=+
and L=0 by antisymmetry. Sum and difference of the last two divided by
sqrt(2) have X=- and L=0 and 1 respectively (orbital raising annihilates
the sum). This exhausts M=0. Equal-flavor orbital antisymmetry and the
symmetric orbital triplet times antisymmetric spin account for the full
space. Report two L0+, one L0-, one L1- in ascending sector order, with
M=+/-1 partners of L1- inferred by symmetry only. L1+ empty. No other
particle sectors targeted. Complete sector spans make the continuous
finite-beta pencil isospectral by invertible congruence. This small check
does not validate a truncated basis at larger sizes.

Independent left and right ket histories propagate to beta/2. Average
overlaps G and midpoint insertions K of the original H between them.
For overlap m=L^dag R use det m and the derivative det(m+t L^dag T R)
at zero. Contract the up/down two-row minors with U for V. These minors
are local pair annihilation amplitudes. No many-body transfer matrix,
occupation enumeration or spectral input. Apply q on both ends.
Real symmetrization preserves the finite-step expectation only. Retain complex raw block matrices including
off-sector entries. Project only after averaging. Use complex128 and
float64, short unstabilized products. Nonfinite estimates fail the attempt.

## Locked statistical design

Grid order (beta, dt) = (.02,.005), (.02,.0025), (.04,.005), (.04,.0025).
Last primary. All mandatory. For each use eight independent PCG64 streams
seeded by [2026122505, zero-based grid, zero-based stream]. This v3 namespace is disjoint
from every prior allocated science prefix in the supplied lineage.
Reserve 2026122057 (v1), 2026122202 (v2), 2026122303 (N3), 2026122404
(coupling grid) permanently for those designs. Also exclude synthetic
IDs 63009411, 7301, 69396 and 81573. Verify against external stream registration
at freeze. No history reuse or outcome-based selection. Record version
ising-af-gk-v3-r1 in each grid identity. Use one Generator(PCG64(seed))
per stream with no reset between blocks. At each half-step index draw
standard_normal((2,1024,4)) in C order, real then imaginary, left then
right batches, fixed channel order. Preserve the v2 reduction order.
Each stream has 64 consecutive blocks of 512 independent half-pairs, no burn-in,
thinning, adaptive selection or fitting window. IID construction gives
nominal independent count equal to draws, no Markov autocorrelation
correction. Check actual stream dispersion separately.

Whiten each real symmetric metric retaining eigenvalues strictly above
max(1e-12,1e-9 lambda_max). Report all retained Ritz values and metric
eigenvalues. Rank loss makes the whole sector unmatched and uncertainty
unavailable. Keep reduced values in predictions. Delete one whole block
jointly across sectors, re-solve sorted roots. Any stream-only or deletion
rank loss invalidates that uncertainty. Jackknife covariance is population
covariance of deletion estimates times 511, bias is 511 times their mean
minus full estimate (difference taken before multiplication). Independent
grids have zero design cross covariance. Report uncorrected energies,
one SE, bias, stream SE, signed ED deviations, step and beta differences.
No rounding for decisions.

Require all attempts accounted for, complete valid ED and MC locks, ED
diagnostics passing, all dimensions, all four grids and every root passing
audit.audit_once. Phase diagnostic >= .2 throughout. Each SE in (0,.05],
absolute bias <= half SE, stream sample SD/sqrt(8) <= twice SE.
Each absolute ED discrepancy <= 4 SE + .005. Both step halvings and
fine-step beta change must each agree within 4 times independent combined
SE plus .005. The absolute allowance is a prospective discretization
tolerance in H units, not an error bound. This conjunction is an engineering
gate, without a familywise coverage claim. Missing evidence is inconclusive
and blocks advancement. Retain every failure and computable value, including
unmatched roots. No retry, restart, extension, tuning or size increase
within v3. Any change needs a separate approved freeze.

## Scope of the sign and propagation checks

For these positive Pauli coefficients the uncentered Gaussian generator
is a sum of real spin differences and imaginary charge sums. The identity
charge mode is retained, including its phase. A centered trace or polarized
overlap positivity argument removes a configuration-dependent factor.
It cannot certify these uncentered matrix elements. We keep the spin
monopole and all constants in K. No layer multiplication, charge subtraction,
harmonic normalization conversion or shifted iteration enters the code.
The larger-shell pulse obstruction in the independent sign review is
representation-specific. The present benchmark does not extend its proof.

These are unnormalized boundary amplitudes, with no thermal trace.
Average the two halves independently. Orbital rotations rotate the isotropic
Pauli triplet by a real orthogonal matrix, exchange sends z to -conj(z),
and conjugation is compensated by conjugating z and reversing its Y component.
The law is invariant in each case. The averaged half map therefore respects
every sector, even for a finite step. Boundary projection suffices in expectation.
Within a complete sector the population pencil is D^dag D, D^dag H D
for the averaged half map D. Whenever D is invertible even an incorrect
sector-preserving map can give the same roots. Test propagation separately.

At every grid compare all 32 real symmetrized entries in G then K row-major
order against the exact continuous matrices in REFERENCE.md, including
symmetry zeros. Estimate joint covariance by block sample covariance divided
by block count. Require each SE <= .005 for G or .05 for K and absolute
discrepancy <= four SE plus that respective allowance. These engineering
limits cover finite-step bias provisionally and do not measure its order.
Report complex block means, imaginary and anti-Hermitian Frobenius norms,
metric spectra and retained conditioning, original pencil residuals, all
replicate spectra and labeled stable-subset covariance. Phase denominator
must be strictly positive. Require full central residual <=1e-10.
Apply the energy threshold to both full and finite reference energies.
MC gaps <= max(1e-10, four times sum of adjacent SEs) are unresolved.
Report sorted values and descriptive errors only for unresolved sectors,
without a pass. Apply the ED tie rule in REFERENCE.md. A central rank
loss leaves no ordinal matching in that grid. Replicate rank loss leaves
central differences available but no SE-dependent decision. Require
covariance symmetry, PSD and diagonal versus squared SE within 1e-12
absolute roundoff. Check block mass triangle inequality to 1e-12.
No acceptance from absent, duplicated, unverified or malformed evidence.

## Execution and custody

Use isolated Linux Python 3.9.25, NumPy 2.0.2, SciPy 1.13.1 and cryptography
36.0.1. MC needs no compiler, external timer or PyNaCl. Preflight after freeze on the
allocated epyc9755 node with nonphysical inputs, using the same interpreter flags
and environment. Import worker modules and call transport.preflight() in
private capture, verifying paths against pinned venv and sysconfig origins.
Also exercise fd 3 and supervisor on dummy payloads before science.
Preflight checks versions, batched expm shape and a disposable Fernet round trip.
Before either launch require both role preflights, including the synthetic
audit suite, on the allocated node. No science worker launch on any
preflight failure.

Choose any available epyc9755 node at allocated preflight.
Preflight, MC, ED and audit use separate Slurm jobs and allocations.
Record the actual preflight hostname and scheduler node identity. Pin
each subsequent job to that same physical epyc9755 node. The same-node
reservation in CONTRACT.md applies to each job independently. Normal
release between jobs is expected. Replay uses locked blocks and frozen
analysis inputs and requires no live state from the MC allocation.

Before each worker launch and again before audit and replay, verify the
actual host against the preflight identity and scheduler allocation.
Recheck the pinned interpreter, runtime image, library versions and
origins, frozen source bytes for that role, and single-thread settings.
Missing verification or any mismatch blocks the affected launch and
vetoes certification. Register each attempt separately and reconcile its
own job ID, allocation, receipts and terminal scheduler records. Preserve
all failed or interrupted attempts under the existing failure rules.

This candidate requires separate independent source review and a joint
timestamped freeze including CONTRACT.md, the sole shared specification.
REFERENCE.md is its identical local copy. Require all four multiplicities
including explicit empty L1+, and only nonempty sectors in spectral and
metric maps. Use fresh v3 registration, paths, manifests, attempts and keys.
Leave all previous snapshots and attempts untouched. Release every computable
level, uncertainty, correlation and failure before considering any larger
size, which requires small-trial acceptance and a separate plan.

Coordinator registers each role and attempt before process creation in
independent write-once custody. Verify timestamped Git and SHA256 manifests,
launcher, runtime image and import paths, inputs and settings. Both roles
run under the same Unix account, researcher. MC and ED require independent clean
authors, separate immutable read-only source snapshots, separate data
directories and distinct keys. Blinding protects against accidental
numerical access through custody controls and the requirement that neither
role read the other's source or data. With a shared UID, filesystem
permissions provide no security boundary against the account owner.

MC takes
model, sampler, estimator, spectrum, transport, workflow and supervisor .py
files only. ED takes its independent Julia project, package environment,
Python sealer and standalone contract,
with launcher supplied separately by infrastructure. No reference code or
artifacts on MC. Keep audit separate with model, spectrum, transport,
supervisor, evidence and audit. No untrusted directories on import paths.
Set umask 077, disable core dumps and use one BLAS/OMP thread. No network.

    python -B -E -s supervisor.py MANIFEST_JSON NEW_PRIVATE_RECEIPT

Supply the role Fernet key on inherited pipe fd 3 per REFERENCE.md.
Supervisor receives GK_JOB and GK_MANIFEST (lowercase SHA256 of manifest
bytes). Manifest JSON keys are role (mc or ed), python (absolute executable),
target (fresh absolute directory), entry (workflow.py for mc), sources
(flat filename to SHA256 including supervisor), attempt, image, config,
key_id and submitted (nonempty attempt ID, image and configuration digests,
custodian key identifier and UTC submission time). Supervisor checks source
inventory, sets thread environment and invokes the worker with authorized-mc
or authorized-ed and target. Register different attempts and destinations
for each role. Capture startup stderr privately on independent storage.
Expose only process JSON and job state. The encrypted receipt contains one
Fernet token per line. Check both worker and scheduler termination, warnings,
CPU and RSS, job ID, host, timestamps, wall and exit reason including setup,
failed attempts and submission overhead. Authenticate the receipt and full
ciphertext inventories by independent immutable registration. Fernet provides
confidentiality and authentication for key holders, without proof of authorship.

MC writes encrypted strict JSON objects environment, block-i-j-b for every
grid/stream/block, prediction-i and complete, each with suffix .box.
Exclusive creation and fsync per block. Preserve the first incomplete file,
failure.box when available and all scheduler records. Last intact block
defines durable progress. A crash can lose the active block and all later
work. On incomplete attempts enumerate every absent index, preserve every
readable record, and privately reconstruct only complete grids using
spectrum.analyze on authenticated complete block sets after lock for the
failure report. No resampling, substitution, acceptance or partial-grid
estimate. Use private scheduler stderr if receipt creation fails.

Custodian runs audit.audit_once once at a registered fresh path after
both locks with three distinct Fernet instances and verified attestation.
The attestation contains true flags reviewed, attempts_reconciled, authorized,
locks_verified, scheduler_success, independent, origins_verified plus mc
and ed objects giving manifest digest, folder and files (exact ciphertext
filename to SHA256 map). mc also has origins per preflight. Require exact
ED contract inventory, keep supplemental evidence outside both folders.
Verify attestation provenance, single invocation and receipt consistency
externally. Never populate flags from worker success alone. Reproduce the
MC analysis in the audit allocation on the same physical node as MC
using the pinned runtime. Require canonical JSON
equality, including all stream IDs and covariance axes. Any mismatch is
inconclusive. Decode only in private custody. Preserve audit.box, both
original inventories and all attempt evidence. Release the full outcome
including failures after lock and independent audit under standing user
authorization. No automatic enlargement.

Proposed MC budget one CPU, 4 GiB, 12 hours, 1 GiB disk, unbenchmarked.
Cost linear in histories and slices with small dense cubic exponentials.
Reserve separate one CPU, 2 GiB, one hour each for ED and audit subject to
mixed-runtime capacity verification including Julia startup, package
loading, private capture and sealing. These limits are provisional.
No sample extension. No physical validation has been performed.

## Evidence repair addendum before execution

Scientific inputs and thresholds are unchanged. The following reporting
rules apply to successful and unsuccessful attempts. Preserve the external
trust boundary. The custodian verifies the manifest, registration, scheduler
and receipt evidence, all surviving locks, key identities and read isolation
before attesting. A reconciled failed attempt is still a failure. If a role
is absent, omit its lock object and attest only to the verified survivors
and documented absence. Never set scheduler_success on incomplete attempts.
No access on an unverified global trust boundary.

Each lock's files map is the immutable registered per-file SHA256 inventory,
cross-checked against the supervisor receipt and custody records. On crash
use only independently registered authenticated digests. Never replace a
missing expected digest with a hash computed by the audit. Record absent,
receipt-only, quarantined, malformed, unexpected and failed items separately.
Only fixed expected files and failure.box may be decoded. Each authenticated
complete grid is replayed independently with unchanged analysis. Preserve
both the original and replay, recording identity and exact agreement.
A recovered replay or a locked-only prediction without all blocks is
descriptive only. Keep the authenticated ED failure.box envelope intact
under ed_coverage.failed.failure. Validate the failed stage against the
writer order, unattempted suffix, sealed inventory and completed prefix.
Ignore out-of-order payloads. Record discrepancies in ed_conflicts.
Only successful stages before the reported failure supply descriptions.
Read completed.spectra.spectra and retain dimension and multiplicities
as ed_spectrum_metadata. Assemble H0, projected and finite from their own
stages. For each contract beta in ascending order, select the corresponding
finite_i snapshot or its finite_i_matrices predecessor if unavailable.
Reject a stage with the wrong beta. Report conflicting shared matrix fields.
Use each time once. A matrix-only checkpoint supplies G and K without
roots or metric. Record missing target reasons per grid. Only completed
diagnostics supply recovered diagnostics. Keep checks and unsplit separate.
Prefer authenticated normal sections, retain original conflicting snapshots,
and label selected sources in ed_sources. Recovery never substitutes a lock.
An authenticated failure always vetoes acceptance, even after all numerical
stages completed and regardless of scheduler status.
All failure evidence, missing roles, verification disagreements and incomplete
inventories veto eligibility. A failed audit write remains a failed attempt
with the private scheduler fallback and original locked evidence preserved.

Report the union of all sector and root indices. Use unique known beta
identities for comparisons. Unknown or duplicate betas retain their own
coverage but cannot match. Count and rank each sequence separately.
Unresolved ED groups use inclusive adjacent ordinal ranges. MC changes
need only both MC ranks. Matrix checks use each independently readable G
or K, including when diagnostics or spectral tests fail. Overall acceptance
still requires the complete ordered contract and all original checks.

Use /nfs/work/researcher/ising_af_gk_v3_20261220_ops/runtime/bin/python with -B -E -s
for launcher and manifest.python. Pin pyvenv.cfg, the dedicated .pth,
runtime inventory, configuration and image in the external deployment
manifest. GK_JOB comes from the submission receipt and must equal Slurm
job ID, or array job ID followed by underscore and task ID for arrays.
The supervisor records allocation, interpreter digest and child wall time.
Reconcile these against submission and terminal scheduler records including
allocated CPU and memory. Keep both scheduler streams in a private 0700
attempt directory, seal them even on launch failure, disable shell tracing
and close every key writer after exactly 44 bytes. Keep routine worker
streams bounded. Use isolated synthetic fixtures outside production trees
for preflight. Run test_synthetic.py with the dedicated interpreter flags
in a disposable audit copy with both contract files. It uses diagonal
algebra stubs, exercises joint deletion replay and mock provenance with
disposable encrypted fixtures, and never calls a sampler.
No synthetic attempt is eligible as production evidence.

## Formal reference and external interface for v3

The sole formal ED is Zhou's registered FuzzifiED.jl 2.0.1 under Julia.
Apply CONTRACT.md revision 1. Require analytical independent source
review of the exact convention mapping, including energy origin, before
freeze. Auxiliary handwritten calculations cannot fill holes or replace
package-backed outputs. No reference implementation on MC or audit paths.

The deployment custodian must freeze a content-addressed ED bundle with
registered UUID and version, exact upstream commit and tree, reviewed
mapping, Julia executable, driver and dependencies, Project, Manifest,
artifacts, depot and load paths, BLAS and thread settings, Python sealer,
launcher, contract, platform and runtime identities. Actual pins are
external and pending. The flat source inventory and Python supervisor
alone cannot enforce the Julia environment. Independently verify the
offline project, artifact origins, invocation and exit using the sanitized
worker environment. Use explicit absolute paths and one Julia and BLAS
thread. Bind external materials to the ED manifest and bundle. Preflight
both runtimes and reconcile process, host, registration and scheduler
receipts, including private failure records. Verify actual use of the
frozen package for every formal section. A successful sealer is insufficient.

For private audit, require the custodian's authenticated attestation to
include frozen_ed_bundle_sha256 from the joint freeze and
registered_execution_sha256 from the independently registered invocation
record. Require its formal_ed object to contain the following
required evidence (supplementary evidence is retained separately).

* package equals FuzzifiED.jl and version equals 2.0.1.
* verified and mapping_reviewed are true only on independent verification.
* contract_sha256 equals the immutable shared contract SHA-256.
* manifest matches ed.manifest. inventory_sha256 is the SHA-256 of
  transport.encode(ed.files), the canonical JSON of the registered ED
  ciphertext filename-to-digest map.
* bundle_sha256 and execution_sha256 match the respective external pins.

All digests use lowercase hex. The invocation record must independently
bind that manifest, runtime bundle, host, command, package load, input
and final inventory. The audit checks consistency of these fields inside
the preverified custody boundary. It cannot authenticate external records
by itself. Never copy flags or expected pins from worker payloads.
Missing or inconsistent evidence blocks certification. Under verified
global custody retain all descriptive comparisons and provenance failures.

## V3 independent checks and interruption reporting

Ported from author source 40556eda9cdb2df68729614186b21e564fefb1f2
with N=2 dimensions and completed-stage recovery only. This source
lineage implies no N3 clearance. Use the H0 decomposition to form
G* and K* with exp(-beta E) and E exp(-beta E) independently of supplied
G. Keep the supplied cross-check K against H0 G. Apply every direct
comparison in CONTRACT.md, including Hermiticity before triangular
solves. Record named ed_checks, gates, numerical_gates, exceptions,
per-entry precision and discrepancy masks. Missing prerequisites leave
unattempted checks. A malformed or contradictory reference is ineligible.

Always attempt the central, 512 deletion and eight stream solves separately
per sector. Keep errors, reduced roots and missing ordinals. Complete
deletions supply descriptive joint covariance and SE, bias additionally
requires central support, and stream SE requires all streams. Unstable
descriptive values cannot restore eligibility. Report matrix SEs even
without ED targets, correlations on labeled axes and null entries for
zero variance. Name unavailable axes. Independent grids have zero
design covariance, with correlation undefined at zero variance.

Ignore any unfinished partial map. Preserve it inside the raw envelope.
Stop the completed prefix at the first absent stage. Process errors
before destination creation may leave only private diagnostics. Abrupt
termination can lose all memory-only snapshots. File sync does not
guarantee directory entry durability. Independently register survivors,
retain truncated artifacts without decoding, record every absent item
and never infer a completed stage or upgrade a failed attempt.
