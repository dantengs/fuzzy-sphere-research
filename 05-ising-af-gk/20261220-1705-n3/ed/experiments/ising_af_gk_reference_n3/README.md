# Independent N3 ED worker

Source preparation only. The sole external mathematical input is the exact
Git blob at commit 7eef6bd95e38cc303be275ee580626f7cc21a065,
experiments/ising_af_gk/CONTRACT_N3.md. Its local copy has SHA-256
a8f0799fbd39c81659a2264d6815a16e54c1811c8d173f6370d375d562d1c305.
The worker verifies that copy at reference import. The source base is
aab9fc9d17fa743fa10d328251aacb8aa9907bd3. Only ED transport, generic
checks, propagation and solve machinery were adapted from the ED base.
This directory is self-contained. Verify SHA256SUMS against the locked
Git tree and Linux snapshot before use. Lock the source pin externally.

## Independent derivation

Use sorted triples of mode indices 2i+f with up first. Removing entry k
(zero based) contributes (-1)^k. On the ordered pair tensor product use
the spin-one lowering matrix on either leg. Start J=2 at |22> and J=1
at (|21>-|12>)/sqrt(2). Both are highest weights. Normalize each lowering
by sqrt((J+M)(J-M+1)). The symmetric chain has binomial square-root
coefficients from distributing the lowerings between legs. Starting one
step lower and subtracting the two distributions introduces the factor
i-j at fixed sum. The two chains are orthogonal by exchange and span
five plus three directions. Their orthogonal complement has zero weight.
The implementation checks these projectors weighted by the stipulated
couplings against the fixed-sum formula. With D_ij=c_jd c_iu the interaction
is D^T U D, summed over the remaining single-particle index. Transposition
restores the creation order. Every unlike pair is counted once. X is a
simultaneous permutation with inversion sign, distinct from the one-body
flip sum in the field term.

Three indices summing to three can only be 012 under Pauli exclusion.
The spinor expansion therefore needs no sorting of the boundary creators.
In each parity p the product A and three B states have sign product p.
Equal neighbors block a hop. Opposite neighbors produce opposite double
occupation amplitudes after interchange. Each allowed edge therefore adds
twice the outer product of its endpoint difference to L_- L_+ on B.
The uniform, end-difference and second-difference vectors give L=0,1,2
in that order with phases fixed by the contract. A contributes another
scalar. Columns are grouped by + then -, with A first in each group.
Each parity accounts for 2 + 3 + 5 magnetic states. Together they exhaust
C(6,3). The largest possible M is two by exclusion.

## Checks and eligibility

Polynomial interpolation resolves M, L squared and X independently of
the boundary basis. Test every combination including forbidden magnetic
blocks, the full resolution, ladder commutators, projector ranges, partner
spectra and the pooled repeated spectrum against an unsplit solve.
The M=0 projectors must equal the corresponding column-span projectors.
All operators are real, so transpose implements the adjoint. Check
imaginary leakage before taking real parts. H0 and both times retain
all cross blocks. Half-time propagation uses sector eigenpairs and the
full-time identity uses the independent unsplit decomposition.

Apply the contract metric cutoff strictly. Check the whitened and original
equations. Compare sorted roots to both H0 and full targets. Unresolved
adjacent energies within a representative label invalidate certification.
Magnetic repetitions in the pooled check and equal metric eigenvalues
are exempt from the energy-gap rule. Structural checks append failures
without replacing measured counts or arrays. A sealed process can still
be scientifically ineligible. Require empty failures and independent
audit of strict wire keys including duplicate rejection, all residuals,
counts, ranks, gaps and comparisons. No vectors cross the boundary.

## Custody and prospective execution

Require small-v2 acceptance, independent N3 review, fresh role identities,
joint freeze, explicit execution authorization and a fresh nonphysical
preflight on allocated epyc9755 infrastructure. The supplied interpreter
path /nfs/work/researcher/ising_af_gk_v2_20261220_ops/runtime/bin/python is for
v2. Pin and verify the N3 interpreter separately before use. No changes
to any v2 installation or attempt. Under shared account researcher isolation
is procedural. Use distinct immutable snapshots, private attempt parents,
separate keys and custody. Never read MC input or output.

The supervisor invokes the pinned Linux Python with
`-B -E -s /absolute/path/sealed.py authorized-ed NEW_ABSOLUTE_ATTEMPT_DIR`.
Provide a fresh ED Fernet key on fd 3 (44 bytes then EOF), clean imports,
a private monitored stderr pipe distinct from stdout and protected startup
capture. Only the process JSON line is public. Exit 0 signals sealed,
exit 1 failed. Retain all failed attempts and partial files without retry.
The supervisor keeps sanitized exception categories and traceback positions
private even if no key or destination is available. Where possible the
worker encrypts failure.box with the ordered stage envelope, checks,
exception and separate partial snapshots of the unfinished stage.
Completed stages exclude unfinished arrays. An abrupt process loss may
prevent recovery of in-memory state. Lock all artifacts, environment and
attempt manifest independently. Custodian decryption requires both locks
and review.

Run `python -B -E -s -m unittest test_sealed test_sector_contract` here
for synthetic interface and error tests only. These tests do not exercise
physical code, actual encryption or cluster wiring.

## Failure evidence for this producer

This describes the existing partial field in failure.box. The common
contract and normal boxes are unchanged. Every failure is ineligible,
including failure after all scientific stages. Never resume, replace,
merge attempts or promote recovered data to a successful result.

Authenticate with the unique ED attempt key and verify the independent
lock binding attempt path, source pin, contract digest, environment,
supervisor status and artifact hashes. These identities are external to
the arrays. Without that binding, quarantine the evidence. Reject duplicate
JSON keys, nonfinite numbers, booleans used as numbers and invalid shapes.
Require eligible=false, a known failed stage, its exact unattempted suffix,
the completed science prefix strictly before failed, and sealed equal to
the successful write prefix in contract order. Check shared fields against
completed sections and authenticated normal boxes where present. A file
may exist without a successful seal. Preserve discrepancies privately.

The partial object is empty or contains only the failed stage. Its value
is the last successfully serialized snapshot for that stage. No partial
stage may also be completed. Use label order L0+, L1+, L2+, L0-, L1-, L2-
with representative widths 2,1,1,2,1,1. Prefixes below refer to sets of
keys in that order, independent of JSON member order.

* spectra contains exactly blocks and multiplicities. Visit each label
  in order and within it M=0,-1,1,-2,2 in order. Keys such as L0+/M0
  and L1-/M-1 form a nonempty prefix of these 30 blocks. Values are
  ascending absolute energy arrays. Expect the label width for |M|<=L
  and an empty array otherwise. Multiplicities are nonnegative integers
  for exactly the visited labels, each the sum of its visited array
  lengths. The last count can be incomplete. Only /M0 supplies a full
  representative target. Never substitute a magnetic partner or infer
  an absent block from a count.
* projected maps a nonempty label prefix to sorted H0 sector energies.
  Its source is completed.H0 in this attempt. Validate the completed
  full spectrum and H0 before comparing corresponding labels.
* finite_0 and finite_1 correspond respectively to beta 0.02 and 0.04.
  Each contains exactly metric and roots maps. Require the matching
  completed finite_i_matrices with exactly beta,G,K at that time and
  both real 8 by 8 matrices. No beta is inferred from a different time.
  Metric labels form a nonempty prefix. Root labels cover the same
  prefix or omit only its final label. Each metric array contains all
  sorted eigenvalues. Each present roots array contains sorted retained
  energies. Absence means no snapshot of roots for that label. An empty
  array records zero retained roots. Neither permits an energy match.

For descriptive use, validate each available label independently under
the contract. Record missing and extra counts, rank loss, unresolved
groups and failed checks. Keep defective arrays as evidence. Compare
only matching complete labels by sorted ordinal with the corresponding
target and time, requiring full rank for finite roots. Never pad or
borrow values. Snapshot checks may precede the comparisons for the
latest label. Missing checks convey no assurance.

## Durability boundary

Completed and partial snapshots are volatile Python objects. At most one
unfinished cumulative snapshot and the nine science sections are held
for exception reporting. There are no restart files. A caught exception
triggers best-effort encrypted failure storage. Hard termination can
lose every unsealed section, including the latest in-memory snapshot.
There is no recovery guarantee for a write in progress.

After exclusive attempt creation the worker syncs the parent directory.
Every exclusive box write, including failure.box, flushes and fsyncs
the file, closes it and fsyncs the attempt directory before returning.
Only then can a normal seal advance. A sync error fails the attempt.
Parent sync failure leaves the new path available for best-effort error
storage but its directory entry remains uncertain. A secondary failure
is reported to the private supervisor. Retain all files as found.

These are requested Linux filesystem barriers. Actual persistence depends
on the mount and storage service. Verify directory fsync support on the
allocated filesystem in preflight. Local synthetic tests mock system
calls and do not establish crash recovery or remote durability.
