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
