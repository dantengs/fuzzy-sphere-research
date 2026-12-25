# Independent input contract, Ising AF GK v2

This standalone contract is the only scientific exchange between authors.
Use independent clean authors, immutable snapshots, private attempt paths,
distinct keys and separate custody under shared Unix account researcher. Isolation
is procedural. A common UID cannot enforce separation. No MC imports, files,
results, historical inputs or supplied vectors. Independently construct and
diagonalize only after independent source review, joint freeze and successful
nonphysical preflight on the allocated epyc9755 node. Reserve that same node
for locked replay and private audit. Use fresh v2 IDs, paths and keys.

Two flux-shell orbitals i=0,1 with angular momentum 1/2 and m=i-1/2,
two flavors up/down per orbital in that order, fermions, two particles.
H = -3.16 sum_i (c^dag_iu c_id + h.c.) +
sum_abij U_abij c^dag_au c^dag_bd c_jd c_iu.
On the ordered up/down orbital tensor product U is 9.5 times the projector
on total orbital L=1 plus 2 times the projector on L=0. No extra factors,
same-flavor interactions, shifts or rescalings. X interchanges flavors with
vacuum invariant and includes fermionic permutation signs.

Resolve M=0 by total orbital L and X eigenvalue. In ascending orbital
creator order use X spinors +/- = (up +/- down)/sqrt(2). Denote the
determinant with spinors s,t by D(s,t). The ordered orthonormal columns V are
D(+,+), D(-,-), [D(+,-)+D(-,+)]/sqrt(2), [D(+,-)-D(-,+)]/sqrt(2).
These are the deterministic subspaces L0+ (indices 0,1), L0- (2), L1- (3).
Check membership, orthogonality and completeness against independent sector
projectors. L1+ is empty. Count magnetic partners separately.

For beta in [0.02,0.04] use exact continuous projection, no trace or time
discretization. W_j=P_j exp(-beta H/2) V_j with the matching sector projector.
Return G=W^dag W and K=W^dag H W, absolute normalization, including cross
blocks. Check against V^dag exp(-beta H) V and V^dag H exp(-beta H) V.
Also form deterministic projected H0=V^dag H V. Compare its sector roots
and the finite-beta pencil roots to independent full sector spectra.
No sampled inputs or ED vectors cross the boundary.

Deliver three separately encrypted UTF-8 JSON objects, finite numbers only.
* spectra.box maps labels L0+, L0-, L1- to ascending absolute full sector
  energies with repetitions (one M representative). Only these three labels occur in every
  successful spectra, projected, metric and roots map. Their array lengths
  are respectively 2, 1, 1 in the listed label order. Omit L1+ entirely
  in these maps. Preserve unexpected sectors and incomplete arrays as
  failure evidence. They cannot certify.
* matrices.box has keys H0, projected, finite. H0 is a real 4 by 4 nested
  row array. projected is the same mapping format for H0 spectra. finite
  is an ordered array of objects with keys beta (number), G and K (same
  format as H0), metric (label to ascending array of all G eigenvalues),
  roots (label to ascending retained pencil energy array).
* diagnostics.box has keys dimension (integer full two-particle dimension),
  multiplicities (label to total state count including magnetic partners),
  residuals (object with numeric maxima over all applicable checks named
  hermiticity, commutators, orthonormality, projection, completeness,
  eigenpairs, imaginary, exponential, spectral), failures (string array).
  Use absolute Frobenius norms, maximum absolute sorted difference for
  spectral, tolerance 1e-10 each. Include H and symmetries, both projected
  and generalized residuals, imaginary parts before real conversion.
  Require exactly dimension 6 and multiplicities
  {"L0+":2,"L0-":1,"L1+":0,"L1-":3}. These four labels are exhaustive.
  Require explicit zero for the empty sector. Counts and dimension must be
  nonnegative JSON integers (no booleans or floating tokens), with sum of
  counts equal to dimension. Each count is (2L+1) times representative
  count. Unknown, missing or duplicate keys invalidate certification.
  Preserve any additional diagnostics separately.

Whiten each real symmetric sector metric on eigenvalues strictly above
max(1e-12,1e-9 largest). Solve the restricted symmetric pencil. Require
full rank at both times. Match sorted ordinal within label only, counting
ties repeatedly (adjacent gaps <=1e-10 treated as unresolved groups).
Rank loss or count mismatch leaves the entire sector unmatched. Keep all
computable values and record missing/extra counts and failures. No vector
matching. ED checks deterministic agreement internally. Independent audit
rechecks and compares MC matrices at each step to the same beta, MC roots
to both finite and full targets. ED never reads MC.

Linux Python 3.9.25, NumPy 2.0.2, SciPy 1.13.1, cryptography 36.0.1. Invoke the ED author's entry
script as python -B -E -s SCRIPT authorized-ed NEW_ABSOLUTE_ATTEMPT_DIR with
inherited fd 3 containing exactly one role-specific Fernet.generate_key()
value (44 ASCII bytes, no newline, then EOF). Read and close fd, encrypt
each complete JSON byte string via cryptography.fernet.Fernet(key).encrypt,
write token bytes exclusively in new private directory. Never persist key
there. Suppress stdout/stderr except one public JSON line {"process":"sealed"}
on successful sealing or {"process":"failed"} on execution failure, exit
0 or 1 respectively. Scientific check failures belong inside sealed payloads.
Retain exceptions encrypted as failure.box when possible. Preserve failed
attempts. Lock artifact hashes, source, environment and attempt manifest
independently. Only the custodian decrypts after both locks and review.

For failure.box use eligible=false, failed (stage name), unattempted
(ordered suffix after failure), sealed (successful section names without
suffix in writing order), completed (map of completed science stages only,
spectra through diagnostics inclusive before failure). Retain exception privately.
Stage order is

    key_read crypto_import key_init destination reference_import spectra
    unsplit H0 projected finite_0_matrices finite_0 finite_1_matrices
    finite_1 diagnostics assemble seal_spectra seal_matrices seal_diagnostics

The spectra stage wraps spectra, dimension and multiplicities. Keep unsplit
and any checks separate. H0, projected and diagnostics use their normal
values. finite_i_matrices contains beta,G,K and finite_i adds metric,roots
with identical shared fields, indexed in ascending beta order. Failure
evidence is descriptive only. Never retry or replace a failed attempt.
