# Independent input contract, Ising AF GK v1

Send only this specification and isolation instructions to the clean ED author.
Use a separate immutable tree, account and output key. No MC imports, files,
results, supplied vectors or communications. Independently construct and diagonalize
the exact many-body Hamiltonian on the compute node after review and authorization.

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
  energies with repetitions (one M representative). Include unexpected
  nonempty labels as L followed by decimal orbital momentum and parity.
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

Linux Python 3.9.25, cryptography 36.0.1. Invoke the ED author's entry
script as python -B SCRIPT authorized-ed NEW_ABSOLUTE_ATTEMPT_DIR with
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
