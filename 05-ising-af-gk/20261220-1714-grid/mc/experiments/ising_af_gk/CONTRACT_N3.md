# Independent N3 Ising reference contract, revision 1

Three fermions, two flavors up (u) and down (d), n=3 orbitals.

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
 for this shell. No two-orbital swap shortcut,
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


## Continuous reference

Independently construct the full Hamiltonian with orbital Clebsch-Gordan
projectors and canonical fermion signs. Resolve L,M,X and check magnetic
partners and the pooled repeated spectrum against the unsplit space.
Construct the ordered orthonormal columns V above independently, checking
membership and completeness against sector projectors at M=0.
Return H0=V†HV. For beta in [0.02,0.04] use W_j=P_j exp(-beta H/2)V_j
with matching sector projector. Form G=W†W and K=W†HW including cross
blocks with absolute normalization. Check against V†exp(-beta H)V and
V†H exp(-beta H)V. No trace, discretization or supplied vectors.

## Wire and acceptance

Deliver separately Fernet-encrypted UTF-8 JSON objects with unique keys
and finite numbers. Successful label maps contain exactly L0+, L1+, L2+,
L0-, L1-, L2- with representative array widths 2,1,1,2,1,1 respectively.
All arrays ascending within label, retaining repetitions.

* spectra.box maps labels to full absolute energies (one M representative).
* matrices.box has exactly H0, projected, finite. H0 is a real 8 by 8
  nested row array. projected maps labels to H0 sector spectra. finite
  is an ordered array in the beta order above with exactly beta (number),
  G and K (same format as H0), metric (map of all sector G eigenvalues),
  roots (map of retained generalized energies) per entry.
* diagnostics.box has exactly dimension (20), multiplicities (magnetic
  counts 2,3,5,2,3,5 in the label order above, summing to dimension),
  residuals and failures (string array, empty for certification).
  Counts and dimension require JSON integer tokens excluding booleans.
  residuals contains exactly hermiticity, commutators, orthonormality,
  projection, completeness, eigenpairs, imaginary, exponential, spectral.
  Each is the maximum nonnegative absolute Frobenius residual over
  applicable checks, including projected and original generalized
  eigenpairs, symmetries and imaginary leakage before real conversion.
  For spectral use maximum absolute sorted difference. Require each
  <=1e-10. Compare projected and each finite set directly to supplied
  full energies within each label, also verify all against H0 targets.

Whiten each real symmetric metric retaining eigenvalues strictly above
max(1e-12,1e-9 largest). Require full rank and all counts. Adjacent energy
gaps <=1e-10 form unresolved groups and prevent certification. Match only
sorted ordinals within label. Rank loss or count mismatch leaves the
sector unmatched. Keep every computable value, extra or missing count,
failed check and partial array even if ineligible. Preserve supplemental
checks separately. Never exchange eigenvectors.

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
