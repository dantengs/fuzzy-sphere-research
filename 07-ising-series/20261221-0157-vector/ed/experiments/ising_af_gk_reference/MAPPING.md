# N=2 formal mapping requirements

Source-only derivation from the N=2 baseline at
392708389f66d4f1803faee8b9750f1491b70ed2, experiments/ising_af_gk/CONTRACT.md,
SHA-256 f3170a2d5ff0aeec819df86b865817c2c8a5d35839f458f0e801d815ba818d99.
The v3 contract changes provenance, audit and failure handling while
retaining this Hamiltonian and ordered boundary. No spectrum is used for calibration.

## Representation and operator identity

N=2 means two orbital weights m=i-1/2, two flavors and four modes.
Ne=N=2. The intended counts are nm=2 orbital positions, nf=2 flavors,
no=4 total modes, as verified below.
Canonical zero-based mode 2i+f has f=0 up, f=1 down. The reference
occupation state is a product of creators in increasing mode order on
the invariant vacuum. Reordering to a package determinant contributes
the sign of that permutation for each configuration. A deletion or
insertion contributes (-1) to the power of the occupied count below
its mode. Resolve this phase analytically even if the package reverses
the bit layout. Use a full fixed-number occupation basis including all M.

For ordered up/down orbital pairs let I preserve the orbital indices and
S interchange them while retaining flavor slots. Clebsch-Gordan symmetry
gives P(J=1)=(I+S)/2 and P(J=0)=(I-S)/2. Relative pair momentum 2s-J
is respectively 0 and 1. Use U=9.5 P(J=1)+2 P(J=0). The coefficient of
the canonical normal ordered word

    c†(a,u) c†(b,d) c(j,d) c(i,u)

is U_abij once per ordered unlike pair. Rightmost annihilator acts first.
Reversing either pair alone changes sign. There is no half factor,
same-flavor term, chemical potential or trace subtraction. A direct
package operator-word construction avoids uncertainty in a built-in
pseudopotential convention. If using bilinear products apply
c†_a c_i c†_b c_j = delta_ib c†_a c_j + c†_a c†_b c_j c_i
with full mode indices. The unlike-flavor contraction vanishes. Do
not import density offsets or fit constants. Preserve absolute energies.
Use -3.16 times both flavor-flip matrix units on each orbital, equivalent
to -3.16 sigma_x or -6.32 S_x for S_x=sigma_x/2.

M=sum_if (i-1/2)n_if. L+ is the sum of c†(1,f)c(0,f) with coefficient
one. L-=L+ dagger and L²=L-L+ + M(M+1). X is the vacuum-preserving
second quantization of flavor swap. In a package word representation
one can multiply the two local factors
1-n_u-n_d+c†_u c_d+c†_d c_u. Each factor fixes empty occupancy, swaps
singles and negates double occupancy. This is neither particle-hole
conjugation nor an uncorrected pi spin rotation.

## Ordered boundary and coverage

Build each D(s,t) directly from the four one-per-orbital configurations
with coefficients s^f t^g / 2 for flavor bits f,g in ascending orbital
order, then apply the verified basis phase. Columns are D(+,+), D(-,-),
the normalized sum and then difference of D(+,-),D(-,+). The first two
span L0+, the sum spans L0- and the difference spans L1-. Orbital
antisymmetry pairs with a symmetric flavor triplet, orbital symmetry
with an antisymmetric flavor singlet. L1+ is empty. Resolve M=-1,0,1
with projector polynomials M(M±1)/2 and 1-M², L=1 via L²/2 and L=0
via its complement, X via (1±X)/2. Test forbidden blocks too.
Magnetic counts L0+,L0-,L1+,L1- are 2,1,0,3. Compare all partners
and the pooled repeated spectrum with an unsplit solve. Emit all M=0
representatives only, retaining ordinal multiplicity. Use the contract
half-time projector, full-time cross-check and absolute G,K with all
cross blocks. Do not import any trial vectors.

## Screened source mapping

Reviewed the allowlisted extracts for registered FuzzifiED 2.0.1,
commit 877d1403f97a7044645af48df5caa8cd0e211a8a, tree
c2b1d1622d0b8d9d652a19cf19b341de4e673385. Screened manifest SHA-256
09cf1d9e6bd63e47f91d14060e6a136392b6d8f3fbec4757ff4957601e6ff85c.
The implementation uses the package itself, never the extracts.

* src/models/qndiag.jl and src/core/confs.jl define GetNeQNDiag(no)
  and Confs(no,[Ne],[GetNeQNDiag(no)]). An occupied one-based site o
  sets bit o-1. src/core/basis.jl Basis(cfs) preserves that enumeration
  with unit weights. No ordering of the configuration list is assumed.
* src/models/opterms.jl uses no=nm*nf, o=2i+f+1 in our zero-based
  indices and raises by nf. Its field and ladder terms and src/core/term.jl
  establish the written word order and codes 1 creator, 0 annihilator.
  formal.jl uses Term directly for every field and interaction word.
  The I,S decomposition above bypasses any density normalization. No
  SimplifyTerms, implicit conjugate duplication or constant subtraction.
* src/core/operator.jl Operator(bs,bs,terms; red_q=0,sym_q=0) retains
  the full action without triangular or symmetry assumptions.
  src/core/opmat.jl OpMat with ComplexF64 and Matrix return final rows
  and initial columns via the package native library. Check imaginary
  leakage before real conversion. Ladder and local X factors are built
  from these same package matrices. Native artifact identity and behavior
  require independent review and infrastructure verification.
* To remove any basis-phase assumption choose the package configuration
  with mask 3 as seed. On the two-particle subspace the package matrix
  of c†_a c†_b c_2 c_1 for a<b maps that seed to the ascending determinant
  up to one phase common to all columns. The overlap check uses bit
  masks. A common seed phase cancels in H0, G and K. This construction
  fixes relative signs without input states or fitting.
* LinearAlgebra.eigen on Symmetric real matrices after explicit checks
  yields every projector, block, pooled comparison target, projected
  and whitened eigenpair. Julia diagonal exponentials form half and full
  propagators. No low-root cutoff. Compare ordinal roots within labels,
  retaining ties for audit. The independent audit applies the contract
  tie veto and independent H0 identities. No physical run is claimed.
