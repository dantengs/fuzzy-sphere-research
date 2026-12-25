# Four-flavour exact-total-L oracle

This directory contains independently checkable acceptance oracles toward a
four-flavour DQCP J-scheme implementation.  It remains **not a production
backend**.

The doubled-argument Wigner/CG convention and the numerical highest-weight
strategy follow the MIT-licensed `FuzzySphereLDiag.jl/src/JScheme.jl`; the
four-flavour Fock-space, q00 census, pair-channel, and validation code here are
specific to this DQCP preflight.

The files provide three paths:

1. For small Hilbert spaces it enumerates the four-flavour Slater basis,
   constructs exact-total-`L` highest-weight states as `ker(L_+)`, and projects
   normalized scalar pair interactions into that basis.  The normalized pair
   convention is

   ```text
   A†_(ab;JM) = [1/sqrt(1+delta_ab)]
                sum_(m1,m2) CG(j m1,j m2 | J M) c†_(a,m1)c†_(b,m2).
   ```

   Both positive projectors `sum_M A†A` and cross-pair transfers
   `sum_M A†_(ab) A_(cd)` are available.  These matrices are explicit oracles
   for future reduced-matrix-element/CFP code.

2. Without materializing a basis it counts the DQCP half-filled q00 sector,
   `n0=n2`, `n1=n3`, and obtains exact-`L` multiplicities from the SU(2)
   identity `d_L = D(M=L)-D(M=L+1)`.  At `N=9` its `M=0` result is checked
   against the existing exact census value 29,549,824.  Two independent
   counters must agree: a fixed-flavour polynomial convolution and a per-mode
   dynamic program tracking particle number, both Cartan charges, and `M`.

3. `discrete_exact_l_census.py` combines the authoritative signed-Fock traces
   with `C=P*Ry` and D8 characters at fixed `L`.  At N=9 it obtains
   `q00_P+_W+++_Ry+,L=0 = 14,238` and reconstructs all 20 registered q00
   m-scheme dimensions.  `dqcp_n4_oracle.py` separately builds the N=4,
   Ne=8 full DQCP `Hden` and `Hpair` components in FuzzifiED's orbital-major
   mode order, including flavour-occupancy-changing pair-transfer edges, and
   projects both into the 26-dimensional q00 L=0 highest-weight space.

The stored `fuzzified_n4_terms.tsv` contains 440 normal-ordered Terms exported
directly from FuzzifiED 1.3.0 by `export_fuzzified_n4_terms.jl`.  A literal
Python transcription independently regenerates the term keys and coefficients
before any matrix comparison.  It agrees term-by-term at maximum error
`1.78e-15` for Hden and `8.88e-16` for Hpair.

Run the tests and the N=9 preflight from this directory:

```powershell
python -B -m unittest -v
python exact_l_oracle.py --nm 9 --output preflight_n9.json
python -B discrete_exact_l_census.py --nm 9 --output discrete_exact_l_census_n9.json
python -B dqcp_n4_oracle.py --output dqcp_n4_oracle.json
```

The tests independently check small-N dimensions, pair normalization, Pauli
forbidden channels, fermion signs, highest-weight orthonormality, Hermiticity,
particle number, the scalar commutator with `L_+`, and agreement between the
highest-weight projected spectrum and a separate `L^2` eigenspace projection.

## Interpretation boundary

`preflight_n9.json` is an additive-charge census.  Its raw ratios must not be
mixed with a production discrete block.  The like-for-like discrete result is
instead in `discrete_exact_l_census_n9.json`: 942,277 to 14,238 for the N=9
vacuum `L=0` block, a 66.18x vector-dimension ratio.  This remains a dimension
ratio, not a timing or backend claim.

The N=4 global-Fock acceptance oracle now reproduces the authoritative
FuzzifiED Terms and pair-channel identities componentwise.  `backend_ready`
nevertheless remains false until a four-flavour CFP/reduced-tensor matvec and
compact internal-symmetry basis reproduce these oracles at N=4 and the
required N=6/N=8 regression gates, including SO(5) multiplicity/copy labels
and rectangular inter-sector operator orientation.
