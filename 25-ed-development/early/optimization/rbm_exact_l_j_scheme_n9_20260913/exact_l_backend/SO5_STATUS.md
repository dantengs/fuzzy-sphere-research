# Reduced SO(5) Casimir status

`so5_casimir.py` implements the shortest N=4 scientific path for the DQCP
internal Casimir.  It directly transcribes FuzzifiED 1.3.0
`GetC2Terms(nm, 4, :Sp)` on the q00, M=0 global-Fock basis, projects through
the 26-column exact-L=0 highest-weight isometry, and then through each compact
`C x D8` isometry supplied by `compact_cd8.py`.

## Fixed conventions

- Global modes are zero-based and orbital-major:
  `mode = 4 * orbital + flavour`.
- The symplectic partner is `bar(f) = f + 2 mod 4`, with signs
  `s = (+1,+1,-1,-1)`.
- The code evaluates the authoritative product of two bilinears in written
  order.  The rightmost fermion operator acts first, so contractions and
  fermionic signs agree with FuzzifiED `Terms` multiplication followed by
  `SimplifyTerms`.
- There is no extra constant, one-body shift, or rescaling.  The normalization
  is `C2(4)=5/4`, `C2(5)=2`, `C2(10)=3`, and `C2(14)=5`.
- The real target Hamiltonian requested here is
  `H = Hden - 0.915 * Hpair` (`U0=1`, package component coefficient
  `V0=-0.915`).

## Scope

The public adapter `reduce_so5(casimir, components, isometry)` accepts any
same-basis Casimir/component matrices and an optional orthonormal isometry.
It is therefore usable with future four-tower component matrices once that
backend supplies its reduced Casimir or a certified change of basis.

The returned objects contain clustered Casimir eigenvalues, orthonormal
eigenspace isometries, and basis projectors.  Energies are obtained by
diagonalizing the Hamiltonian separately inside those invariant projectors,
which remains well-defined at energy degeneracies.

This layer does **not** resolve repeated copies carrying the same SO(5)
Casimir, does not certify a unique irrep when distinct Dynkin labels share a
Casimir, and does not construct rectangular source-to-target observables.

## N=4 numerical result

The exact-L=0 Casimir decomposition is

| `C2` | reduced multiplicity |
|---:|---:|
| 0 | 4 |
| 2 | 3 |
| 3 | 2 |
| 5 | 6 |
| 6 | 3 |
| 8 | 3 |
| 9 | 2 |
| 14 | 3 |

The multiplicities sum to 26.  In the nine-dimensional `C+, W+++` target the
decomposition is `0^3 + 5^3 + 8^1 + 14^2`.  These are Casimir eigenspace
multiplicities in this zero-weight/discrete row, not full SO(5) irrep
dimensions or repeated-copy labels.

For the target `H = Hden - 0.915 Hpair`, the energy-ordered `(E,C2)` levels
are

```text
(4.480491492452, 0)
(8.065163648897, 5)
(11.712451553489, 0)
(13.616422577151, 5)
(14.000000000000, 14)
(14.000000000000, 14)
(15.280913773953, 5)
(16.278500000000, 8)
(21.364556954059, 0)
```

Measured exact-L=0 absolute/relative Frobenius commutator errors are
`3.05e-13 / 1.01e-16` for `Hden` and `1.14e-13 / 1.47e-16` for `Hpair`.
In the target block they are `3.38e-13 / 2.87e-16` and
`1.44e-13 / 4.20e-16`, respectively.

## Reproduce

From this directory run:

```powershell
python -m unittest test_so5_casimir.py
python so5_casimir.py
```

The test suite checks Hermiticity, exact-L and compact dimension sums,
theoretical Sp(4) Casimir labels, Casimir projector resolution, and absolute
and relative commutators with both `Hden` and `Hpair` at approximately the
`1e-11` gate.  Running the module prints the nine real `C+, W+++` energies at
`V0=-0.915`, each paired with its `C2` value.
