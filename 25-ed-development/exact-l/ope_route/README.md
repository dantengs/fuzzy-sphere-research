# Zhou N=10 density OPE route

## Frozen inputs and output identity

The input Git commit is `541543104f00677adcaebbd1adfd61806df92130`
(`Zhou_v0.0.3-freeze`). Cluster input is the read-only directory
`/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923`. The 18 complete blocks contain
610 eigenvectors at N=10, g=0.9437. `ope_density_probe.jl` checks each eigensystem
payload and index SHA-256, exact run metadata, energies, dimensions, H/C₂
residuals and state norms before acting on any vector. It never writes under
the frozen input. The output root is `/nfs/work/researcher/ZhouOPE_v003_20260924`.

The old September 4–5 four-flavor K-projected OPE calculation is a comparison
source, not part of the frozen Git tree. The current density implementation
uses the pinned `FuzzifiED` package and the frozen two-segment CompSpace basis.

## Operator and coverage

The measured operator is the zero SO(4)-weight component of the SO(5) vector:
the **local spherical density** `n_A - n_B` where each segment's density is
`GetDensityObs(N,2,I₂)`. It is converted to `AngModes` without changing its
components. `GetDensityMod`, used in the Hamiltonian/Casimir construction, has
a different rank-dependent normalization and is not the OPE insertion.

For the N=10 production atlas, `ObsNormRadSq=N=10`, matching the old K/OPE
run. Every density component scales as `1/R²`; a ratio to the vacuum-to-φ
matrix element is therefore independent of `R²`. The anchor has absolute
value about `0.26132676975245` at `R²=10` (and 10 times that at `R²=1`).

The density is a scalar under each segment's SU(2), so it preserves `(sA,sB)`.
The saved blocks have `0≤sA≤sB≤2` and `L=0,1,2`. The angular rank can only
range from 0 through 4 and an edge requires `|Li-Lf|≤rank≤Li+Lf`. These rules
produce 84 unique source-to-target block/rank edges and 95,654 matrix elements
across the saved low-energy states. Reverse edges are related by Hermiticity.
Every edge is a separate atomic CSV; one Slurm task handles one `(sA,sB)` pair,
reuses its segment operator for every L edge of a given rank, and skips already
completed CSVs on restart. Pair completion requires 14 edges and a SHA-256
manifest. The deterministic merger verifies every edge, its expected row count,
the six pair manifests and the three old paper channels before publishing.

The tables call generic entries **finite-size reduced matrix elements**. They
are not, by themselves, CFT OPE coefficients: excited-state primary status,
operator normalization, SO(5) Clebsch factors and possible degenerate mixing
must also be established. For `sA≠sB`, the saved representative excludes the
segment-exchanged partner, so those entries are unprojected basis components.

## Paper channels contained in the 18 blocks

| Channel | Saved states | Factor multiplying `abs(M / M₀φ)` |
| --- | --- | ---: |
| φφS | `S: (sA,sB,L,C₂)=(0,0,0,0)` to `φ₀₀: (0,0,0,2)` | 1 |
| φφT, internal SO(5) 14 tensor | `T₅₅: (0,0,0,5)` to `φ₀₀` | √5/2 |
| φφ spacetime stress tensor | `φ₀₀` to `T_{μν}: (0,0,2,0)` | √(15/8) |

Here `M₀φ` is the vacuum-to-φ₀₀ density matrix element. The SO(5) tensor
factor follows because the unit-normalized diagonal symmetric traceless
`T₅₅` has a `φ₅φ₅` component of `2/√5`; its inverse is `√5/2`. For the stress
edge, the SO3lver reduced matrix element from `L=0` to `L=2` equals the
physical `m=0` component since `CG(0,0;2,0|2,0)=1`.

At N=4 and N=6, matching the *same* old four-flavor states and `g=0.9437`
reproduces both φφS and φφstress within `2e-14`. The tensor factor reproduces
the old φφT value at N=4, N=6 and N=10 within numerical precision. At N=10,
the three paper-normalized finite-size estimates also match the prior
K-projected result. The old low-N eigensolver output order is not always energy
sorted; N=4's legacy singlet selection is therefore identified by energy and
quantum numbers, not by "second singlet" in the new basis.

The old φφJ measurement needs the `(sA,sB)=(1/2,1/2)` weight-(1,1) φ and
current states, which were absent from the original 18 integer-spin blocks.
The subsequent `half_sector_n10.jl` extension computed precisely the two
missing `L=0,1` blocks with atomic eigenvector checkpoints and used the same
Γ² density at ranks 0 and 1. It yields the fourth paper-normalized finite-size
channel, `fφφJ=0.7575851749502432`, matching the old projected value within
`6.2e-14`. See `HALF_SECTOR_REPORT_20260924.md` for physical gates and hashes.

`OPERATOR_SCOPE.md` audits the separate pairing, K-generator, Hamiltonian and
optional gradient definitions and explains why they do not add a calibrated
CFT OPE channel to this 18-block result.
