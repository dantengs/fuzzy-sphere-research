# O(5) ED cross-size initial vector

`o5_cross_n_seed.jl` constructs a deterministic `GetEigensystem` initial
vector for the `N_orb -> N_orb + 2` ED route.  It is independent of
`o5_vector_scan.jl` so that checkpoint/parallel scheduling changes do not
alter the embedding convention.

## Construction

At filling `ne = N_orb`, increasing `N_orb` by two adds exactly two fermions.
The old magnetic orbitals are the central subset of the new sphere, with the
same physical `m`.  Because FuzzifiED orders the six flavours inside each
orbital, the exact configuration embedding is an Int64 shift by six bits.

After embedding the low-N state, the code applies

```text
sum_m (-1)^(j-m) cdagger[m,a] cdagger[-m,b]
```

with an internal symmetric invariant metric.  In the SO(5) Cartan weight
basis its vector entries are `(1,2)`, `(2,1)`, `(3,4)`, `(4,3)`, and `(5,5)`;
the `(6,6)` entry is the O(5)-singlet-flavour channel.  Their relative norms
are inferred from the low-N vector/singlet occupations.  Since this is a
two-particle insertion, the default pair propensities are the squared
single-particle fractions and are then normalized.  Both relative signs
can be generated and cheaply ranked by a high-N Rayleigh quotient before the
eigensolver starts.  A singlet-only candidate is also useful and was the best
small-size benchmark.

For even source `N_orb` (in particular 4->6, 6->8, and 8->10), this operator
preserves:

- particle number with `Delta Ne = 2`;
- `Lz2 = 0` of the pair, hence the source `Lz2`;
- both SO(5) Cartan charges;
- vector-flavour parity;
- `Ry(pi)`.

The current implementation rejects odd source `N_orb`.  With integer target
angular momentum a `J=0` two-fermion orbital state has the opposite exchange
symmetry, so reusing the same symmetric internal invariant would incorrectly
produce a zero/cancelled seed.

## API

```julia
include("o5_cross_n_seed.jl")
using .O5CrossNSeed

seed, diagnostics = embed_state_n_to_nplus2(
    low_basis,
    low_ground_state,
    high_basis;
    nf=6,
    relative_sign=-1,
    output_type=Float64,
    target_secd=[high_ne, 0, q1, q2, parity],
    target_qnd=high_workspace.qnd,
)

energies, states = GetEigensystem(high_hmat, nstates; initvec=seed, ...)
```

The embedding uses the exact public `Confs.conf`, `Basis.cfgr`,
`Basis.cffac`, and `GetConfId` representations.  Every generated configuration
can be checked against the target diagonal QNs before projection.  The output
type defaults to `FuzzifiED.ElementType`; a genuinely complex seed cannot be
silently converted to a real vector.

## Exact N=4 -> 6 validation

At `(U1,h1)=(0.197,-0.0985)` in the `(q1,q2,parity,Ry)=(0,0,0,+1)` sector:

| trial vector | overlap with exact N=6 ground state | Rayleigh energy |
|---|---:|---:|
| occupation-guided, relative `+` | 0.841805598 | 0.316519075924 |
| occupation-guided, relative `-` | 0.862656484 | **0.290070529154** |
| singlet-pair only | **0.865669692** | 0.295945350347 |
| deterministic random vector | 0.0370966323 | 0.800021230530 |

The exact target ground energy is `0.244164376119`; basis dimensions are
`78 -> 4450`.  All 4->6 generated configurations passed the target
`Ne/Lz2/Cartan/parity` checks, and the norm ratio in the opposite `Ry` sector
was below `2e-18`.  The reproducible test is
`../test/test_cross_n_seed.jl`.
