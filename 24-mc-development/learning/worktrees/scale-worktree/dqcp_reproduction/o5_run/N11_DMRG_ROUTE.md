# O(5) `N_orb >= 11` scale-extension route

## Decision

`N_orb=11` cannot use the current exact-diagonalisation backend: the model has
`6*N_orb=66` fermion modes, beyond FuzzifiED's `Int64` configuration encoding.
The viable continuation is quantum-number-conserving MPS/DMRG through the
FuzzifiED ITensor extension.

This route is independent of the Fitzpatrick branch and of
`slurm_n10_node1.sh`.  The prototype does not submit a Slurm job.

## Four-QN construction

The ED basis uses five diagonal labels:

1. particle number `Ne`;
2. `2Lz`;
3. O(5) Cartan charge `q1`;
4. O(5) Cartan charge `q2`;
5. O(5)-vector flavour parity.

Stock ITensors 0.9 has a four-quantum-number ceiling.  Rather than depend on
the less-tested FuzzifiED ITensor fork, the prototype conserves
`[Ne, q1, q2, vector parity]` and diagonalises

```text
H_var = H_O(5) + kappa_lz * (2Lz)^2 .
```

At filling `Ne=N_orb`, all angular momenta are integer.  A positive penalty
therefore selects the `Lz=0` member while leaving its physical energy
unchanged.  The physical energy is measured as
`<H_var> - kappa_lz*<(2Lz)^2>`.

The ED `Ry(pi)` block is not needed in this representation.  On an `Lz=0`
spin-`ell` state, `Ry(pi)=(-1)^ell`; DMRG states can be classified after the
run from `<L^2>`.  The tradeoff is that both spin parities occur in one DMRG
sector, so enough sequential excited states must be computed to cover the
desired energy window.

The five diagonal highest-weight sectors required by the current O(5)
analysis remain:

| q1 | q2 | vector parity | target content |
|---:|---:|---:|---|
| 0 | 0 | 0 | vacuum, singlets, stress tensor |
| 1 | 0 | 1 | vector `phi` family |
| 1 | 1 | 0 | antisymmetric tensor/current |
| 2 | 0 | 0 | rank-two symmetric traceless |
| 4 | 0 | 0 | rank-four symmetric traceless |

## Prototype

The isolated environment is `dmrg_env/Project.toml`; it intentionally does
not change the ED project's root `Project.toml` or `Manifest.toml`.

```bash
# one-time dependency installation
julia --project=o5_run/dmrg_env -e 'using Pkg; Pkg.instantiate()'

# term/QN/product-state check; no MPO and no DMRG
julia --project=o5_run/dmrg_env o5_run/o5_dmrg_n11_prototype.jl \
  --mode=inspect --nm=11 --q1=0 --q2=0 --parity=0

# build and cache H_var, (2Lz)^2, L^2, and C2 MPOs
julia --threads=24 --project=o5_run/dmrg_env \
  o5_run/o5_dmrg_n11_prototype.jl \
  --mode=build --nm=11 --outdir=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/dmrg

# deliberately small ground-state pilot
julia --threads=24 --project=o5_run/dmrg_env \
  o5_run/o5_dmrg_n11_prototype.jl \
  --mode=pilot --nm=11 --q1=0 --q2=0 --parity=0 \
  --states=1 --sweeps=8 --maxdim=512 --resume=true \
  --outdir=/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/dmrg
```

The driver writes one atomic checkpoint after every sweep and separate
completed-state files.  Excited states use the usual penalty-projector DMRG.

## Scale and initial resource envelope

After `SimplifyTerms`, the current Hamiltonian has:

| N_orb | fermion sites | Hamiltonian terms | L2 terms | C2 terms |
|---:|---:|---:|---:|---:|
| 11 | 66 | 15,381 | 5,280 | 2,365 |
| 12 | 72 | 19,972 | 6,798 | 2,820 |
| 14 | 84 | 31,724 | 9,432 | 3,850 |

These term counts are comparable to published fuzzy-sphere DMRG drivers, but
O(5) has more sites, symmetry blocks, and likely larger entanglement.  Resource
requests below are starting envelopes, not measured peaks:

| stage | node | CPUs | memory | wall time |
|---|---|---:|---:|---:|
| N=11 MPO build + chi<=512 ground pilot | node2 preferred | 24 | 128 GiB | 24 h |
| N=11 production sector, chi<=1500 | node1 or node2 | 24-32 | 256 GiB | 3-7 d |
| N=12 production sector, chi<=2000 | node2 preferred | 32-48 | 384-512 GiB | 7 d |

MPO caches, checkpoints, and results should stay under
`/scratch/ed/fuzzy_sphere_o5_paper_scale_20260829/dmrg`.  Jobs may execute
on node1 while reading and writing that shared path.

## Required validation before production submission

1. Instantiate the isolated environment and run the script at `N_orb=3` or 4
   with `maxdim<=64` to verify the complete ITensors interface.
2. At an ED-accessible size (`N_orb=6` or 8), compare DMRG physical energies,
   `<L^2>`, and `<C2>` with the streamed ED result in all five sectors.
3. Repeat a sector at `kappa_lz=0.5, 1.0, 2.0`.  Physical energies must agree
   within the requested tolerance and `<(2Lz)^2>` must approach zero.
4. Perform bond-dimension convergence (`chi=256,512,1000,1500`) and require
   stability in energy, mid-chain entropy, L2, and C2.
5. Add subspace re-diagonalisation of all converged MPS states before using
   excited-state energies in the CFT spectrum.  Projector DMRG energies alone
   retain a systematic penalty bias.
6. Only after those checks, generate independent Slurm arrays for the five
   diagonal sectors.  Do not mix their checkpoint directories.

## Hard limits and missing production features

- The old ED spectrum-identification code cannot be reused above 64 fermion
  modes; only its Hamiltonian/observable `Terms` construction is reused.
- DMRG is variational.  A single result at one bond dimension is not a
  paper-grade scale extension.
- Removing explicit `Ry` doubles the spin-parity content of each diagonal
  sector.  The required number of sequential excited states must be determined
  from the ED benchmark; the original `14 states per Ry sector` can imply up to
  roughly 28 combined states in the worst case.
- The prototype does not yet implement subspace re-diagonalisation, automatic
  entropy convergence, sector combination/CFT identification, or OPE matrix
  elements.  Those are required for a formal spectrum, but not for the first
  N=11 feasibility pilot.
- If default `MPO(OpSum(...))` construction is the bottleneck, switch only the
  MPO builder to FuzzifiED's recommended `ITensorMPOConstruction`; do not
  change the physical Terms or symmetry plan.

Primary implementation references:

- FuzzifiED ITensor/DMRG documentation and examples:
  <https://github.com/FuzzifiED/FuzzifiED.jl>
- A public fuzzy-sphere excited-state DMRG implementation with checkpoints,
  penalty projectors, and subspace re-diagonalisation:
  <https://github.com/andstergiou/fuzzy-cubic/tree/main/dmrg>
