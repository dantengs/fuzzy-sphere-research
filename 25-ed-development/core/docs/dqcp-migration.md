# DQCP exact-L migration

The model has four fermion flavours, Ne = 2N, charges q1 = n1-n3 and q2 = n2-n4, and H(V0) = Hden + V0 Hpair. Angular momenta use doubled integers. The native block layout supports general allowed L, keeping J13 and J24 independently. N means orbitals per flavour. Optional discrete-character projection is separate from the complete exact-L basis; C+ W+++ is the retained L=0 benchmark sector. At M=0, physical parity P=C*(-1)^L, so neutral P+ scalar descendants use C=- for L=1.

## Function-level provenance

All donor selections below come from commit `e55410c` in the SO5 DQCP repository, under `optimization/rbm_exact_l_j_scheme_n9_20260913/exact_l_backend/`. The source files are not loaded by the model. Selected mathematical definitions were extracted, reviewed, and placed into purpose-built files; neither donor module was copied or included wholesale.

| New source | Donor functions/types selected |
|---|---|
| Core/AngularMomentum (angular.jl imports aliases) | FourTowerDQCP.jl: phase, triangle, logfact, wigner3j, cg, sixj, ninej, scalar_coef |
| tower.jl | apply_ops, Tower and constructor, blocks/blockdim, block_operator, robust_nullspace, highest_weights/multiplets, t_terms, stretched, rme_t, rme_create1, leaf_states, leaf_product_global |
| channels.jl | FourChannel and key/size/accessors, ClusterState and accessors, four_channels, cluster_density, cluster_pair_create/annih/scalar, t_coefficient_matrix, pandya_coefficients |
| transitions.jl | ClusterTransition, LazyTransitionTables, LazyFourSector, cluster_transition_tables |
| blocks.jl | ClusterLayout, CoupledGroup, BlockTask, BlockLazySector, cluster_layout_key, build_cluster_layouts, build_coupled_groups, assemble_transition_block, build_block_lazy_sector |
| symmetry.jl | FourTowerCD8.jl: SignedTransform/compose, dqcp_generators, signed_apply/local_apply, ChannelAction, CompactGenerator, CompactProjector, CompactOrbit, OrbitIsometry, orbit_isometry, leaf_block, channel_labels, treecg, angular_overlap, tree_cross_phase, transformed_channel, local_indices, routed_leaf_block, generator_action, build_cd8, compact_projector |

`build_lazy_sector` is rewritten to directly build channels and transitions; there is no old preflight or ScalarTask dependency. `action.jl` is new: shared affine gather/scatter, preallocated BLAS contractions, output-owner grouping, and compact lift/restrict buffers. `at(family,V0)` creates a new workspace; an action must not be used concurrently. Read-only sector data can be shared once construction completes. The angular cache dictionaries are construction-time caches; public sector/isometry construction is serialized by a lock; independent prepared actions run concurrently.

Omitted donor features: explicit ScalarTask, packed CSC, the allocation-heavy lazy/BlockLazy actions, dense truth assembly, Fock term parsing, embedded validation suites, bespoke Lanczos, job/receipt/preflight routines, and legacy compact allocation wrappers. Historical action benchmarks can explicitly load an external donor for comparison; default tests instead use self-contained Fock oracles. Generic solvers and reduced bases come from the single FuzzySphereCore package.

## Running

From this repository root, run `julia --compiled-modules=no test/dqcp.jl` and `julia --compiled-modules=no --threads=4 benchmarks/dqcp_action.jl 4 6`. The default `test/dqcp_exact_l.jl` and `test/dqcp_observables.jl` use independent small-N Fock and FuzzifiED oracles; they need no donor directory. Only the optional legacy benchmark comparison accepts `DQCP_DONOR_DIR`, outside model code. Use `benchmarks/dqcp_action.jl 9` to exercise the retained N9 compact path; this is materially more expensive.

The native action supports Float64 vectors and views, size/eltype/mul!, and the shared solver/batched apply contracts. It does not implement matrix entry lookup; the common apply function supports complex states by acting separately on real and imaginary parts. Owner groups partition output writes and own scratch; the optional Julia threaded kernel uses no threadid-based buffer lookup. BLAS should use one thread during owner-group benchmarks.


## Measured regression (2026-09-14, Julia 1.11.7)

N4 and N6 pass 40 checks including independently loaded donor actions/spectra, affine signs, all four compact generators, isometry norm, invariant-subspace leakage, and shared solver residuals. The N4 full/compact dimensions are 26/9; N6 dimensions are 556/75. At V0=-0.915 the compact ground energies are 4.480491492451541 and 7.661140392733609. Maximum low-spectrum difference against donor is 7.1e-15 and 2.84e-14. Full action differences are zero for V0=-1.1,-0.915,-0.7. N4/N6 compact leakage is 3.18e-16/1.05e-15. These symmetry checks do not assign an SO(5) Casimir label.

The benchmark's seven warmed trials measure serial/owner-thread mul!; the legacy compact wrapper exposes only *, which also allocates its output. The eliminated allocations are primarily group/intermediate/lift buffers, not merely this output vector. Timings are exploratory local measurements, not a controlled-node production scaling claim. Construction timings depend strongly on compilation and angular caches and should not be compared as cold timings after other tests have run.

| N | New serial | New 4-owner-thread | Serial allocation | Thread allocation |
|---|---:|---:|---:|---:|
| 4 | 0.0233 ms | 0.0210 ms | 0 B | 3424 B |
| 6 | 0.2713 ms | 0.2239 ms | 0 B | 3424 B |
| 9 | 253.16 ms | 134.17 ms | 0 B | 3424 B |

The N9 full/compact dimensions remain 213944/14238, with identical serial/threaded actions. The measured owner-thread action speedup is 1.89x. Its sector build took 140.0 s and compact isometry 59.2 s in the first process; the retained action-plus-sector graph was 870.7 MB (not peak process RSS). A subsequent N9 three-state solve is reported below. CPU-time/NUMA scaling and full-spectrum completeness remain separate work. The default remains serial; callers explicitly enable owner threading according to workload and resource budget.

See `benchmarks/dqcp_action_results.toml` for saved measurements. Default tests use golden spectra and independent Fock identities without requiring a donor directory. The recorded legacy benchmark comparison was external to the new model.

The independent N9 donor compact action completed as well: median 547.34 ms, 1,020,478,360 allocated bytes per action, and new-vs-donor action norm difference 2.75e-15 for the normalized deterministic probe. Relative to that legacy wrapper, the new serial action is 2.16x faster and the four-owner-thread action is 4.08x faster in this local measurement. The new serial action allocates 0 bytes; threaded scheduling allocates 3424 bytes. No global 213944-by-14238 isometry is materialized.

## N9 end-to-end spectrum

`experiments/dqcp_n9.jl` subsequently completed one full build and three-state solve with the shared block Ritz solver, maxspace=96, five-vector guard block, Julia threads=4 and BLAS threads=1. The physical residual targets were normalized 1e-8 and absolute 1e-7, matching the historical N9 energy-error budget. Sector/isometry/solve times were 130.66/54.56/32.66 s, with 248 Hamiltonian actions.

The energies are 12.482947731823312, 14.903393854580422 and 17.220290692214444. Their maximum normalized/absolute residuals are 5.74e-14/9.88e-13. They agree with the independently recorded e55410c CD8_STATUS.md spectrum to 6.76e-14. Numerical convergence plus this baseline agreement supports these three states; neither a complete compact-sector census of eigenstates nor SO(5) Casimir identification is claimed. The numerical results and configuration are saved in `results/dqcp_n9.toml`; the experiment imports no donor code.


## General-L and physical observables extension

`tensors.jl` constructs reduced or fixed-M rectangular tensors with arbitrary allowed rank/component, including source/target charges. `observables.jl` adds complex charged Gamma bilinears, SO(5) Casimir actions and genuine density-squared/pair-squared rank-one Hamiltonian moments. No one-body surrogate replaces these contact operators. The scalar and rank-one normalization/signs are checked independently against FuzzifiED.

The general-L foundation passes 101 default assertions, including independent Fock Hamiltonians and highest-weight checks at L=0…3. Charged/Casimir/contact observables pass another 110. Actual N8 neutral L0/L1/L2 and charged L0 spectra, RB holdouts and nonzero higher-scalar K² filtering are recorded in [the N8 report](exact-l-n8-report.md). The historical timings above retain their original narrower L0 benchmark scope.
A neutral physical P+ L=1 example uses the corresponding C=- character:

```julia
using FuzzySphereCore
import SO5DQCP
sector = SO5DQCP.build_sector(4; two_L=2, q1=0, q2=0)
U = SO5DQCP.compact_isometry(sector; C=-1, X1=1, X2=1, X=1)
family = SO5DQCP.affine_family(sector; compact=true, isometry=U, parallel=true)
s = lowest_states(at(family, -0.7); nev=3, tol=1e-8, atol=1e-7)
```

This is a small execution example; the N8 production parameter and complete low-energy workflow are specified separately in the N8 report.