# SO(5) DQCP spectrum, KK-projected OPE and extrapolation continuation

State date: 2026-09-05 Asia/Shanghai.

## User requirement and model boundary

Continue extraction of spectra and OPE coefficients, followed by finite-size
extrapolation. Primary identification must use the DQCP-specific K-dagger-K
scheme, not energy ordering or imported paper/FFK labels alone.

The completed batch has N = N_orb = 10, N_flavour = 4, N_e = 20 and 40
single-particle states. Hamiltonian: density plus Sp(2) pairing, U0=1 and
package V0=-0.9437. Never merge six-flavour O(5) vector-model datasets into this
DQCP series. Other ongoing cluster jobs are not authorization to modify them.
Keep example-node-384-4 excluded from all submissions in this workstream.

## Completed in this continuation

Added and tested a lossless extractor, without rerunning diagonalization.
Five unit-test methods pass, including seven invalid-field rejection subcases.
The remote extraction passed all 20 sector identity/row/residual/hash checks.
No old scientific files were modified, and no Slurm jobs were submitted.

New remote output directory:
`/scratch/researcher/fuzzy_sphere_so5_dqcp_20260830/results/clusterseu_analysis_20260905_n10_spectrum_v1`

- `nm10_spectrum_normalized_lossless.csv`: 1000 states with original
  `(nm, sector_index, state_index)` keys, raw source paths and SHA-256 hashes.
  No energy deduplication; `kk_status=not_computed_at_N10` on every row.
- `validation.json`: 20-file provenance, explicit normalization anchor keys,
  residual gate, model definition and current normalization.
- Normalized CSV SHA-256:
  `da0e11b45879a4a1ec679c495fc6ee69abbae9fdbd6be7c73eab249bad1ad6de`.
- Maximum H residual: 2.2619325313451398e-7 (limit 5e-7).
- E0 = 13.317396353877907; alpha = 0.6157798463994352;
  Delta = alpha * (E - E0), with Delta_J=2.

| Anchor/candidate | Raw key | Delta |
|---|---|---:|
| vacuum | nm10_s01_k01 | 0 |
| phi candidate | nm10_s13_k01 | 0.5852195871959792 |
| S candidate | nm10_s01_k03 | 2.8313380189276103 |
| tensor 14 candidate | nm10_s07_k01 | 1.4576554404703848 |
| current calibration | nm10_s06_k01 | 2 |
| stress holdout | nm10_s01_k04 | 2.9999976503387358 |

These anchor choices are quantum-number/lowest-energy rules, not a new KK
classification. The raw CSV omits U0/V0; their provenance is the frozen batch
model/worker contract, as explicitly recorded in the validation report.

## Reuse inventory and gaps

1. N=5--8 projected OPE already exists in
   `dqcp_k_projection/results/projected_ope_n5_n8.csv`; reuse without repeating
   accepted low-N diagonalizations. It includes actual projected T-prime OPE.
2. N=6--8 generalized spin-0--3 KK queue evidence exists in
   `dqcp_k_projection/results/dqcp_k_retest_queue_classified_n6_n8.csv`.
   Do not confuse its finite-window support with an exact complete CFT atlas.
3. N=9 has normalized spectrum and raw OPE. The referenced prior tasks do not
   establish N=9 KK-projected OPE. Audit further caches before recomputation.
4. N=10 has all 20 spectrum sectors and all 8 weight-(1,1) eigensystem files.
   OPE sectors 1/2 are the tensor source/target; 7/8 are the vector
   source/target used by the established scalar KK driver. Reuse them.
5. Spectrum workers saved CSV only. In the inspected N=10 zero-OPE directory,
   `zero.csv` stores scalar observables but no zero-weight state vectors.
   The scalar KK driver also needs zero-weight singlet source/target
   (spectrum sectors 1/2) and phi00 (spectrum sector 13). Search all relevant
   caches first; compute only vectors that are actually absent.
6. Fifty saved states per weight-(1,1) sector are not automatically proof of
   target-space closure. Check the retained energy window before accepting
   a truncated K-dagger-K nullspace.

## Required execution sequence

1. Build a cache-aware, blockwise KK adapter. The old projected-OPE driver
   unconditionally diagonalizes six sectors and retains them together;
   do not run it unchanged at N=10 and waste the saved eigensystems.
2. Refit the DQCP generator independently at each new N. Preserve affine
   density/pairing checks, Gram rank and condition gates, vacuum leakage,
   calibration and held-out phi/tensor diagnostics. Do not extrapolate or
   transplant lower-N generator coefficients as if they were universal.
3. Compute K-dagger-K in exact symmetry channels. Use the scalar factor 3
   only at spin 0; retain the audited Wigner--Eckart weights for other spins.
   Baseline threshold 0.25 and available cutoff/threshold sensitivities are
   evidence gates, not a way to force a desired primary count.
4. Preserve primary-supported, descendant-dominated, mixed and cutoff-sensitive
   outcomes. Retain complex/signed mixing coefficients or materialized states;
   probability weights alone cannot reconstruct projected OPE amplitudes.
5. Contract projected states with the established density operators and
   two-point normalization. Require norm/orthogonality, forward/backward
   conjugacy, and direct-vector versus coefficient-transformed contractions.
   Distinguish raw from projected coefficients in all outputs. Higher-vector
   scalar is outside the current phi-phi 1+10+14 exchange channels.
6. Extend the existing finite-size contract explicitly for N=10. Reuse the
   1/N diagnostic and 1/N+1/N^2 sensitivity, late windows and leave-one-out
   checks; do not represent their spread as a statistical confidence interval.
   Changing the old N=6--9-only contract requires a versioned extension, not
   silently inserting N=10 into old result tables.
7. Match trajectories with exact model/representation/spin/parity and KK
   subspace evidence. Preserve unresolved branches; never choose a branch to
   improve a fit or agree with bootstrap. Report tuning trajectory, finite
   truncation and pseudocritical interpretation explicitly.

## Resource boundary

Prior per-sector ~154 GiB OPE peaks establish feasibility for those eigensolver
blocks, not a measured bound for the new KK/three-point workflow. Profile the
cache-aware pairwise contraction stage before scaling it; keep one memory-heavy
task per node initially and reuse the working physical-core affinity settings.
Do not interrupt other running jobs, use sudo, change permissions/configuration,
move old directories, or overwrite checkpoints.

## Not yet completed

N=9/10 KK classification, N=9/10 projected OPE, their combined extrapolation,
and the N=10 raw OPE merge have not been executed by this continuation.
No background automation was created. This document records the next-stage
contract and the completed lossless spectrum extraction, not a claim of a
finished continuum spectrum/OPE analysis.
