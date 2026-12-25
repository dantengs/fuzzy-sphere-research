# ResearchCluster DQCP KK batch implementation state delta

State version: `clusterseu-dqcp-kk-batch-implemented-v1`

Date: 2026-09-05 Asia/Shanghai.

## Completed

- Added an N=9 production wrapper around the validated full projected-OPE
  driver.  It fixes the canonical retained counts at 24 scalar-source and 40
  spin-one-target states and derives threshold counts at 0.125, 0.25 and 0.5
  plus closure margins from the same diagonalization.
- Added an atomic zero-weight worker for N=10 spectrum sectors 1, 2 and 13.
  Production identity is fixed to four flavours, `Ne=20`, `U0=1`, package
  `V0=-0.9437`, 50 states, absolute `norm(H psi - E psi) <= 5e-7`, and a
  new output root.  A nonproduction N=4 run requires `--test-mode=true`.
- Added an exact cross-directory cache index.  The eight existing weight-(1,1)
  full-state and compact checkpoints are independently SHA-256 pinned.  The
  N=10 adapter deserializes both payloads, checks N/sector/discrete labels/basis
  dimension, and compares every compact candidate with the corresponding full
  state before physics work.
- Added a cache-only N=10 blockwise adapter.  It has no `GetEigensystem` or
  diagonalization call.  It refits the density/pairing generator at N=10,
  applies the fit rank/condition/leakage/calibration/phi/tensor holdout gates,
  constructs scalar `K^dagger K = 3 Lambda^dagger Lambda` separately in the
  singlet 1, vector 5 and tensor 14 channels, retains signed/complex projection
  coefficients, and contracts the standard projected phi-phi OPE including
  T-prime.  Direct-vector and coefficient-transformed amplitudes are compared.
- Added fail-closed validators, wave-1/2/3 Slurm templates, a source-pinned
  deployment-manifest generator, and a submitter with an explicit no-action
  default.  Real submission requires both `--mode=submit` and the exact batch
  approval acknowledgement.  The five-job topology never permits more than
  two simultaneous tasks: wave 1 has N=9 and zero-sector 1; wave 2 waits for
  successful zero-sector 1 and completion of N=9 before sectors 2 and 13 run
  together; wave 3 waits for successful sectors 1, 2 and 13.  Node
  `example-node-384-4` is excluded in every template and submit command.
- Success publishes a complete SHA-256 manifest and matching `VALIDATED` and
  `SUCCESS` markers.  Failure publishes `exit.meta` and a hash-bound `FAILED`
  marker and never publishes success markers.

## Local validation run

No ResearchCluster host was accessed and no Slurm job was submitted.

1. Julia synthetic suite: 54/54 assertions passed.  It covers exact sector
   mappings, strict cache schema and tamper rejection, K-matrix Hermiticity and
   positivity, scalar Wigner--Eckart factor 3 and non-scalar refusal, phase/sign
   preservation, direct versus transformed contraction, unique roots,
   cache-only adapter structure, and the five-job resource/dependency contract.
2. `Meta.parseall` passed for all six new Julia source/test files.
3. Loading under the local DQCP project passed separately for the N=9 wrapper,
   zero worker, cache-only N=10 adapter and validator.
4. Production CLI identity tests passed for N=9, zero-cache N=10 and cached
   N=10 modes.
5. MSYS Bash `-n` passed for all seven shell/template files.
6. Synthetic publication tests passed 3/3: success, compute failure, and
   missing-output/hash-publication failure.

The local checks intentionally use synthetic fixtures only.  They do not load
N=10 state files and do not repeat accepted N=5--8 scientific production.
The wave-3 numerical result remains pending the actual hash-bound N=10 run; the
source is submission-candidate code, not a claim that N=10 KK/OPE has already
been computed.  Independent review of the source and the five `sbatch
--test-only` checks remain mandatory before real submission.

## Deployment and controlled submission

After copying only the new files to the existing remote project, from the
remote project root:

```bash
cache_config=/scratch/researcher/fuzzy_sphere_so5_dqcp_20260830/project/dqcp_analysis/clusterseu_20260905_kk_cache_sources.template.tsv
deployment=/scratch/researcher/fuzzy_sphere_so5_dqcp_20260830/project/docs/clusterseu_20260905_kk_deployment.sha256
bash dqcp_analysis/clusterseu_20260905_make_kk_deployment_manifest.sh "$cache_config" "$deployment"
deployment_sha=$(sha256sum -- "$deployment" | awk '{print $1}')
bash dqcp_analysis/clusterseu_20260905_submit_kk_batch.sh \
  --mode=test-only \
  --deployment-manifest="$deployment" \
  --deployment-sha256="$deployment_sha" \
  --cache-config="$cache_config"
```

Only after the deployment manifest, cache roots and independent review are
accepted, the separately controlled real-submission command is:

```bash
bash dqcp_analysis/clusterseu_20260905_submit_kk_batch.sh \
  --mode=submit \
  --deployment-manifest="$deployment" \
  --deployment-sha256="$deployment_sha" \
  --cache-config="$cache_config" \
  --approval-ack=clusterseu_20260905_dqcp_kk_n9_n10_v1
```

Real mode reserves a no-clobber receipt before the first `sbatch`.  After the
two wave-1 IDs exist it also runs `sbatch --test-only` on the exact mixed
`afterok:zero1,afterany:n9` dependency before submitting wave 2.  Any ambiguous
submission response or dependency rejection requires queue/receipt inspection;
the submitter must not be rerun into a partially submitted batch.

## Files added

Under `dqcp_reproduction/dqcp_analysis`:

- `dqcp_kk_cache_contract_20260905.jl`
- `dqcp_zero_state_cache_20260905.jl`
- `dqcp_n9_projected_ope_wrapper_20260905.jl`
- `dqcp_cached_projected_ope_20260905.jl`
- `dqcp_kk_validate_20260905.jl`
- `test_dqcp_kk_cache_contract_20260905.jl`
- `clusterseu_20260905_kk_cache_sources.template.tsv`
- `clusterseu_20260905_kk_common.sh`
- `clusterseu_20260905_kk_wave1_n9.slurm.sh`
- `clusterseu_20260905_kk_zero.slurm.sh`
- `clusterseu_20260905_kk_wave3_n10.slurm.sh`
- `clusterseu_20260905_make_kk_deployment_manifest.sh`
- `clusterseu_20260905_submit_kk_batch.sh`
- `clusterseu_20260905_test_kk_publication.sh`

No existing source, result, `Project.toml`, or `Manifest.toml` was modified by
this implementation workstream.
