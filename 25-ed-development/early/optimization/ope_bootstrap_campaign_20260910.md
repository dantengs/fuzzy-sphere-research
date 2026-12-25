# SO(5) DQCP complete OPE/bootstrap campaign

State version: `dqcp-ope-bootstrap-20260910-c`

## Scientific objective

Complete the target-blind N=6--10 external V-S-T data, then compare the
finite-size extrapolations with the registered bootstrap quantities. The five
required allowed channels are `lambda_VVS`, `lambda_VVT`, `lambda_SSS`,
`lambda_STT`, and `lambda_TTT`. The structural/numerical zero controls are
`lambda_VVV`, `lambda_VSS`, `lambda_VST`, `lambda_VTT`, and `lambda_SST`.

The comparison observables are Delta_V, Delta_S, Delta_T and the four ratios
VVS/VVT, SSS/VVT, STT/VVT, and TTT/VVT. Existing `lambda_eff` root weights
must not be reinterpreted as individual external OPE coefficients.

## Existing usable inputs

- The N=6--10 projected phi-phi OPE snapshot is validated and hash-bound, but
  is magnitude-only legacy data and cannot replace signed V-S-T contractions.
- Bootstrap point inputs exist for the three external dimensions and four OPE
  ratios. No bootstrap island/boundary artifact was found in the scoped data.
- The old N=6 direct external-OPE smoke is marked `BLOCKED`; its numeric values
  are diagnostic only and are excluded from the final series.

## Cluster job graph

1. Upload the immutable charged-sector v2 bundle built from full commit
   `b3071a15de4a7005a6b67c2a30bec774d9e9bb00`.
2. Run N6-F (4 CPU, 64 GiB, 2 h) and N9-F (8 CPU, 64 GiB, 2 h) concurrently.
3. Independently validate both shards and collect their terminal Slurm
   receipts.
4. Create campaign admission and launch N6-V, N7-F/V, N8-F/V, and N9-V using
   the measured/interpolated allocations in `remaining_exact6.tsv`.
5. Build per-N external-OPE manifests, run worker/finalizer/validator for
   N=6--9, then run the cache-only N=10 adapter.
6. Merge exactly five PASS shards, rerun the locked finite-size extrapolator,
   build the all-OPE inventory, and perform point-only bootstrap comparisons.

## Reviewed code state

- `b3071a1`: charged-sector physics gates, signed K2 projection, closure and
  pair-sign corrections; final-source N6 real ED/K2 PASS.
- `2ea2db5`: N6--N10 cache adapters share one core type; N10 applies negative
  v0 once; four odd-V forbidden channels are parity-exact zeros; SST alone is
  measured and normalized.
- `f4b4cbc`: hash-bound all-OPE inventory and point-only comparison layer.
- Relevant Julia tests: K-projection 30/30, charged worker source 21/21,
  adapter source 6/6, worker-context type identity PASS, N10 forbidden
  controls 15/15.
- OPE inventory/extrapolation Python tests: 11/11 PASS.

## Immutable N6--N9 charged bundle

- Local root:
  `optimization/blind_vst_20260910/cluster_controls_b3071a15_science_v2`
- Offline audit: PASS, 60/60 Git blobs matched, eight manifests.
- `source.tar` SHA-256:
  `d6684ba0bfe23b065686b7216cf36cc513f1f885452a599f423940734c01128a`
- Intended remote control root:
  `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/controls/vst_external_ope_science_20260910_b3071a15_v2`
- Intended remote result root:
  `/nfs/work/researcher/fuzzy_sphere_so5_dqcp_20260830/results/vst_external_ope_science_20260910_b3071a15_v2`
- Both remote v2 paths were checked and do not exist.

## Current external-state blocker

The execution environment rejected `scp` because it requires a user statement
that explicitly authorizes transferring the complete project source and
control configuration to the named cluster-example destination. No v2 files were
uploaded and no v2 Slurm jobs were submitted.

## Comparison policy

- M1 (N=6--10, linear in 1/N) remains the headline extrapolation.
- M2/M3 are the low-order systematic band; Q1/LOO/N5 are diagnostics.
- These bands are fit-window/ansatz sensitivity, not statistical confidence
  intervals.
- Without a locked bootstrap interval interpretation, comparisons are labelled
  `POINT_ONLY_DIAGNOSTIC` and interval/gap fields remain empty.
- TTT remains `NOT_COMPARABLE` until a hash-bound bootstrap tensor-convention
  audit selects trace or isometric convention independently of numerical
  proximity.
