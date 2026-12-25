# Resume Job3064 at fixed N12, with validated CompOperator optimization

The user explicitly cancelled coupling tuning and requested continuation of the unfinished Job3064 analysis. Job3067 was cancelled at2026-10-06 01:22:19 Asia/Shanghai; its logs and source/checkpoints are preserved.

Submitted **Job3079**, `N12Resume3064_OptCPU`, at **2026-10-06 01:44:34 Asia/Shanghai**. Submission details are in `receipts/submitted.txt`.

Initial check confirmed RUNNING on `xeon8488c-1536-0`. The production Linux N4/N6 migration checks and18,618-check replay of the reused complete KK exports passed, and the job entered the N12 legacy-segment SHA/load stage. This is startup validation, not completion of the remaining N12 calculation.

## Exact remaining work

Reuse the completed seven expanded integer-sector spectra, complete KK/current-sector analysis and numerical audit, raw phi-phi-S/T14/stress OPE, half-integer segment basis, and half-sector L0 eigensystem from Job3064. The missing half-sector L1 has dimension85,263,014. Compute it with the same ordinary Lanczos route at fixedg=0.9753477137817606, then extract phi-phi-J and independently check phi-phi-T14 against the previously computed component.

The existing half L0 states are not diagonalized again. Once the common segment matrices are built, all saved L0 states are checked with the optimized H/C2, including absolute residuals and orthogonality, before L1 is solved. Existing full KK CSV/TOML exports are independently replayed without recomputing their matrix elements. The final summary remains a finite-N estimate and preserves parity/representation/continuum limitations.

## Preserved and new identities

Remote root: `/nfs/work/researcher/Zhou004_N12Resume3064_20261006`.

`inputs/half` and `inputs/source` are protected read-only-by-workflow hardlink snapshots. Imported half-segment/L0/index payloads retain their original bytes, source hashes and full legacy metadata. `code/import_manifest.toml` pins all three digests and lengths, source run, original runner, model and Julia version. The adapter only permits segment and L0 imports; it does not relabel them as newly computed states.

The new isolated FuzzifiED package differs from the frozen source in `comp_operator.jl` only: optimized tree673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1 and CompOperator93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600. The segment builder stays originala02a4d51ab4e245680c3460401a5cd8fc4da04ad36e15f9a2b1484c85207e6d6. The physical half_model file is byte-identical4c5c9e9d7ba52b774da530d58cea3ce2ee15fb13a47e3d57faa7d8eb656f1cf8. New L1/OPE checkpoints record their actual optimized producer separately from the imported legacy origin.

The production package retains Job3064's registry KrylovKit0.10.4 Manifest and ordinary GetEigensystem. No LockedLanczos or coupling search is introduced.

## Resources and verification

Request the1.5TB Xeon node exclusively,96 physical cores,1450GiB allocation,1350GiB RSS guard,5-day limit. Construction uses explicit native8/BLAS64; action uses64 workers andBLAS1. This separates worker policies and is not a claim that these are measured optima for the half-sector. Stage walltime, CPU, GC, allocation and RSS are recorded.

Final local N4/N6 migration tests passed with old segment/L0/index SHA unchanged, no L0 solve, positive OPE reference checks, signed conjugacy, safe new-L1 resume, and rejection of altered legacy identities/checksums/stages. The final summary passed13 synthetic schema/rejection tests; these fixtures are explicitly not N12 physics results and leave no fake physical output. The tiny original N12 index passed a remote full-metadata preflight. Full10GB segment and1.4GB L0 payload hashes are verified on the compute node when loaded.

The batch first repeats N4/N6 migration under the exact production Linux runtime, then replays the old KK audit, computes missing L1, measures OPE, and writes `results/final_summary.json` and `results/final_raw_ope.csv`. The independent summary rechecks amplitudes, normalization, residual bounds, old/new producer identities and the independent T14 component match. See `REVIEW.md` and `receipts/` for pre-submission evidence and job state.
