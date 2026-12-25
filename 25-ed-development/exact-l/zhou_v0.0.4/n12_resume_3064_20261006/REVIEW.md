# Independent review: complete Job3064's fixed-g N12 half sector

2026-10-06. Scope is the unfinished half-sector L1 spectrum, its density OPE measurement, and a provenance-preserving summary with existing completed KK/raw OPE results. No coupling search, LockedLanczos substitution, or reclassification of old vectors as new optimized outputs is part of this task. The parent handles the explicitly requested cancellation and scheduling; this reviewer performs no Slurm mutations.

## Identity and reuse contract

The old Job3064 half-sector segment payload and completed L0 eigensystem must remain byte-for-byte unchanged, including metadata, SHA sidecars and the separately hashed eigenvalue index. Their acceptance must use an explicit compatibility contract pinned to independently recorded legacy payload/index hashes, old runner hash, frozen package `5f3bfdd93049aa8a07719cef9e4057662182a6053c6b71692ff0e9903bc44d7b`, old CompOperator `192f119b53be56e71b0e2069b149779e08f2fc70e9a00cd0373e8cbebaf9e0da`, model source, runtime, element type, sector/layout, stage, dimensions and coupling. Reading an arbitrary payload's metadata and accepting it as its own expected identity is insufficient.

The current optimized package must retain its actual tree SHA `673810c166db112aa57c4ec0f28ed744c65745e77154b250f960d494371db3f1` and CompOperator SHA `93765825d833e466eddbb067b9a3548eb1f9d1fb8f85cf6891d99ccb5f3ce600`. The segment builder and half-model source remain unchanged. New L1 metadata must identify the optimized implementation and explicitly reference the reused old segment payload. Old L0's producer identity remains the legacy identity. Compatibility is a separate assertion, not a metadata rewrite or a fake package hash.

The dimensions/physical sectors are N=12, Ne=24, `(sA,sB)=(1/2,1/2)`, weight `(1,1)`, composite sector `(24,0,2)`, L0 dimension 28,586,486 and L1 dimension 85,263,014. Coupling remains g=0.9753477137817606; the even-N C2 density coefficient remains +0.5. Use the same ordinary Lanczos solver route as Job3064. The optimized change is a typed matrix-action implementation and does not change basis coordinates or Hamiltonian coefficients.

## Numerical and OPE acceptance

- Reused L0 must pass shape, index/energy correspondence, finite values, normalization/orthogonality and stored H/C2 residual gates; rebuilding CompSpace from the exact old segment payload must reproduce the declared dimension. Its low phi/T anchors should reproduce the integer-block energies 16.250271655001502 and 17.581851865969568.
- New L1 must satisfy requested count, sorted finite energies, all-state H/C2/norm/orthogonality checks and a closed energy-window boundary. The lowest C2=3 current must reproduce 18.416864416605975 and be unambiguously selected from the verified window. Missing targets are not zero contributions.
- Density insertion remains `GetDensityObs`, Gamma2=nA−nB, at R²=N. Use the **raw** integer-block vacuum-to-phi normalization, because half-sector numerator states are raw eigenvectors. Do not substitute a KK-projected denominator.
- The current factor is sqrt(3), and the redundant half-sector internal T14 factor is sqrt(2). Compare the latter with the completed **raw** integer T14 estimate, whose factor is sqrt(5)/2. This checks an independent SO(5) component, not spacetime stress.
- In the accepted reduced convention, rank-one reverse amplitude is `M(1→0)=−sqrt(3)*conj(M(0→1))`. A signed conjugacy check therefore uses `back/sqrt(3)+conj(forward)`; an unsigned-only check must be labeled as such. Rank-zero reversal uses ordinary complex conjugation.
- Preserve raw amplitudes, common normalization, state IDs/energies/C2, numerator/denominator provenance and both conjugacy/T14 consistency errors. Final values are finite-N paper-normalized estimates, not a continuum or critical-CFT certification.

## Summary and resource boundary

Existing full KK and three raw OPE artifacts must be read-only snapshots with their own hashes and original provenance. A new summary may link/merge their conclusions with the new current OPE, but must not say the existing KK data were recomputed with the optimized package. Only previously certified KK coverage remains certified.

The new builder policy native8/BLAS64 and chosen/bounded action-worker policy must be explicit, with BLAS1 during composite action and per-stage process CPU/RSS telemetry. Memory requests/guards are protections, not measured performance guarantees. An N12 continuation remains a new numerical run despite prior N8/N10 candidate acceptance.

## Review status

**PASS for deployment/submission of this fixed-g, ordinary-Lanczos L1 continuation**, subject to the batch's Linux N4/N6 compatibility gates passing before N12. This is not acceptance of an uncomputed N12 result.

Reviewed source identities:

- `half_resume.jl`: `dd590583156ec799352e95065b47064d293a04a63abe95e3c37f8af3b36bc4aa`.
- Unchanged `half_model.jl`: `4c5c9e9d7ba52b774da530d58cea3ce2ee15fb13a47e3d57faa7d8eb656f1cf8`.
- Final `final_summary.py`: `a13c9a82cc1b384375577fd1c14a9fd5bca75e7c223246190a5f797cf90eae2b`.

The import contract reconstructs the complete legacy metadata tuple independently of each accepted payload. It pins the actual old producer `a503d716d451fa35d2d93482145077befdc0b169a18a126e003945e31cdf9459`, the old frozen source run, and these production bytes:

| Old artifact | SHA256 |
|---|---|
| segment payload | `a0188178a08bc9211036bdf11c88e4fde35723e9b340588ad36cbc38c82c6ab7` |
| L0 eigenvector payload | `2c22fdd865bd95546e9da100149e2094e52c1bc07cad2200eea74f209a33c889` |
| L0 eigenvalue index | `ca7244e7869d5c419f82183e7019f6acf002392a1c266d1630cda77b9d9ba70a` |

The production tiny-index preflight checks its actual hash and full metadata. Large payload hash checks are explicitly deferred to compute-node loads and occur before deserialization/use. The old L0 vectors are also revalidated by applying optimized H/C2, with all saved-state residuals and orthogonality checked; this writes a separate validation receipt and does not solve or rewrite L0. New L1 and measurement checkpoints bind the new actual package/runner/Krylov source identities and their exact legacy inputs. Restart validation checks finite Float64 arrays, requested count, sorting, index correspondence, orthogonality and an interior current anchor.

Two integration gaps identified during review were repaired before the accepted smoke: the L1 count/interior-window gates were made explicit, and the measurement CSV/TOML retained the full expected amplitude/residual/header/hash schema consumed by the independent summary. Signed rank-one reversal is checked with its required minus sign. The final summary separately verifies old/new package origins and all legacy SHA links, CSV SHA, literal denominator against the pinned raw normalization, J/T arithmetic, residuals, signed/magnitude conjugacy and independent raw T14 agreement within 1e-5.

Actual local mixed-origin resume tests are recorded in `code/half_tests/summary.json`, with smoke driver SHA `77681121f76637ad7a82c18a18860a98f7aa794df6f20436e49383c24245c2d5`. Independent reviewer parsing rehashed CSV and new L1 payloads, replayed their normalization formulas, compared the before/after legacy hash maps and checked the L0 revalidation receipts:

| N | phi-phi-J | half-component phi-phi-T14 | signed conjugacy error |
|---|---:|---:|---:|
| 4 | 0.7343328726998974 | 1.1014564638818607 | 5.55e-17 |
| 6 | 0.7504299632109142 | 1.151548928698046 | 5.55e-17 |

Both reproduce the accepted low-N references. The maximum recorded H/C2 residuals across these saved-state tests are 3.49e-10 and 1.09e-9, respectively, well below the required 1e-6 gates. The three old artifacts remain unchanged, no new L0 eigensystem is produced, and a repeated new-L1/measurement resume preserves their outputs. Negative compatibility tests reject altered runner, model, package, coupling, sector, stage, payload and index identities.

`code/reviewer_summary_fixture_test.py` exercises the actual final-summary script with actual pinned KK/normalization/raw-OPE reference bytes and **synthetic half-sector values only**. All 13 cases pass: a valid schema is accepted, and 12 corrupted hash, arithmetic, T14, residual, conjugacy, normalization or origin cases are rejected. `receipts/reviewer_summary_fixture_test.json` pins the final summary SHA above. Temporary fixture outputs were deleted; this is a schema/control-flow test, not an N12 physical measurement or a new KK calculation.

The batch additionally repeats actual N4/N6 tests with the production Linux ordinary KrylovKit registry environment, then re-audits the snapshotted KK exports before starting the new N12 L1. All large-stage monitoring uses the requested exclusive Xeon node, 96 physical cores, a 1450 GiB request and 1350 GiB process RSS guard. Action64 is a fixed bounded setting, not a claimed measured optimum for this half sector.

One nonblocking telemetry qualification: the `legacy_L0_original_vectors_optimized_action` phase captures entry builder settings in its thread-label fields before `check_vectors` switches to action64/BLAS1. Its actual H/C actions, CPU time and RSS are correct; interpret that row using action64/BLAS1 rather than its entry labels. New L1 eigensolve and measurement set their action policy before their timers. This labeling nuance does not invalidate numerical acceptance and does not require changing the frozen runner mid-task.

No Slurm mutation was performed by this reviewer. Final N12 numerical completion still requires the real L1 residual/index gates, measured J/T14 output and independent final summary to pass; no N12 result is inferred from the small-N or synthetic fixture tests.
