# Tuned-coupling postprocessing handoff

Production coupling is exactly `1.0092383457693275`, bound to accepted selection receipt SHA `f2ad2546709118e176b369ce6b6a36511a51a5ba19c39361211c3e972e37c390`. Old coupling eigenstates and normalization are not reused. Explicit low-N tests use `g=.95` with `TUNED_LOWN_SMOKE=1` and a separate `TUNED_POSTPROCESS_PROFILE`.

## Input and view contract

The producer retains its real minimum request (`meta.nev=24` or 40), its bounded-tail-retry policy, and the actual request in payload/index/diagnostic records. The postprocessor does not rewrite any of these metadata or create a fake k10 eigensystem. It selects the first `min(10,D)` original columns and completes the boundary energy cluster, recording original indices, full payload SHA, full count, actual producer request, boundary gap and an additional derived view SHA. The full payload SHA and view SHA are distinct fields with distinct meanings.

KK targets use their complete saved windows. Gamma2 raw and projected external states use the selected source views. If a complete k24 run needs more target energy coverage, the source can remain k24 while targets come from the independently solved k40 root. If k24 itself cannot produce closed windows, an explicitly chosen complete k40 source remains truthful; no metadata relabelling is used. The parent owns this fallback choice.

The legacy segment checkpoint is a g-independent basis. Its original payload and metadata stay unchanged; the new run's `basis_origin` records the original segment metadata and SHA. The loader verifies this witness and the actual tuned producer SHA/package/g. Target and source runs must share physical identity and the same basis bytes, while their real `nev` may differ.

Source/target view identity controls same-window checks. When the raw payloads match, reverse angular overlaps are compared on the common original indices. Independently solved k40 targets may rephase or rotate states, so blind raw-index conjugacy is explicitly ineligible; the same-L rotation diagnostic instead uses the measured `T' S` overlap. Global lowering guards include residual-based energy padding. A fully enumerated finite Hilbert-space target is an explicit completeness exception, represented by an infinite coverage frontier rather than a fabricated missing amplitude.

## Commands

```text
julia --project=ENV code/tuned_audit_targets.jl SOURCE TARGET

POSTPROCESS_TARGET_ROOT=TARGET TUNED_BUILD_NATIVE=8 TUNED_BUILD_BLAS=64 \
  julia --threads=96 --project=ENV code/tuned_postprocess.jl 12 SOURCE POST_OUTPUT 64 TARGET

TUNED_BUILD_NATIVE=8 TUNED_BUILD_BLAS=64 \
  julia --threads=96 --project=ENV code/tuned_current_kk.jl 12 SOURCE TARGET POST_OUTPUT CURRENT_OUTPUT 64

python code/tuned_verify_postprocess.py POST_OUTPUT --profile profile.toml \
  --current CURRENT_OUTPUT --require-all-sources --output AUDIT.json

python code/tuned_final_summary.py ROOT --profile profile.toml \
  --post POST_OUTPUT --audit AUDIT.json --half HALF_ROOT/paper_phi_phi_J.toml
```

The optional final argument of `tuned_postprocess.jl` supplies the L3 root; `POSTPROCESS_TARGET_ROOT` supplies all full target windows. By default the source root also supplies the targets. A supplied full target root must contain the appropriate producer checkpoints. Low-N defaults are native construction 2 / BLAS 2, bounded by the Julia pool, with action workers set by the CLI. Production defaults are native construction 8 / BLAS 64, independently of the action worker count. Each immutable edge records and binds these settings. No new segment-operator cache is introduced.

The target auditor returns 32 only for deficient energy-window coverage or the explicit source-prefix/target-terminal window exceptions. Other SHA, physical-model, H/C2 or structural failures remain hard errors. Completed source/target checkpoint files are never changed by the audit.

## Completed validation

Final actual N4 and N6 spectra at `.95`, all seven integer blocks, were supplied by the producer owner. The final postprocessing policy ran successfully for both sizes, followed by full current-sector KK, independent CSV/TOML replay and fresh half-sector measurement using the new normalization.

| Test | Selected sources | Independent algebra checks | T14 half/integer difference |
|---|---:|---:|---:|
| N4, g=.95 | 39 | 12602 | 1.9984e-15 |
| N6, g=.95 | 40 | 18735 | 1.1102e-15 |

N4 has only nine states in the full `(0,0),L1` space, demonstrating that the count is derived rather than fixed to 40 or the historical 41. All selected source states pass angular/energy-window coverage. The N4 test also exercises complete-Hilbert target frontiers.

The final receipts are `post_tests/audit_n4_complete.json`, `audit_n6_complete.json`, and `post_tests/N4_complete/results/final_summary.json`, `N6_complete/results/final_summary.json`. The raw half measurements are under `half_tests/N4_measured_v2` and `N6_measured_v2`. Intermediate roots lack the final producer or thread-policy provenance and are not used for final acceptance.

`post_tests_views.jl` passed twelve assertions, including cluster completion, insufficient frontier rejection, raw-payload/view identity separation, complete targets, rejection of an actual old-g N6 run and a synthetic old-g N12 header. `post_tests_negative.py` passed thirteen corruption cases: arbitrary finite J/T coefficients, old package/runner/g, falsely imported old states, wrong literal denominator, wrong signed rank1 convention, wrong new L0 payload SHA, wrong source count, corrupted K2, nonfinite Casimir and an old-g profile.

The final summary independently checks half CSV SHA, both fresh half payload SHAs using streaming reads, literal normalization, `sqrt(3)|M_J|/den`, `sqrt(2)|M_T|/den`, rank1 signed conjugacy, H/C residuals, source-run/package/runner/model identity, and the independent T14 component agreement. The scalar reverse amplitude is not separately exported by the pinned half runner; its reported rank0 gate is distinguished from independently replayed rank1 data. Raw estimates and projected evidence remain separate. Physical parity, repeated-irrep identification and CFT/continuum certification remain explicit limitations.

No cluster job was submitted by this implementation workstream. Production files are frozen at the hashes supplied to the parent; `post_tests_adapt.py` is only a guarded historical draft generator and is not a production stage.
