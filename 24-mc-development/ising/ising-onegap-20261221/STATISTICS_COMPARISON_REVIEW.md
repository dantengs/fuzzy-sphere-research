# Independent statistical review and completed comparator source

**Disposition — READY_FOR_INDEPENDENT_SOURCE_REVIEW. Numerical execution remains unauthorized.**

Initial exposure declaration — CLEAN. Final exposure declaration — CLEAN. This continuation retained the original isolated context. No empirical Ising MC/ED outcomes, expected energies or gaps, empirical error magnitudes, outcome trends, prior result reviews or imported memory were exposed. No numerical imports, scientific functions, tests, data access, remote access or job submissions occurred. No subagents were used.

## 1. Frozen source scope

- Coordination `USER_SCOPE.md` and `ONEGAP_CONTRACT.md`.
- MC `38209b06258dd66a9fd498a7298ffaf11b2af478`, `experiments/ising_mc_benchmark/ONEGAP_PLAN.md`, directly inspected at that exact commit. Plan blob `f1db5ccf67e7ee854aacee3f5b99a4870feef1a6`.
- MC `onegap.py`, `ground.py`, `estimates.py` and `ONEGAP_CONTRACT.md` were directly inspected at `bc611433aa2ec96c8db8f432620421dce337db6b`. Their unchanged identity through the plan-only revisions is supplied by the coordinator. The intervening dependency-only revision was `7035f5d77b0dff7b630ae0eedf4586d462e0dd16`.
- ED `4b38d211788554bb598158ecfc089fcd439865bc`, `experiments/ising_fuzzified_benchmark/onegap.jl`, directly inspected at that exact commit. Source blob `696aa46ccc0ee64b0c881f5dc764a7ea5d7854d4`.
- `ED_REFERENCE_SCHEMA.md`, directly read. Coordinator-supplied SHA-256 `8315dab005f543e5b20d9c14bc12eeca8f8c0703b8da192ef57ddb638b61ffd6`.
- Shared contract digest in the ED source and schema is `A44F2D47D6242FB23070F7E46E8E5BF1A17552641E7C59B4B43CCE2A8C47327A`. The previously confirmed newline-only difference between shared and Git contract copies is immaterial to the scientific definition.

The exact committed plan and ED source were read through their Git objects after direct `git show` was unavailable. The object streams were checked for decompression integrity. No outcome directories, other reviewers' files or event bodies were examined.

**B1–B4 are resolved at the scientific source-plan level.** No remaining contradiction between the inspected plan and reference schema requires an invented comparator threshold. The outstanding gate is independent review of the exact comparator artifact.

## 2. Statistical review and implementation

### Correlated estimation

`onegap.py:46–65,95–110,133–146`, `ground.py:111–138`, `estimates.py:8–17` and amended plan lines 52–89 define the retained records and error estimation.

For each trial, estimate E = mean(Re n)/mean(Re z). Delete the same contiguous block from numerator and denominator and recompute the ratio. For B blocks and deleted estimates t_i with mean m, use variance (B−1)/B times Σ(t_i−m)², bias (B−1)(m−t), and maximum deletion displacement max|t_i−t|. Keep the full ratio. Apply the same jackknife to the mean real phase.

The comparator independently rebuilds all estimates from the raw scalar sequences. No producer summary or producer statistical module is used. It computes the prescribed biased autocorrelation directly through lagged scalar products, with the quarter-length cutoff, initial positive pairs, minimum inefficiency one, and zero ESS for constant or unresolved series. The independent reviewer should examine sensitivity of numerical truncation near a zero autocorrelation pair because the production implementation uses FFT arithmetic.

Independent even and odd streams justify quadrature for the gap. Independent stage streams justify quadrature for stage differences. The adjacent half-chain check remains diagnostic. Repeated comparisons sharing streams or references are correlated.

### B4 — trial validity

Amended `ONEGAP_PLAN.md:59–89` resolves the prior ambiguity. The implementation requires complete ordered rows, finite fields, valid acceptance fractions and retained mean acceptance in [0.05,0.995]. It uses main [0,512), short [0,512), first [0,256) and last [256,512), with block lengths 32,16,32,32 respectively.

Require positive full and deleted real denominators, finite estimates and positive energy SE in all four windows. Require main ESS at least 64 for log modulus, real phase and Re n−E Re z. Zero variance and unresolved positive-pair tails fail. No structural exception is allowed.

Main real phase must exceed five phase SE. The main/short energy SE ratio must lie in [0.5,2]. Main absolute energy bias and maximum deletion displacement are limited to 0.5 and 2 main energy SE respectively. First versus last energy and phase use four quadrature SE. Imaginary phase and numerator use the retained mean and sample SD of 16 block means divided by four. A zero-SE diagnostic contrast requires exact equality. No variance floor or extra gap jackknife is introduced.

### B1 — reference interface and propagation

Amended plan lines 91–111, `onegap.jl:42–59,69–105,108–156` and `ED_REFERENCE_SCHEMA.md` specify the reference. The amended finite row contains 13 fields including explicitly emitted absolute numerical uncertainty estimates for the two energies and their gap.

For each observable q, compute signed residual r = MCβ−EDβ and require |r| ≤ 4s + uβ. Report p = EDβ−ED∞, up = uβ + u∞ and P = |p| + up. At beta 2, projection adequacy requires |p| ≤ sfine + up for each observable. Report MCfine−ED∞ with sfine and u∞ separately.

ED component uncertainties are added for the gap. Finite and asymptotic uncertainties are added for differences. These uncertainty estimates are conditional first-order numerical estimates in absolute energy units. They are neither MC statistical SE nor certified error bounds. Relative vector discrepancies are never substituted for missing absolute uncertainties.

The comparator checks the ordered ED records, pins, fixed metadata, dimensions, support flags, assembly and eigensystem criteria, redundant differences and uncertainty sums. The arithmetic checks use equality for redundant binary64 sums and differences emitted by the pinned Julia producer. Repeated asymptotic records must agree. There is no tolerance selected from future data. CSV rows are retained in the sealed table even when the record set is invalid, including exact support labels and failure messages. Invalid or incomplete references cannot pass a comparison.

### B3 — step sensitivity

Amended plan lines 134–146 prescribe d = MCfine−MClong, sd = hypot(sfine,slong), A = |d|+4sd. The compatibility gate is |d| ≤ 4sd. The signed difference, combined uncertainty and sensitivity are reported for each observable.

A is a sensitivity measure. Two time steps establish neither convergence order nor a residual-bias bound. In the separate conditional scenario only, assume that halving dt at beta 2 at least halves the absolute discretization bias for each observable including the gap itself. Under this unverified assumption use S=A. There is no extrapolation or fitted factor.

### B2 — distinct final conclusions

Amended plan lines 148–167 determine the reporting decisions.

- ED positivity requires complete supported references and ΔED,∞−u∞,gap > 0.
- Finite-setting MC positivity requires valid fine diagnostics and Δfine−4sfine,gap > 0. This describes the simulated setting.
- Projection adequacy and step compatibility are reported separately.
- Conditional projected MC positivity requires every stage and diagnostic to pass, adequate projection, ED positivity and, for each q, |MCfine−ED∞| ≤ 4sfine + u∞ + P + S. The conditional lower limit L = Δfine−4sfine,gap−Pgap−Sgap must be positive. Its components are retained.
- Unconditional projected MC resolution remains `INSUFFICIENT_SYSTEMATIC_CONTROL`. The conditional scenario cannot change that status.

Nonpositive limits are reported as unresolved for their respective screens. Four-SE screens do not establish simultaneous coverage. A single chain per trial does not establish convergence. Available signed estimates and limitations remain reportable even when positivity is unresolved.

## 3. Stage permissions

Amended plan lines 23–48 and 113–132 establish the schedule below. Each transition requires a locked PASS and separate coordinator authorization.

| Stage | Beta | dt | Discard | Keep per trial | Maximum permission |
|---|---:|---:|---:|---:|---|
| Precheck | — | — | — | — | Pilot only |
| Pilot | 0.5 | 0.025 | 64 | 512 | Warm only |
| Warm | 0.5 | 0.025 | 128 | 512 | Middle only |
| Middle | 1 | 0.025 | 128 | 512 | Long only |
| Long | 2 | 0.025 | 128 | 512 | Fine only |
| Fine | 2 | 0.0125 | 128 | 512 | Final assessment only |

Each sampling stage requires both trial diagnostics and all three equal-beta reference comparisons. Warm additionally checks pilot versus warm within four combined SE. Middle minus warm and long minus middle are reported without trend gates. Fine additionally requires coarse/fine compatibility for all three observables.

Pilot positivity, projection adequacy and residual step control are not progression gates. Failure stops progression for diagnosis. No automatic sample extension, additional chains, extra couplings, enlarged system, third time step, second gap or historical verdict change is authorized.

## 4. Exact operational interface

### Runtime and CLI

ROOT alone executes on an approved ResearchCluster `epyc9755` compute allocation with Python 3.9.25, NumPy 2.0.2 and SciPy 1.13.1. Use the plan's single-thread environment and sealed streams. The comparator source must be independently reviewed before any numerical invocation.

`python -B compare_onegap.py --through STAGE --inputs INPUT_ROOT --precheck PRECHECK_JSON --out NEW_OUTPUT_DIRECTORY`

`STAGE` is exactly one of `precheck`, `pilot`, `warm`, `middle`, `long`, `fine`. The output directory must be new. A request processes only the corresponding stage prefix. It never invokes any sampler or ED producer.

### Sealed input paths

- `INPUT_ROOT/mc/STAGE/even.jsonl`
- `INPUT_ROOT/mc/STAGE/odd.jsonl`
- `INPUT_ROOT/ed/0.5/reference.csv`
- `INPUT_ROOT/ed/1/reference.csv`
- `INPUT_ROOT/ed/2/reference.csv`

Pilot and warm share the same continuous beta 0.5 file. Long and fine share the same continuous beta 2 file. Only required files in the authorized prefix are read. An unauthorized or unverified attempt is not opened.

MC warmup rows are `[sweep,accepted_fraction]`. Retained rows are `[sweep,accepted_fraction,Re_z,Im_z,Re_n,Im_n,log_abs_D]`. Sweep indices must be contiguous from negative discard through 511. No production summary values are inputs.

The ED headerless CSV is exactly the following pinned interface.

```
meta,source,contract_sha256,julia,fuzzified,stage,N,Ne,h,V0,V1,absolute_total,D,sum_Di_over_sqrt5,half_beta
assembly,odd_dimension,max_sign_error,max_asymmetry,max_commutator
global,energy,dimension,multiplicity,width,separation,residual,orth,eta,weight,low,high,state
odd,energy,dimension,multiplicity,width,separation,residual,orth,eta,weight,low,high,state
gap,odd_minus_global,eta_sum
finite,beta,theta,Zeven,Eeven,reven,Zodd,Eodd,rodd,odd_minus_even,u_beta_even,u_beta_odd,u_beta_gap
complete
```

A failure record anywhere, non-supported target, malformed or missing row or invalid required field invalidates the reference. Positive infinity is permitted only for separation with no external level. The `check,pass` preflight file is not a science reference.

### Operational precheck JSON

ROOT supplies a result-free UTF-8 JSON object. The following template shows one pilot entry. Replace the comparator digest with the actual lowercase SHA-256 of the independently reviewed file bytes. For `--through precheck`, use an empty `stages` object. For a sampling stage include an entry for every authorized stage through the requested prefix.

```json
{
  "schema": "onegap-precheck-v1",
  "mc_pin": "38209b06258dd66a9fd498a7298ffaf11b2af478",
  "ed_pin": "4b38d211788554bb598158ecfc089fcd439865bc",
  "contract": "A44F2D47D6242FB23070F7E46E8E5BF1A17552641E7C59B4B43CCE2A8C47327A",
  "ed_schema_sha256": "8315dab005f543e5b20d9c14bc12eeca8f8c0703b8da192ef57ddb638b61ffd6",
  "comparator_sha256": "<lowercase SHA-256 of the exact independently approved comparator bytes>",
  "source_reviews_passed": true,
  "comparator_review_passed": true,
  "inputs_locked": true,
  "epyc9755_confirmed": true,
  "mc_check": {
    "clean_exit": true,
    "all_tests_run": true,
    "no_skips": true,
    "no_warnings": true,
    "passed": true
  },
  "ed_check": {
    "clean_exit": true,
    "no_warnings": true,
    "assembly_passed": true,
    "trials_passed": true,
    "passed": true
  },
  "stages": {
    "pilot": {
      "stage": "pilot",
      "stream": 1,
      "beta": 0.5,
      "dt": 0.025,
      "discard": 64,
      "keep": 512,
      "ed_beta": "0.5",
      "mc_pin": "38209b06258dd66a9fd498a7298ffaf11b2af478",
      "ed_pin": "4b38d211788554bb598158ecfc089fcd439865bc",
      "authorized": true,
      "mc_locked": true,
      "ed_locked": true,
      "inputs_verified": true,
      "stage_metadata_verified": true,
      "trial_metadata_verified": true,
      "mc_clean_exit": true,
      "ed_clean_exit": true,
      "no_warnings": true
    }
  }
}
```

The stage-specific metadata is fixed as follows.

| Key | stream | beta | dt | discard | keep | ed_beta string |
|---|---:|---:|---:|---:|---:|---|
| pilot | 1 | 0.5 | 0.025 | 64 | 512 | `0.5` |
| warm | 2 | 0.5 | 0.025 | 128 | 512 | `0.5` |
| middle | 3 | 1 | 0.025 | 128 | 512 | `1` |
| long | 4 | 2 | 0.025 | 128 | 512 | `2` |
| fine | 5 | 2 | 0.0125 | 128 | 512 | `2` |

All flags must be actual JSON booleans from operational records. A missing or false requirement prevents progression. The template is not an assertion that any check has already passed.

`source_reviews_passed` covers applicable MC and ED reviews. `comparator_review_passed` covers the exact comparator digest approved by the different reviewer. The program computes its own digest and compares it to the external attestation. This avoids modifying reviewed source to enable execution. ROOT must retain the external review record and may not self-authorize the comparator.

`inputs_locked` confirms applicable sources, precheck records and attempts have been locked. `authorized` confirms the requested stage was separately approved after its prerequisites. `mc_locked` and `ed_locked` confirm the selected attempt files are sealed. `inputs_verified` covers the recorded file hashes, source/attempt association, actual run environment and absence of pooling. `stage_metadata_verified` covers the launch identity, stream, beta, dt, discard and keep. `trial_metadata_verified` covers even/odd file identity and the prescribed trial IDs and PCG64 initialization. The raw scalar sequences do not contain these provenance fields. These are explicit external operational attestations rather than inferred scientific evidence.

Clean-exit, warning and skip fields must come from actual coordinator records. A failed but authorized and locked attempt can retain available scalar and CSV evidence for sealed reporting. Unverified or unauthorized inputs are not opened. No field requires revealing scientific observations to the comparison author.

## 5. Output and release

`comparison.json` is the sealed detailed table. It contains all five stage entries and all three observable slots per stage, two trial slots, diagnostics, windows, thresholds, signed estimates, uncertainty components, ED CSV evidence, reference differences, stage changes and final qualification when requested. Invalid references retain their original CSV records and error messages. Missing or undefined quantities use null and associated reasons. Stages beyond the requested prefix receive `NOT_YET_AUTHORIZED`. A stage within the requested prefix whose prerequisite failed receives `BLOCKED_PREREQUISITE`.

`status.json` contains operational decisions only, including `PASS`, `FAIL`, `BLOCKED_PREREQUISITE`, `NOT_YET_AUTHORIZED`, the next eligible permission, and final-assessment availability. It does not expose measured quantities or positivity decisions. Preserve the detailed table under seal until authorized release.

An eligible prefix returns exit code zero. Failed progression returns one. A fine-stage screening PASS permits final reporting even if physical positivity is unresolved. Neither outcome authorizes additional sampling.

## 6. Remaining review and verification

The source is ready for the different CLEAN reviewer. The operator must save the literal artifact, compute its byte digest and obtain review of that exact source before any numerical invocation. This export does not itself establish the final saved-file digest or independent approval. No source edit is needed to enable a reviewed version because the runtime review gate uses the externally approved digest.

The independent reviewer should check the final ED parser, partial-failure retention, metadata attestations, four-window jackknife and ESS reconstruction, stage-prefix isolation, zero-SE handling, conditional versus unconditional labels and self-digest gate. Numerical synthetic and schema smoke tests must occur later on authorized `epyc9755` compute nodes. Suggested cases include paired numerator/denominator deletion, constant series, unresolved ESS tails, missing sweeps, wrong pins, failed support records, uncertainty-sum inconsistency, repeated-reference inconsistency, precheck failure, blocked successors and compatibility without positive-gap resolution.

No AST execution or numerical tests were performed on this exported source. The sealed-data comparison has not occurred. The only permitted next step under this review is independent inspection of the exact saved comparator and reviewer-approved preparation of subsequent compute-node checks.