# Primary/descendant analysis of the Tcc outputs (`analysis/`, 2026-11-06)

Chinese version: [../zh/ANALYSIS.md](../zh/ANALYSIS.md). Commands: [analysis/README.md](../../analysis/README.md).

The KK step of Tcc (METHODS §7) gives, for every guarded eigenstate, the matrix elements M_ts of the lowering
generator to the states of neighbouring L. Which eigenstates are primaries, and which descendants, is decided
afterwards from these exported matrices. Three rules were developed between 2026-10-21 and 2026-11-06, in several
places and versions. This directory collects them **by rule**: one directory per rule, holding the final code, its
frozen rules and tests, and every later step that uses that rule.

## 1. The three rules

All three split the generator by the energy change ω = Δ_t − Δ_s into a lowering part K and a raising part P.
They first remove the equal-energy band |ω| ≤ atol, which is the angular momentum L^μ and commutes with D. The
primary criterion is κ = λ(K†K)/(2Δ̄), a small eigenvalue of K†K in a sector of fixed (SO(5) C₂, L, P).

| | Rule A — hard gate (`hardgate/`) | Rule B — linear weight (`n12_blind_weighted_kk/`) | Rule C — bounded switch (`n12_blind_switch_kk_v3/`) |
|---|---|---|---|
| K | K_ts = M_ts for ω < 0 | K_ts = (1 − ω)/2 · M_ts (arXiv:2611.03817 eq. (4.2)) | K_ts = f_w(ω) M_ts, f_w = clip((w − ω)/2w, 0, 1), w ∈ {0 (= A), 0.25, 0.5} |
| threshold | κ_c from the valley of the log₁₀ κ histogram of N6–10 (`blindpd/thresholds.py`): **κ_c = 0.04217** | fixed grid 0.01 / 0.03 (central) / 0.10 | the same κ_c = 0.04217; stability band = its valley bin [0.0316, 0.0562] |
| per-state decision | raw-level weight ≥ 0.90 in the low-κ subspace; descendant span option B up to level 7; tracking across N (jump ≤ 0.3) | weight ≥ 0.90: robust if both weighted variants reach it at 0.01, unsupported if both miss it at 0.10 | robust / sensitive / low over 3 methods × 3 thresholds |
| families | descendant span (`blindpd/descspan.py`, rules `docs/RULES_descendant_span_v1.md`) | — | `family/`: incoherent parent propagation of the K image; `family/coherent/`: signed P maps generate the descendant subspaces level by level, Löwdin decomposition per sector |
| sizes | N5–12 | N12 | N12 |
| status | formal result until 2026-11-11 (gate090, blindpd v0.5.1); since 2026-11-12 the **official result is its pure-blind run `pure_blind/official_R1`** (same rules, identical classes, tracks and 701/707 OPE curves) | reviewed, **superseded by C** (§3) | latest analysis, not yet unblinded |

**Pure-blind run of rule A (2026-11-12, `analysis/pure_blind/`).** blindpd v0.6.0_pureblind drops the multi-N production rows table `per_N_rows.csv` (CG from SO(5) group theory in `so5cg.py`, Z and regression rows from each N's own files), removes the comparison code and was run in an isolated session that never read published values. With the v0.5.1 rules (R1) it reproduces the N5–12 blind_v9 result exactly in every raw-level class, the 162 tracks, the final S3/S4 classes and 701 of 707 OPE curves; the other 6 curves change only because the group-theory CG table is more complete (35′ s0_s2 copies, two new curves into the 105). `so5cg.py` passed a second-party review. Details: `analysis/pure_blind/README.md`.

Rule C with w = 0 is rule A's split. Within the saved windows C is exact: a source is used only if every outgoing
frontier lies above Δ_s + 0.5, so every target outside the window has ω > w and f = 0. Rule B is not exact in
this sense; its Gram matrix is only a lower bound of the full-space one.

## 2. What each directory contains, and where it came from

### Rule A — `hardgate/` (blindpd v0.5.1)
| Part | Content | Source |
|---|---|---|
| `blindpd/`, `tests/`, `config/{blind_v7,descendant_span_v1,harden_v1}.json`, `docs/`, `cluster/`, `tools/ds_dryrun_report.py`, manifests | the frozen pipeline: spectrum and KK per block, threshold, raw-level classes, descendant span, tracking, exact OPE recontraction, harden checks, S3/S4 resolution; `python -m blindpd.formal` runs all of it | the blindpd v0.5.1 release (frozen 2026-11-02), unchanged (`CODE_MANIFEST_v0.5.1.sha256` still matches) |
| `config/blind_audit_v1.json`, `…_gate085.json` | the config of the formal N5–12 run (N12 = main chain 3889) and its 0.85-gate variant, as frozen | the N ≤ 12 audit of 2026-11-01 |
| `config/*.template.json` | the same two configs with the input roots replaced by `${AUDIT_INPUTS}`, `${PIPELINE_INPUTS}`, `${NLE10_RELEASE}`, `${XY_MISSING}`, `${REPO_ANALYSIS}`; `analysis/tools/localize.py` fills them | new |
| `tools/kappa_threshold.py` | the pre-registered κ_c from raw KK of N6–10. Rules C and φφJ read its output `threshold_from_raw.json` as a frozen input | the `threshold()` step of the N12 analysis of 2026-10-28, made a standalone tool |
| `channels/phiphiJ/` | N12 φφJ: φ and J chosen by quantum numbers and KK support before any contraction, two checkpoint routes (3663 forward, 6436 prelim81 projection), sensitivity to the gate, κ and the L2 prefix (81/54/27); `ADOPTED_VALUE.json` and the freeze of the adopted run | the N12 φφJ analysis of 2026-11-06; the four machine paths of `analyse.py` became arguments |
| `comparison/unblind.py` | comparison with the published tables (contains Table III values); run only on a frozen result | blindpd v0.5.1 |

Earlier versions (v0.3.x–v0.5.0) are not copied. v0.5.1 changed only the
code style: the gate090 outputs of v0.5.0 and v0.5.1 are byte-identical (`FROZEN_CODE_v0.5.1.json`).

### Rule B — `n12_blind_weighted_kk/` (v2, Codex)
`run.py` (freeze | run), `diagnose_transitions.py` (T-anchored transitions), `review_mixed_descendants.py` (family
review of the 2026-10-28 mixed states against rule A's N12 output), `protocol.md`, `freeze_v2.json`, `REPORT.md`,
`REVIEW.md` (the review of 2026-11-05), `audit/preflight/`. Source: the Codex branch `codex/n12-blind-weighted-kk` (2026-11-05).

### Rule C — `n12_blind_switch_kk_v3/`
| Step | Files | Output |
|---|---|---|
| split and primary candidates | `run.py`, `test_v3.py` (6 tests), `protocol.md`, `freeze.json`, `audit/preflight/` (first freeze, before the cross-Casimir check was made relative) | `results/{states,modes,sectors}.csv`, `anchors.json` |
| read-outs after the freeze | `summarize.py` (vs rule B), `spectrum.py` (levels, SO(5) irreps from s0_s{k} ⇔ λ₂ = k), `modes_readout.py` (47 concentrated + 13 dispersed directions), `charge_fit.py` (descriptive) | `levels.csv`, `mode_levels.csv`, `charge_fit.json` |
| incoherent family check | `family/{family.py, test_family.py, readout.py, protocol.md, freeze.json}` | `family/results/` |
| coherent family check | `family/coherent/{coherent.py, test_coherent.py, readout.py, protocol.md, freeze.json}`, `audit/preflight_probe/` | `family/coherent/results/` |
| reports | `REPORT.md`, `REVIEW.md`, `ANALYSIS_N12.md`, `family/REPORT.md`, `family/coherent/REPORT.md`, `HANDOFF_20261105.md` | — |

Source: the same branch, written 2026-11-05 (not committed there). The two directory names
of B and C are kept: `summarize.py` (frozen) reads B's results as `../n12_blind_weighted_kk/results`.

`results_receipts/` of B and C keep the receipts and summaries of the runs of 2026-11-05, so a rerun can be
compared without the result tables. The result tables themselves are not committed.

Machine paths: the frozen records named the absolute paths of the machine where they were frozen. Those roots are
replaced by tokens `${NAME}` (`analysis/tools/redact.py`), and `analysis/REDACTIONS.json` gives the SHA-256 of each
original and redacted file (18 files). With the private root file, `redact.py restore` rebuilds the originals byte
for byte, and the freeze checks run on that restored copy.

### Not included
- the N12 wrappers of 2026-10-25/28 (dual gate, main chain, latest): cluster fetch over ssh, workbooks, delivery checks and independent reviews of the
  v0.3.5 / v0.5.0 runs. Their only step that later work depends on is the κ threshold (`tools/kappa_threshold.py`).
  The formal N12 classification is part of the N5–12 gate090 run;
- the September 2026 Zhou-era blind trajectory and VST comparison, which predate Tcc and its KK step;
- the 2 %–10 % singular-value recount of the coherent family ranks (run interactively on 2026-11-05, not saved);
- all data. The inputs are the Tcc KK exports (`cluster/export_kk.jl`), the Stage B / OPE exports and the run
  physics tables; `paths.example.json` shows the keys of a paths file.

## 3. Results in brief

**Rule A, formal run gate090 (blind_audit_v1, 2026-11-01/02)**, primaries per N:

| N | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
|---|---|---|---|---|---|---|---|---|
| primary (+ primary_resolved) | 48 | 53 (+1) | 55 | 56 | 57 | 64 | 64 | 53 (+4) |
| descendant | 166 | 191 | 187 | 173 | 166 | 172 | 176 | 155 |
| levels | 292 | 382 | 391 | 369 | 349 | 336 | 329 | 264 |

The remaining levels are mixed or have only partial or no family coverage. The rule audit of 2026-11-02 found no
answer inside the decision rules. Some paper labels had been seen before the rules were frozen, so the paper must
not call this a "blind" or "pre-registered" analysis.

**Rule B** (N12, reviewed 2026-11-05): the implementation is correct (rerun byte-identical, independent recomputation
1.4e-14). The method has three problems:
1. The finite-size descendant gap ω ≈ 0.7–0.9 lets a primary's own P transitions leak into K, so T loses support at
   the 0.01 threshold.
2. K is unbounded and window dependent.
3. The statement "the hard cut is closer to the conformal algebra" compares unequal commutator checks and was
   withdrawn.

**Rule C** (N12):
- **Primary support:** the 192 eligible states give 47 robust, 2 sensitive and 143 low, identical for hard and both
  switch widths under 9 method × threshold combinations. The J and T anchors pass. T at Δ ≈ 3 is a check of the
  g tuning, not an independent test. The central low K†K subspace is 60-dimensional: 47 directions are concentrated
  on single raw levels and 13 are dispersed over 2–3 low levels.
- **Incoherent family check:** 47 primary / 76 robust descendant / 68 mixed. The descendant gaps per level are
  0.99, 2.03, 3.01, 4.18. The complete-slot count closes: 103 expected, 99.2 occupied. Closure requires counting
  the 13 dispersed directions as primaries.
- **Coherent family check:** the complete-slot rank is 103/103 with no deficit. Redundancy ≤ 0.021, forbidden
  slots ≤ 0.023. In the check region the residual is ≤ 0.078 and the inter-family cos² ≤ 0.016, so no primary is
  missed or counted twice. Per state: 47 P / 69 D / 40 mixed / 36 uncovered, all uncovered at Δ ≥ 5.08. All 62
  states that both family versions call D agree on family and level.

**N12 φφJ**: f = 0.7623487, λ_iso = 1.0781239. The two routes agree, and the value is unchanged under every
sensitivity variant (DATA.md, N12).

## 4. Regression of the repository copies (2026-11-06, local, Windows)

| Check | Result |
|---|---|
| blindpd tests (`test_units`, `test_harden`, `test_fixes_v041`, `test_descspan`, `test_regression_kk`) | all pass (KK regression: 44 channels, max rel. K² difference 4.1e-15) |
| A: `blindpd.formal` on the localized `blind_audit_v1` vs `gate090_v051` | 45 of 50 files byte-identical; the other 5 (`run/`, `harden/`, `resolve/` MANIFEST, `harden_config.json`, `harden/SUMMARY.json`) differ only in paths and dates; all 1447 input hashes equal |
| `tools/kappa_threshold.py` vs `threshold_from_raw.json` of 2026-10-28 | byte-identical (κ_c = 0.042169650342858224, 2851 modes) |
| B: `run.py`, `diagnose_transitions.py`, both reviews | 7 outputs byte-identical; the two review receipts differ only in the absolute paths they list (same hashes) |
| C: tests, `run.py` and the 4 read-outs, `family/`, `family/coherent/` | all tests pass; 11 + 10 + 10 result files byte-identical to 2026-11-05 |
| φφJ `analyse.py` (Python 3.14, Julia 1.11.7) | 13 decoded files and `STATE_SELECTION.json` byte-identical; `RESULT.json` equal except the paths of the 399 read files (same hashes); λ_iso = 1.078123899460343 |

## 5. Limits
- Rule A is the only rule run on N5–12. Rules B and C have been run only on N12, so there is no finite-size
  extrapolation for them.
- No rule has been unblinded against the literature labels in this repository. `comparison/unblind.py` is the tool
  for that, and it is to be used only as a separate step after freezing.
- Rule C misses the L = 4 blocks; states above Δ ≈ 5.8 are not covered.
- The rule-A config keys `L_max`, `null_singular_value` and `bin_width_log10` are partly hard-coded
  (RELEASE_v0.5.0 §3).
