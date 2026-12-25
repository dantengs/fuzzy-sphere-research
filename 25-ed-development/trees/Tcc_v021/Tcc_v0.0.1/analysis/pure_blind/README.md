# pure_blind/ — rule A on a pure-blind data path, N5–12 (2026-11-12, official result)

中文说明见文末。

**Status.** Since 2026-11-12 the official primary/descendant result of the project is `official_R1/` (FREEZE sha256
`e11b0199…`). It was produced in an isolated session that never read published values, earlier results or
`hardgate/comparison/`. `hardgate/` (blindpd v0.5.1, blind_v9 inputs) is kept as the bit-for-bit cross-check.

## What changed with respect to `hardgate/` (blindpd v0.5.1)

| Item | v0.5.1 | v0.6.0_pureblind |
|---|---|---|
| CG, Z, regression rows | read from the multi-N production rows table `per_N_rows.csv` (which also carries published comparison columns) | CG from SO(5) ⊃ SO(4) group theory (`blindpd/so5cg.py`); c_l = √((2l+1)!!/l!); Z from each N's `ope3.toml` (whitelisted fields); regression rows from each N's own `xy_blocks_raw.csv` |
| Comparison code | `comparison/unblind.py` in the tree | removed (not copied) |
| Rules | R1 = v0.5.1 rules unchanged | R0 = rules closest to before the first unblinding (reference), R1 = v0.5.1 rules (official) |
| N12 half sector | — | included (KK sources L0–1, raw windows L0–2) |

## Layout

| Path | Content |
|---|---|
| `blindpd_v0.6.0_pureblind/` | the frozen code (tests in `tests/`, `test_so5cg.py` has 77 checks) |
| `config/`, `scripts/`, `step0/`, `step1/consistency.csv`, `step2/kappa.json` | run configs, driver scripts, v0.1 rule comparison, re-export consistency table (80/80 equal), κ = 0.04216965 |
| `FREEZE.json`, `RESULT.md` | freeze of code, configs, inputs and the 75 outputs; the run report (Chinese) |
| `official_R1/` | the official tables: `run_primary_tracks.csv` (162 tracks), `run_ope_curves.csv` (709 curves), `run_raw_levels_classified.csv`, `run_primaries_per_N.csv`, `run_stageB_primaries.csv`, `run_gates.json`, `run_cg_table.csv`, `resolve_S4_levels_final.csv`, manifests and summaries |
| `reviews/T20_vs_blind_v9/` | comparison with `hardgate/` on blind_v9 inputs |
| `reviews/so5cg_review/` | second-party review of `so5cg.py` |
| `channels/phiphiT/` | φφT convention alignment (ledger T07) |
| `bootstrap_conversion/` | FS → autoboot conversion table (ledger T08) |

Large inputs (KK/OPE exports, ~170 MB) and re-export work files are not in the repository; their SHA-256 are in
`FREEZE.json`. Machine paths are replaced by `${NAME}` tokens as in the rest of `analysis/` (`REDACTIONS.json`
in this directory; restore with `../tools/redact.py restore`).

## Comparison with blind_v9 (`reviews/T20_vs_blind_v9/README.md`)

- **Identical:** raw-level classes (2712 integer + 2698 Stage-B levels), the 162 primary tracks, the final
  S3/S4 classes, and 701 of 707 OPE curves.
- **The 6 remaining curves differ only because the group-theory CG table is more complete than `per_N_rows`:**
  - four 35′ singlet-insertion curves use the s0_s2 copy, and one of them gains its N12 point;
  - two new curves into the 105 representation.
- **R0 rules:** 67 small-N level labels change; tracks and OPE are unchanged.
- **Conversion table:** the FS→bootstrap table from R1 equals the blind_v9 table to ≤ 6e-12.
- **so5cg.py review:**
  - the 74 CG entries supported in both tables agree to ≤ 4.8e-13, and all 13 signed ones have the same sign;
  - the 3 new values pass completeness sum rules.

## Limits

- "Process-blind": the rule code after v0.1 was revised after the first unblinding and v0.1's run code no longer
  exists (`step0/V01_COMPARISON.md`).
- C₂ = 15, 20 targets get no CG (two candidate irreps), a conservative choice.
- Signed tensor insertions assume orientation +t0, which matches the production convention: the 13 signed
  entries carry the same signs.

---

**中文：**
- 2026-11-12 起，本项目的正式初级/后代结果是 `official_R1/`，由一个从未读过论文数值、旧结果或 `hardgate/comparison/` 的独立会话生成。
- 与 `hardgate/`（v0.5.1，blind_v9 输入）相比：谱分类、162 条轨迹、最终类别和 701/707 条 OPE 曲线逐位相同。其余 6 条的差别都来自群论 CG 比 `per_N_rows` 更完整。
- `so5cg.py` 已经过第二方复核（`reviews/so5cg_review/`）。
- 对外应写“流程盲”。
