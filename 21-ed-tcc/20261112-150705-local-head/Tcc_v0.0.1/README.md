# Tcc v0.3.1 — fuzzy-sphere SO(5) DQCP: one code for every N

Chinese version: [docs/zh/README.md](../../../25-ed-development/observables/fuzzysphere_template_src/docs/zh/README.md) · Methods: docs/en/METHODS.md（原路径 `docs/en/METHODS.md`） · Coupling tuning and computed data: [docs/en/DATA.md](../../../25-ed-development/observables/fuzzysphere_template_src/docs/en/DATA.md) · Data inventory: [docs/data/DATA_INVENTORY.md](../../../25-ed-development/observables/fuzzysphere_template_src/docs/data/DATA_INVENTORY.md) · Development log up to v0.3.0 (Chinese): [docs/DEVLOG_zh.md](../../../25-ed-development/observables/fuzzysphere_template_src/docs/DEVLOG_zh.md)

Tcc computes the spectrum, primary candidates (KK projection), OPE coefficients and parities of the SO(5) deconfined
critical point model on the fuzzy sphere, for any number of orbitals N. **There is one code path for all N.** The only
N-dependent branch of the physics is the sign of the C₂ cross-density term for odd and even N
(`src/so5_c2_density_phase.jl`). Choices that change only speed or memory are made from the size of the problem
(`src/resources.jl`, METHODS §2.5), never from N.

Up to v0.2.8 several calculations were done by separate scripts written for particular N (half-integer sector
continuation for N11, a memory-lean version for N12, full-Q contraction with a sector list for N12, …). v0.3.0 merges all of
them into the library; what differed between them (which sectors, which L, which Δ cut, how memory was managed) is now a
key of one TOML file. v0.3.1 (2026-11-06) also merges the Stage B scripts written after v0.3.0 for N12 L2. These are
partial-window checkpoints with resume (stageB-v2.1-lean), the cheap window certificate (stageB-v2.2-lean) and the
preliminary KK/OPE from a partial top window (stageB-v2.1-prelim81). All three are `[stageb]` keys now (§2, METHODS §11).

**Getting started.** `julia deps/setup_env.jl` builds the environment once (Julia 1.11; `deps/README.md`), then
`julia --project=env --threads=8 bin/tcc.jl configs/quickstart_N5.toml` runs the complete chain for N = 5 in a few
minutes. To learn, run and check the code with an AI coding agent (Claude Code, Codex, …), follow
docs/en/AI_GUIDE.md（原路径 `docs/en/AI_GUIDE.md`）; the agent's own instructions are in AGENTS.md（原路径 `AGENTS.md`）.

---

## 1. Code map

| File | Content |
|---|---|
| `src/model.jl`, `ph.jl`, `seglib.jl`, `exchange.jl` | model, segment spaces (direct / particle–hole half build), segment operator library, segment exchange X |
| `src/resources.jl` | v0.3.0: size-based defaults of `ph_half` and `residency` |
| `src/runner.jl`, `matvec.jl` | spectrum of (s_A, s_B, L) blocks, residency modes, H action kernels |
| `src/targets.jl`, `edges.jl`, `kkstage.jl`, `ZhouGenerator.jl`, `kk/KKProjection.jl` | KK target windows, edges, vacuum fit, K² classification |
| `src/tuning.jl` | coupling tuning F(g) = 0 |
| `src/ope.jl`, `ope3.jl` | pipeline OPE; three-point insertions and extended OPE |
| `src/parity.jl` | physical parity |
| `src/stageb.jl` | v0.3.0: Stage B — (½,½) and (1,1) sectors to the raw Δ cut, KK, full-Q OPE, raw targets; v0.3.1: extra-state window certificate, partial checkpoints, preliminary top window |
| `src/fullq.jl` | v0.3.0: full-Q OPE of the integer sectors |
| `src/post.jl` | v0.3.0: coverage, per-pair targets, ope3 and parity drivers (were `bench/` scripts) |
| `src/plan.jl` | v0.3.0: the plan (`[plan]`) and the step runner |
| `src/pipeline.jl` | pipeline stages, manifest, resumption, provenance |
| `bin/tcc.jl` | the single entry point |
| `bench/*_run.jl` | command-line forms of single steps (old command lines keep working) |
| `tools/ope3_parity_join.py` | parities of the φ×φ towers |
| `tools/data_inventory.jl` | v0.3.0: inventory of computed sectors and data from the run records |
| `configs/production/N05.toml … N12.toml` | the production calculations as plans; `inventory_index.toml`: production directories |
| `test/` | tests (§5) |
| `analysis/` | primary/descendant analyses of the KK output, one directory per rule (A hard gate — blindpd, N5–12; B linear weight; C bounded switch with family checks — N12) and the N12 φφJ channel; docs/en/ANALYSIS.md（原路径 `docs/en/ANALYSIS.md`） |

The directories `kk/` and `ope/` keep verbatim copies of the earlier production code (Zhou v0.0.5) from which `src/` was
ported; only `kk/KKProjection.jl` is included (by `src/kkstage.jl`), the rest are reference copies and are never run.

## 2. One file per calculation: the plan

```toml
[run]
N = 8
g = 0.8903705662882018
out = "results/main/N8"

[plan]
sectors = "all"            # or [[0,0],[0,1],[0,2]]: integer (sA,sB) pairs
lmax = 4                   # blocks L = 0..lmax (KK sources); KK target windows to L = lmax+1
delta_max = 6.2            # target windows complete up to the KK sources with Delta <= 6.2
half = true                # (1/2,1/2) sector in the pipeline OPE
steps = ["coverage", "ope3", "parity", "parity_join", "fullq", "stageb", "rawtarget"]

[spectrum]                 # windows (number of states per block / X sector)
nev = 80
[coverage]                 # grow windows until every block reaches Delta >= 6.0 (or is complete)
delta_cut = 6.0
kmax = 400
[targets]
initial_nev = 80
max_nev = 4000
[ope3]                     # see METHODS section 9
int_ranks = [1, 2, 3, 4]
half_lmax = 3
[fullq]                    # default: every pair of the run; rank_max = 4
[stageb]                   # sectors "half" = (1/2,1/2), "11" = (1,1)
sectors = ["half"]
lmax = 4                   # KK sources and OPE spins 0..4, raw windows 0..5
raw_delta_max = 6.8
```

```bash
julia --project=env --threads=64 bin/tcc.jl N08.toml            # all plan steps
julia --project=env --threads=64 bin/tcc.jl N08.toml stageb     # one step
```

* The plan expands into the pipeline keys (`spectrum.blocks` = sectors × L0..lmax in lexicographic order,
  `targets.source_delta_max`, `ope.half`); giving the same key twice with different values is an error.
  Files without `[plan]` are read exactly as before.
* **Steps**: `basis tune spectrum targets kk ope summary` (pipeline stages), `coverage`, `targets_pairs`
  (`[targets_pairs] pairs = [[a,b],…]`: target windows of some pairs, for several nodes in parallel), `ope3`, `parity`,
  `parity_join`, `fullq`, `stageb`, `rawtarget`. Output directories default to `<run.out>_<step>`
  (`<run.out>_stageb_<sector>`); `out = …` in a step's table overrides.
* Every step resumes from its checkpoints; every checkpoint is bound to its physical inputs (N, g, basis SHA, windows), so
  a restart never mixes data of different inputs. The pipeline refuses a run directory with other physics keys.
* **Record**: the pipeline stores the plan in `manifest.toml`; every other step writes `plan.toml` (plan, step options,
  code version and commit) into its output directory. `tools/data_inventory.jl` builds the data table from these records.

Calculations that were separate scripts are plans now, for example:

| Former script | Plan |
|---|---|
| `xy_half_extend.jl` (N5–10 half, N5–7 (1,1)) | `[stageb] sectors = ["half", "11"]`, `lmax = 4` |
| `xy_half_resume.jl` (N11 half, spin range 0–3) | `[stageb] lmax = 3` |
| `xy_half_lean.jl` (N12 half, parallel window jobs) | `[stageb] lmax = 1`, `step = "windows"`, `windows = [0, 1]` in one job, `[2]` in another, then `step = "all"` |
| `xy_half_lean.jl` stageB-v2.1-lean (partial checkpoints, `XY_STOP_AFTER_K`) | `[stageb] partial_checkpoints = true` (default), `stop_after_k = k` with `step = "windows"` |
| `xy_half_lean.jl` stageB-v2.2-lean (`XY_EXTRA_STATES`, `XY_COMPLEMENT_TOL`, `XY_FINAL_POLISH_TRIGGER`) | `[stageb] extra_states = 4`, `complement_tol = 1e-6`, `final_polish_trigger = 1e-9` (defaults); `0, 1e-10, 0` = the v0.3.0 / stageB-v2-lean certificate |
| `xy_half_prelim81.jl` (`XY_PRELIM_L2_PARTIAL`, `XY_PRELIM_COMPLEMENT`) | `[stageb] prelim_top_window = "<out>/windows/partial/L2_k081.ckpt"`, `prelim_complement = true` |
| `xy_half_rawtarget.jl` | step `rawtarget` (or `[stageb] rawtarget = true`) |
| `xy_full_sources.jl` / `…_sectors.jl` (N12: `TCC_XY_SECTORS`) | step `fullq`, `[fullq] sectors = [[0,1],[0,2],[0,0]]`, `rank_max = 3` |
| `bench/targets_run.jl` (per-pair target windows) | step `targets_pairs` |
| N12 KK edge fill, N11 targeted KK | `plan.sectors`, `kk.pairs`, `kk.lmax` of the pipeline |

## 3. Production calculations
`configs/production/N05.toml … N12.toml` restate what was computed for each N (sectors, L, windows, Δ cuts, post steps);
DATA.md §2 tabulates it and `docs/data/DATA_INVENTORY.md` gives every item with the file it comes from.
The production data themselves were produced by Tcc v0.2.7 and the original scripts (DATA.md §2.3); §6 shows that v0.3.0
reproduces them.

## 4. Resource switches
See METHODS §2.5: `basis.ph_half` (largest segment sector ≥ 2000 → PH half build), `spectrum.residency` (segment basis
> 16e9 bytes → `pair`), `threads.native_dim_max` (block dimension 2×10⁷), Stage B memory limit (85 % of the Slurm
allocation). With these rules every production run gets the choice it had. All can be set explicitly.

## 5. Tests

| Test | Checks |
|---|---|
| `test/regress.jl N out [golden]` | segment operators, spectra with and without X, residency modes, KK/Γ² edges, golden comparison |
| `test/t11_extend.jl`, `t12_gates.jl` | window extension; acceptance gates |
| `test/t13_ph.jl N out projectors` | PH half build spans the direct build's multiplet subspaces |
| `test/t14_v028.jl` | audit A3/A4: half-sector edge identity, upstream digests |
| `test/t15_stageb_restart.jl` | audit A2: Stage B restarts reuse windows, edges and projections; partly lost outputs are completed |
| `test/t17_stageb_v031.jl N out OLD_TREE` | v0.3.1 Stage B options against v0.3.0 (§6.1) |
| v0.3.0 regression (§6) | the whole chain against the production code |

## 6. Regression v0.3.0 against the production code
Decision of 2026-11-02: small-N regression only. The full production chain was run three times locally on each of N5 and N6
with the same inputs as the production runs (same g, windows, cuts, options):
* **ref**, **ref2**: the production code — Tcc v0.2.7 (`bench/coverage_run.jl`, `ope3_run.jl`, `parity_run.jl`) and the
  original scripts `xy_full_sources.jl` (7d131f7d), `xy_half_extend.jl` (53d551e2, sectors half and (1,1)),
  `xy_half_rawtarget.jl`, `xy_half_lean.jl` (`XY_MAX_KK_L = 3`, the N11/N12 route; only its `/proc` memory telemetry made portable);
* **new**: v0.3.0, one plan file, `bin/tcc.jl`, plus a second plan with `[stageb] lmax = 3`.

The production code is not bitwise reproducible across processes (threaded BLAS: last bits and therefore eigenvector signs
differ; ledger, Stage B lean regression of 2026-11-01). So **new** is judged against the spread of **ref** vs **ref2**:
numeric cells compared by magnitude, sign flips counted per column (allowed only for matrix elements and quantities that are
zero, such as C₂ of a singlet or K² of an exact primary), text cells exactly.

**N5**

| outputs | rows / values | production run twice: max abs. difference of magnitudes | production vs v0.3.0: same | text differences | sign flips (columns) |
|---|---|---|---|---|---|
| spectrum, coverage (`summary.tsv` energies/Δ/C₂; residual columns excluded) | 770 | 4.3e-14 (rel 3.7e-15) | 4.3e-14 (rel 3.9e-15) | 0 / 0 | C2 |
| KK projection (`projected_states`, `channel_coverage`, primaries) | 1286 | 1.8e-13 (rel 5.9e-12) | 1.5e-13 (rel 8.1e-12) | 0 / 0 | K2 |
| pipeline OPE, physics report | 48 | 1.7e-13 (rel 4.1e-12) | 6.8e-13 (rel 7.1e-12) | 0 / 0 | half_vs_integer_phi_energy_difference, ope.half_vs_integer_phi_energy_difference, signed_amplitude_arbitrary_phase |
| ope3 (all tables) | 781 | 2.6e-12 (rel 1.7e-11) | 9.9e-12 (rel 1.2e-11) | 0 / 0 | gates.QG_vacuum_forbidden, gates.T14_spin0_integer_vs_half, gates.T14_spin2_integer_vs_half, matrix_element, value |
| parity (states, KK modes) and φφ-tower join | 2445 | 1.8e-13 (rel 1.7e-11) | 1.5e-13 (rel 1.2e-11) | 0 / 0 | C2, K2 |
| full-Q integer sectors | 1644 | 8.6e-14 (rel 6.1e-12) | 6.9e-14 (rel 7.6e-12) | 0 / 0 | Z_K2, me_1, me_2 |
| Stage B (½,½), spins 0–4 | 1359 | 9.1e-14 (rel 2.0e-11) | 1.4e-13 (rel 1.1e-11) | 0 / 0 | me_1, me_2 |
| Stage B (1,1), spins 0–4 | 695 | 6.1e-14 (rel 8.1e-12) | 7.2e-14 (rel 1.6e-11) | 0 / 0 | me_1, me_2 |
| Stage B (½,½), spins 0–3 (N11/N12 route) | 1614 | 8.1e-14 (rel 2.0e-11) | 1.3e-13 (rel 1.1e-11) | 0 / 0 | me_1, me_2 |
| raw targets (15 binary edges) | 13260 | 1.7e-13 (rel 4.2e-11) | 9.4e-14 (rel 5.6e-11) | 0 / 0 | element |

**N6**

| outputs | rows / values | production run twice: max abs. difference of magnitudes | production vs v0.3.0: same | text differences | sign flips (columns) |
|---|---|---|---|---|---|
| spectrum, coverage (`summary.tsv` energies/Δ/C₂; residual columns excluded) | 1521 | 1.8e-12 (rel 1.8e-13) | 5.2e-13 (rel 1.2e-13) | 0 / 0 | C2 |
| KK projection (`projected_states`, `channel_coverage`, primaries) | 1906 | 1.7e-12 (rel 3.6e-11) | 1.6e-12 (rel 4.2e-11) | 0 / 0 | K2 |
| pipeline OPE, physics report | 75 | 1.1e-12 (rel 2.5e-09) | 9.7e-13 (rel 5.4e-09) | 0 / 0 | half_vs_integer_phi_energy_difference, ope.half_vs_integer_phi_energy_difference, signed_amplitude_arbitrary_phase |
| ope3 (all tables) | 1049 | 9.5e-12 (rel 9.2e-11) | 1.9e-11 (rel 2.8e-10) | 0 / 0 | gates.T14_spin0_integer_vs_half, gates.T14_spin2_integer_vs_half, matrix_element, value |
| parity (states, KK modes) and φφ-tower join | 4402 | 1.8e-12 (rel 3.1e-11) | 1.6e-12 (rel 2.8e-10) | 0 / 0 | C2, K2 |
| full-Q integer sectors | 2386 | 1.5e-13 (rel 5.4e-11) | 1.7e-13 (rel 1.2e-10) | 0 / 0 | Z_K2, me_1, me_2 |
| Stage B (½,½), spins 0–4 | 1874 | 6.3e-12 (rel 1.0e-09) | 1.7e-12 (rel 1.7e-10) | 0 / 0 | K2, Z_K2, me_1, me_2 |
| Stage B (1,1), spins 0–4 | 1259 | 1.9e-11 (rel 2.7e-10) | 1.8e-11 (rel 1.4e-10) | 0 / 0 | K2, Z_K2, me_1, me_2 |
| Stage B (½,½), spins 0–3 (N11/N12 route) | 2263 | 6.3e-12 (rel 4.1e-10) | 1.9e-12 (rel 2.3e-10) | 0 / 0 | K2, Z_K2, me_1, me_2 |
| raw targets (15 binary edges) | 21210 | 1.3e-12 (rel 1.9e-09) | 1.3e-13 (rel 2.3e-10) | 0 / 0 | element |

**Conclusion.** In every output group of both N the differences between production and v0.3.0 are of the same size as
between two runs of the production code itself (absolute ≤ 2e-11, relative ≤ 3e-10 away from zero, ≤ 6e-9 for the smallest
OPE quantities in both comparisons); row counts are equal, no text cell differs, and sign flips occur only in matrix elements
(eigenvector sign) and in quantities that vanish (C₂ of singlets, K² of exact primaries, gate values that must be zero).
One diagnostic column is excluded: `source_support_count` of full-Q (number of exactly nonzero coefficients of a KK mode),
which depends on whether an entry is 0 or ~1e-17 and differs already between the two production runs (1 vs 5).
v0.3.0 identity strings (SHA, binding, paths, code versions) differ from the scripts' by construction and are not compared.

The comparison script and the full per-file results are in `test/regression_v030/`.

### 6.1 v0.3.1 Stage B options against v0.3.0 (2026-11-06)
`test/t17_stageb_v031.jl 6 out OLD_TREE` (local, 8 threads, N = 6, g = 0.95, half sector, lmax = 2, raw L0–3; L1 has
D = 508, so the windows go through Lanczos). The numbers are the largest |abs − abs| / max(1, |x|) over all non-SHA
cells of the four exports:

| comparison | raw_spectrum | projected_catalog, xy_blocks_raw | kk_coverage | result |
|---|---|---|---|---|
| v0.3.0 vs v0.3.0 (noise floor: threaded summation order) | 0 | 4.9e-13 | 0 | — |
| A: legacy keys (`extra_states = 0`, `complement_tol = 1e-10`, `final_polish_trigger = 0`) vs v0.3.0 | 0 | 6.3e-13 | 0 | pass (same windows; ≤ 10× noise) |
| B: defaults vs v0.3.0 | 3.3e-15 | 3.1e-12 | 0 | pass (≤ 1e-7); every window certified by `extra_states` |
| C: `stop_after_k = 1` then rerun vs B | 0 | 3.3e-13 | 0 | pass: clean stop at L0, resumed from the partial window, partials removed |
| D: partial top window (L3, 24 states, frontier Δ 5.0) vs B | — | φ–J control and φ→J element identical | — | pass: status preliminary, 117 KK sources dropped, complement check of the partial passes |

The lean scripts themselves were regressed on the cluster with N8 before production use (R2 = job 6193 for v2.1, R3 =
job 6649 for v2.2.1, 6435 for prelim81; ledger). v0.3.1 itself has not been deployed to the cluster.

## 7. Contributors
The repository owner ([dantengs](https://github.com/dantengs)); Claude Code ([claude](https://github.com/claude)), who wrote
Tcc v0.0.1–v0.3.0; Codex ([chatgpt-codex-connector[bot]](https://github.com/apps/chatgpt-codex-connector)), who wrote the
Zhou v0.0.x code from which Tcc was derived. Details: [AUTHORS.md](AUTHORS.md).
