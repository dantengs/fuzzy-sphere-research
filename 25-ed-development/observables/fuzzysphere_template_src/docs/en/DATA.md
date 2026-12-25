# Coupling tuning and the data that were computed (N = 5–12)

Chinese version: [../zh/DATA.md](../zh/DATA.md). Methods: [METHODS.md](METHODS.md).
The per-N tables in §2 summarise [`docs/data/DATA_INVENTORY.md`](../data/DATA_INVENTORY.md), which `tools/data_inventory.jl`
generated on 2026-11-02 from the records the production runs wrote themselves (run configurations, manifests, coverage,
KK and parity tables, Stage B / full-Q / raw-target manifests) — nothing in it is copied by hand. The input of the
generator, with every production directory and the job numbers of the ledger, is `configs/production/inventory_index.toml`.
`configs/production/N05.toml … N12.toml` restate each calculation in the v0.3.0 plan format.

---

## 1. Coupling tuning

### 1.1 Criterion
The model has one free coupling g (H = H_den − g H_pair). At each N it is fixed by requiring that the finite-size spectrum
reproduces the conformal ratio of the two conserved operators that must exist at the transition: the SO(5) current J
(Δ_J = 2, spin 1, the lowest C₂ = 3 state of (0,1) L1) and the stress tensor T (Δ_T = 3, spin 2, the lowest C₂ = 0
state of (0,0) L2). Measuring energies from the ground state E₀ ((0,0) L0, C₂ = 0, X = +1) and fixing the scale by Δ_J = 2,

  F(g) = 2(E_T − E₀)/(E_J − E₀) − 3 = Δ_T − 3,

and g* is the root F(g*) = 0. The criterion uses only the spectrum of the model itself (the form of the condition follows
the method of arXiv:2306.16435). It is a finite-N matching; it does not claim that g* is a critical point.

### 1.2 Algorithm (`src/tuning.jl`, METHODS §4)
At each trial g the three anchor states are solved and gated; points at start ± 0.005, ± 0.015, ± 0.035, ± 0.075 and the
ends of [0.90, 1.12] are added until F changes sign; a guarded secant (bisection if degenerate) narrows the bracket; the
search stops when |F| ≤ ftol = 1e-5 **and** the bracket is narrower than xtol = 1e-4 (two points at ±0.49 xtol around the
best point if needed). The selected point must have anchor overlaps ≥ 0.95 with its neighbour (continuity) and an
independent solve with other seeds must give |F| ≤ ftol again, with energies equal to 1e-7. The starting value only
decides from which side the bracket is approached; any start inside the search range gives a root within the final bracket.

### 1.3 Values

| N | g* | F(g*) | bracket | points | start | record (code) |
|---|---|---|---|---|---|---|
| 5 | 0.8642902899515241 | −3.5e-7 | width 4.9e-5 | 11 | 0.9 | `results/cov_v0114/N5/tune` (Tcc v0.1.14) |
| 6 | 0.8614354464649371 | −1.4e-6 | width 4.9e-5 | 11 | 0.9 | `cov_v0114/N6/tune` (v0.1.14) |
| 7 | 0.8715829719358338 | −1.6e-7 | width 4.9e-5 | 9 | 0.9 | `cov_v0114/N7/tune` (v0.1.14) |
| 8 | 0.8903705662882018 | −7.3e-6 | width 4.9e-5 | 6 | 0.9 | `cov_v0114/N8/tune` (v0.1.14) |
| 9 | 0.9149510000000001 | +6.8e-6 | [0.914951, 0.915] | 6 | 0.9 | `cov_v0114/N9/tune` (`selected_g.toml`: v0.1.14) |
| 10 | 0.9437 | −2.3e-6 | [0.943651, 0.9437] | — | 0.9437 | job 3068 (Zhou v0.0.4) and Tcc v0.1.12/13 `hiscalar_3334/N10/tune`; root 0.943691 |
| 11 | 0.9753477137817606 | +2.4e-6 | not recorded | — | not recorded | Zhou v0.0.3 scan, `approved_gstar.toml` |
| 12 | 1.0092383457693275 | −4.0e-6 | [1.0091893, 1.0092383] | — | ≈ 0.94, upward | Zhou v0.0.5 `N12_scan/selected_g.json`; continuity overlap ≥ 0.99999999988 |

F in the table is the value recomputed in each production run with its final windows (`physics_report.toml`); it agrees with
the tuning record. The production runs take g as a number (`run.g`), the tune stage is not rerun.

**What is not established** (stated as found on 2026-11-02, `pure_blind_plan_20261102/provenance/RESULT_PROVENANCE.md §8`):
the earliest origin of the N10 starting value 0.9437; the meaning of the N11 tuning flags `paper_stress`, `experimental = true`,
`global_ground_verified = false` (at that time the ground state was taken from the (0,0,0) block only); the job numbers of the
N11/N12 tuning were not traced log by log. Independently of how each g was found, |F(g*)| ≤ 7.3e-6 at every N can be
recomputed from the production spectra.

---

## 2. What was computed

### 2.1 Integer sectors: spectrum, KK target windows, KK projection, pipeline OPE

| N | sectors (s_A,s_B) | block L | nev per X sector (overrides) | states / smallest Δ at a window top¹ | segment basis | primary candidates (t = 0.25) |
|---|---|---|---|---|---|---|
| 5 | all six | 0–4 | 30 (s0_s1_L3 = 48) | (0,0) 256/6.85, (0,1) 150/6.05, (1,1) 260/6.69; (0,2),(1,2),(2,2) complete | built in run (direct) | 171 |
| 6 | all six | 0–4 | 40 (s0_s1_L3 = 64) | (0,0) 400/6.76, (0,1) 224/6.19, (1,1) 400/6.51, (2,2) complete | built (direct) | 274 |
| 7 | all six | 0–4 | 60 | (0,1) 300/6.42, (1,1) 600/6.91, others ≥ 7.12 | built (direct) | 434 |
| 8 | all six | 0–4 | 80 | (0,1) 400/6.75, (1,1) 800/7.19, others ≥ 7.42 | built (direct) | 551 |
| 9 | all six | 0–4 | 120 | (0,1) 600/7.15, others ≥ 7.63 | built (direct) | 774 |
| 10 | all six | 0–4 | 60 | (0,1) 300/6.58, (1,1) 600/7.05, others ≥ 7.27 | built (PH half) | 470 |
| 11 | all six | 0–4 | 48 | (0,1) 240/6.42, (1,1) 480/6.81, others ≥ 7.06 | frozen Zhou v0.0.3 (= new build, METHODS §14) | 438 |
| 12 | (0,0), (0,1), (0,2) | 0–3 | 24 (s0_s1 = 44, s0_s2 = 32 for every L) | (0,0) 192/6.27, (0,1) 176/6.38, (0,2) 128/7.69 | frozen Zhou v0.0.5 (= new build) | 109 |

¹ From `coverage.toml`: total states of the sector and the lowest Δ at which one of its windows ends ("complete" = the window
is the whole sector). Coverage target Δ_cut = 6.0 (k_max 400): every window reaches Δ ≥ 6.0 or is complete.

Common to all N: exchange X on diagonal blocks, both X sectors, tol 1e-10; KK target windows for L = 0…L_max + 1 of every sector
(L5 for N5–11, L4 for N12), complete up to the sources with Δ ≤ 6.2 (guard 1e-5); KK thresholds 0.05/0.1/0.25/0.5, report 0.25;
pipeline OPE with the (½,½) sector (`ope.half = true`). Per-sector KK channel counts by status are in the inventory.

### 2.2 Post-processing steps

| N | ope3 (integer ranks, half L) | parity (KK modes, mixed) | full-Q (sectors, ranks, rows) | Stage B (½,½): raw L / KK, OPE L / rows | Stage B (1,1) | raw targets |
|---|---|---|---|---|---|---|
| 5 | r1–4, half L0–3 | 639, 0 | six, r0–4, 1644 | L0–5 / L0–4 / 1224 | L0–5 / L0–4 / 588 | 15 edges |
| 6 | r1–4, L0–3 | 1036, 0 | six, r0–4, 2386 | L0–5 / L0–4 / 1710 | L0–5 / L0–4 / 1125 | 15 |
| 7 | r1–4, L0–3 | 1600, 0 | six, r0–4, 2614 | L0–5 / L0–4 / 1800 | L0–5 / L0–4 / 1065 | 15 |
| 8 | r1–4, L0–3 | 2024, 0 | six, r0–4, 2790 | L0–5 / L0–4 / 1872 | — | 15 |
| 9 | r1–4, L0–3 | 2814, 0 | six, r0–4, 2784 | L0–5 / L0–4 / 1908 | — | 15 |
| 10 | r1–4, L0–3 | 1772, 0 | six, r0–4, 2733 | L0–5 / L0–4 / 1962 | — | 15 |
| 11 | r1–4, L0–3 | 1616, 0 | six, r0–4, 2788 | L0–4 / L0–3 / 1656 | — | 12 |
| 12 | r1–4, L0–3 | 411, 0 | (0,1),(0,2),(0,0), r0–3, 902 | windows L0–1 done; complete L2 window still running on 2026-11-06 (job 5824); **preliminary** KK/OPE L0–1 with the 81-state L2 window (job 6436, see below) | — | — |

N12 half sector, preliminary (job 6436, stageB-v2.1-prelim81 = `[stageb] prelim_top_window` of v0.3.1). The L2 target
window is the 81-state partial checkpoint of the insurance job 6194: frontier Δ 6.33, required 6.80. KK sources of L1
above that guard are dropped, so L1 modes with Δ ≳ 6.3 and their OPE rows are missing. φφJ is not affected. KK uses only
targets below the source energy, and J is the lowest C₂ = 3 state of L0–L2 (the next one is in L2 at Δ ≈ 2.94), so
K₂(J) = 0 and the J mode is the raw state. In N8–11 tests with the L2 window truncated to 54 or 81 states, φφJ is
unchanged in every digit, and the L1 modes J′ (Δ 3.18) and J″ (4.5) change by ≤ 1e-4. N12 values: f_φφJ = 0.7623487,
λ_iso = √2·f = 1.0781239, identical to the production route (ope3 job 3663). These outputs are preliminary and are not
part of the same-method N ≤ 11 series.

Common settings: ope3 sources Δ ≤ 5.0, pair table Δ ≤ 6.5, KK threshold 0.25, half windows 24 states; full-Q sources Δ ≤ 5.0,
targets Δ ≤ 6.6, full coefficient vectors; Stage B raw windows to Δ = 6.8, sources Δ ≤ 5.0, targets Δ ≤ 6.6, KK with the
integer run's generator fit, insertions Γ², Q_G, O_S.

### 2.3 Jobs and code versions

| N | jobs (ledger) | code |
|---|---|---|
| 5–9 | one job each for main chain + ope3 + parity (4148–4152); full-Q 4212/4213; Stage B 4219/4220 ((1,1) N6–7: 4222); raw targets 5279 | Tcc v0.2.7 (232da36), ope3 tree 5f4185f1; full-Q script 7d131f7d; Stage B 53d551e2 |
| 10 | main 4145, ope3 4146, parity 4147, full-Q 4214, Stage B 4221_10, raw targets 5279 | as above |
| 11 | main 3825 → 3923 → 3984/4027/4028 (L5 targets) → 4029; ope3 half 3698 (v0.2.6) → 3926; parity 3925; full-Q 4214; Stage B 4221_11 → 4887; raw targets 5327 | v0.2.7 (basis stage v0.1.16, external basis); Stage B 3729d7ad |
| 12 | main 3888 → 3889; ope3 half L0–2 3698 → 5425 → 3663; parity 3675; full-Q 5813; Stage B 5821 (L0–1), 5824 (L2); L2 insurance 6194 (stopped at 81 states); preliminary KK/OPE 6436 | v0.2.7; ope3 code_v023 (identical full-run path); full-Q e561eb36; Stage B stageB-v2-lean (5821, 5824), stageB-v2.1-lean (6194), stageB-v2.1-prelim81 (6436) |

The production manifests record producer version and commit per stage; the inventory lists them.

### 2.4 Data that are not production data
Window-sensitivity tests (5833–5893), N10 follow-ups (5894, 5896, 5904), the N11 C₂ = 15, 20 targeted KK contraction (5816),
N12 shadow runs (5440–5442, 5537) and the N12 KK edge fill (5232–5353, superseded by the main chain 3889), figure and
table re-computations at other g (5355 ff., 5577–5584, 5646–5650, 5660–5681), and every earlier Tcc v0.1.x / Zhou run.
They are not inputs of any table. In v0.3.0 each of these is a plan with other sectors, L ranges or Δ cuts (for example
`kk.pairs`, `plan.sectors`, `stageb.lmax`), not separate code.

---

## 3. Regenerating the inventory

```bash
julia tools/data_inventory.jl configs/production/inventory_index.toml docs/data/DATA_INVENTORY
```

It reads only text records (TOML, CSV); no checkpoint is loaded and no directory listing is used for coverage, because the
payloads of finished runs may have been moved to the archive. Runs made with v0.3.0 also record their plan in
`manifest.toml` and in a `plan.toml` in every step's output directory.
