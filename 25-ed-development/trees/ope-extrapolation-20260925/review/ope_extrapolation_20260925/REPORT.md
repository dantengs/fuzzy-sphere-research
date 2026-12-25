# SO(5) DQCP OPE data audit and N≤10 / N≤11 extrapolation

## Scope and reproducibility

`analyze.py` reads existing results only. It writes `input_points.csv`,
`source_checks.csv`, `fit_results.csv`, `loo_results.csv`, and
`n11_predictions.csv`. Run with
`python review/ope_extrapolation_20260925/analyze.py` (NumPy required).
No eigensystem, operator action, or large ED was recomputed.
The script locates the shared result checkout when run from this isolated
worktree; `OPE_DATA_ROOT` and `OPE_SO5_ROOT` can override the two source roots.

The common primary series is the September DQCP `u0=1`, tuned `g=-v0`
trajectory at N=6–10 (g=0.8617, 0.8717, 0.8904, 0.9150, 0.9437), extended
with the approved N=11 `g*=0.9753477137817606`. These are four magnitudes in
the **paper unit two-point convention**, not signed three-point amplitudes:
φφS, φφJ, φφT (the internal SO(5) 14 tensor), and φφ spacetime stress.
The microscopic insertion is local Γ² density. For N=6–10 the September
K-projected primary ratios were used; for N=11 the independent Zhou density
matrix elements were divided by the vacuum-to-φ response with the same
group/spin factors. The N=10 independent Zhou measurements reproduce the
September ratios to <1e-12, including the half-integer φφJ contraction.
The S/T column is the ratio of the two positive paper-normalized magnitudes.
No direct bootstrap λ comparison or phase identification is inferred.

| N | g | φφS | φφJ | φφT14 | φφ stress | S/T |
|---:|---:|---:|---:|---:|---:|---:|
| 5† | 0.86429 | 0.144803771 | 0.741858645 | 1.132324816 | 0.080367148 | 0.127881831 |
| 6 | 0.8617 | 0.158967003 | 0.746717851 | 1.151504391 | 0.094545063 | 0.138051582 |
| 7 | 0.8717 | 0.169681063 | 0.749990644 | 1.164471367 | 0.105327978 | 0.145715101 |
| 8 | 0.8904 | 0.178218007 | 0.752681559 | 1.173775895 | 0.113898125 | 0.151833078 |
| 9 | 0.9150 | 0.185254091 | 0.755167497 | 1.180756389 | 0.120944708 | 0.156894422 |
| 10 | 0.9437 | 0.191191004 | 0.757585175 | 1.186177087 | 0.126892874 | 0.161182513 |
| 11 | 0.975347714 | 0.196287351 | 0.759976345 | 1.190503424 | 0.132018610 | 0.164877603 |

† N=5 has a validated same-normalization projected CSV, but it was omitted
from the September v4 publication fit window. It is included below as a
low-size sensitivity check. Its `g=0.86429` equals the N=4 tuning and is
slightly above the N=6 value, so this additional point does not strengthen a
smooth high-N trajectory assumption. N=4 has a tuned spectrum summary but no
matched projected four-channel OPE receipt. Existing independent N=4/N=6
Zhou OPE gates use `g=0.9437` at both sizes and therefore cannot be inserted
in this tuned-coupling series.

## Fit method and results

Ordinary unweighted least squares with two competing variables,
`x=1/N` and `x=1/√N`. Both fits use `y(N)=a+b*x`; `a` is a
**model-conditional finite-size extrapolation**, not a
certified CFT coefficient. `fit_results.csv` stores every coefficient,
sample count, degree of freedom, RSS, RMSE, maximum absolute residual and
design-matrix condition number. `loo_results.csv` stores every leave-one-out
(LOO) intercept and held-out prediction/residual. N≤10 means the N=6–10
window (5 points); N≤11 means N=6–11 (6 points). The N=7-start and
quadratic `a+b/N+c/N²` fits probe model/window sensitivity. There are no
statistical error bars to infer from deterministic ED points; LOO spreads
and model changes are diagnostics, not confidence intervals.

For `a+b/N`:

| Channel | a, N≤10 | a, N≤11 | b, N≤11 | RMSE, N≤11 | LOO a range, N≤11 | a, quadratic N≤11 |
|---|---:|---:|---:|---:|---:|---:|
| φφS | 0.238940 | 0.240303 | −0.491783 | 0.000509 | 0.238940–0.242407 | 0.254309 |
| φφJ | 0.773200 | 0.774800 | −0.171994 | 0.000534 | 0.773200–0.776755 | 0.789052 |
| φφT14 | 1.238537 | 1.237711 | −0.514670 | 0.000331 | 1.236276–1.238537 | 1.228556 |
| φφ stress | 0.174836 | 0.176201 | −0.493629 | 0.000502 | 0.174836–0.178263 | 0.190014 |
| S/T | 0.195427 | 0.196473 | −0.353383 | 0.000388 | 0.195427–0.198068 | 0.207141 |

For `a+b/√N`:

| Channel | a, N≤10 | a, N≤11 | b, N≤11 | RMSE N≤10 → N≤11 | LOO a range, N≤11 | held-out N=11 residual† |
|---|---:|---:|---:|---:|---:|---:|
| φφS | 0.301949 | 0.301717 | −0.349479 | 0.000046 → 0.000053 | 0.301231–0.301949 | −0.000104 |
| φφJ | 0.794300 | 0.796425 | −0.122645 | 0.000202 → 0.000344 | 0.794300–0.798746 | +0.000954 |
| φφT14 | 1.306248 | 1.301619 | −0.364699 | 0.000726 → 0.000916 | 1.293761–1.306248 | −0.002078 |
| φφ stress | 0.238080 | 0.237842 | −0.350781 | 0.000059 → 0.000063 | 0.237256–0.238080 | −0.000107 |
| S/T | 0.240650 | 0.240613 | −0.251154 | 0.000020 → 0.000019 | 0.240433–0.240659 | −0.000017 |

† Observed N=11 minus the **N=6–10 fitted model's** prediction at N=11;
N=11 is held out here. The corresponding `1/N` held-out residuals in table
order are +0.001193, +0.001400, −0.000723, +0.001194, +0.000915.
`n11_predictions.csv` also gives N=5–10 training-window predictions. With
N=5 included, the `1/√N` held-out residuals are −0.000264, +0.000922,
−0.003556, −0.000261, −0.000129; the `1/N` residuals are +0.001790,
+0.001614, −0.001270, +0.001800, +0.001346.

For N≤10 the five `1/N` linear RMSEs in table order are 0.000381, 0.000340,
0.000266, 0.000371, 0.000289; N≤11 has larger RMSE in every channel.
For N≤11, starting the `1/N` model at N=7 instead gives intercepts 0.242407, 0.776755,
1.236276, 0.178263, 0.198068. The full-window quadratic intercept shifts
from the linear intercept by +0.014006, +0.014252, −0.009155, +0.013813,
+0.010668, respectively. Their design matrix condition numbers are about
1,817 versus 39.3 for the linear fit. The N≤11 full-window LOO held-out
RMSEs are 0.000972, 0.000983, 0.000642, 0.000958, 0.000739. For the
`1/√N` model the corresponding N=7-start intercepts are 0.301231,
0.798746, 1.293761, 0.237256, 0.240433; LOO held-out RMSEs are
0.000102, 0.000613, 0.001733, 0.000121, 0.000036. Its N≤10 → N≤11
intercept shifts are −0.000232, +0.002125, −0.004628, −0.000237,
−0.000038.

The `1/√N` N≤11 fit has lower residual and LOO prediction error for S,
J, stress and S/T; `1/N` does better for T14. For S and stress the
two-model intercept differences at N≤11 are about **0.0614 and 0.0616**,
far above fit residuals. Neither intercept is a certified continuum value.
Adding valid but low N=5 to the `1/N` N≤11 fit changes intercepts to
0.237936, 0.773593, 1.239743, 0.173805, 0.194745; for `1/√N` they
become 0.302798, 0.795934, 1.312399, 0.238888, 0.241329. See the N=5
rows in `fit_results.csv`.

## Sources and quality gates

- The exact N=6–10 v4 `input_snapshot.csv` SHA-256 is
  `fd8ab1deca28a9056cd3d9d459bb2f48899f0b0dd6ebd60b1dc991b184da9801`.
  It records `paper_unit_2pt`, per-size source SHA and validated status.
  Its N=9 and N=10 original projected CSVs are local and hash-match their
  recorded source SHA exactly. N=6–8 archival projected CSVs independently
  match all four values and normalization; their bytes differ from the v4
  source-payload SHA, so this audit treats the frozen v4 snapshot as the
  authoritative source for those three sizes. `source_checks.csv` has all
  paths, hashes and checks.
- N=10 independent density atlas/half-sector source is frozen Zhou commit
  `541543104f00677adcaebbd1adfd61806df92130`, with normalizer
  0.26132676975245217 and channel differences from projected results below
  1e-12. N=11 channel CSV SHA-256 is
  `6c3bcd2f2d565c406080be13b984675944e8aaa2cfb8109a27c30f93f2e4ba78`;
  its normalizer is 0.25350438455428614. N=11 target energies/C₂,
  H/C₂ residuals, parity, rank-zero Hermiticity and forbidden matrix element
  passed its source report gates. Odd-N φ/J/T half-sector Fock-parity labels
  were separately checked at N=5 before accepting the N=11 φφJ result.
- The five-point September fit table agrees with the independently recomputed
  N≤10 `1/N` linear intercepts above to rounding. The older
  `optimization/sqrt_n_extrapolation_20260910/headline_observable_comparison.csv`
  similarly agrees with our independently recomputed N≤10 `1/√N` fits.
  This audit does not reuse either table's extrapolated values as input.
- `ΔJ=2` defines the energy scale in this calculation, and near-`Δstress=3` is part of the
  tuning/calibration; neither is independent evidence that an OPE continuum
  fit has converged. N=11 has no corresponding validated K-projected T′
  state/φφT′ contraction; hence the v4 `ΔT′` and `φφT′` N≤10 series cannot
  form a matched N≤11 comparison.

## SSS, STT and TTT data inventory and decision

| Channel | Corrected same-phase values at N=10 / N=11 | Older N=6–9 data | N≤10 / N≤11 extrapolation |
|---|---|---|---|
| SSS | +0.24773865736933945 / +0.3101597140128405 | Historical composite values 11.1689, 9.54535, 7.84397, 6.26832 depend on default `red_q=1` spin-2 response. | **Not estimable** from two corrected sizes. |
| STT via singlet O_S diagonal | +0.791736378547114 / +0.7813589849700264 | Historical 4.51874, 3.90145, 3.18194, 2.48282 share the invalid calibration. | **Not estimable** from two corrected sizes. |
| STT via tensor Q_T cross | +0.777605463269052 / +0.772858057530762 | Historical crossed channel was deferred for a continuum gate; no same-definition corrected N=6–9 receipt in hand. | **Not estimable** from two corrected sizes. |
| TTT trace / isometric CG | 2.64425518847265 / 2.60292190372325; 3.07234689242314 / 3.02432195537959 | Historical trace 2.99806, 2.86350, 2.76796, 2.69759 is source-audited but its Q_G diagonal used the one-basis default and lacks same-size safe replay. | **Not certified**; no reliable two-point extrapolation. |

All corrected signed SSS/STT figures use the Γ²-anchored `S_raw` phase
with φφS positive and `Z_S_raw=-1`. Flipping S phase flips all odd-S
coefficients and the signed φφS together. TTT trace and isometric values
are distinct tensor conventions (`isometric=trace*sqrt(27/20)`). The N=10
O_S-diagonal and Q_T-cross STT proxies differ by 1.80087% even after the
same-phase alignment; this is a diagnostic, not a passed preregistered
continuum gate. The N=11 two independent T_F/T_G components agree to roundoff,
but no N≤11 multi-size continuum test exists.

The historical external OPE files had per-channel PASS/checksums, but their
N=6–10 singlet action factory uses single-basis `Operator` default
`red_q=1`. A direct four-flavor versus Zhou N=6 test at `g=0.9437` showed
the spin-2 Bρ response +0.000528102920386328 with explicit `red_q=0`
versus −0.00148499423643421 by default; BΔ also differed. At N=10 the
correct stress-response pair changes β from approximately
`(1833.666,-712.206)` to `(876.790,190.798)`. Thus even a five-size
historical SSS/STT curve is not fit input. Earlier TTT N=6–9 used a
single-basis Q_G path; an N=4 safe/default check and new N=10/11 tensor
actions do not certify the same-size N=6–9 historical actions at their
tuned couplings. Its exact source and tensor convention are preserved as
audit context, not silently merged into the corrected series.

Existing remote v7 caches already contain projected vacuum/S/stress/T_G/φ
roles at N=7–9 and the charged F/V shards were part of the subsequent
campaign; this suggests an **operator-only replay** could avoid rebuilding
the large spectra. It is not yet a small, validated task: the local N=6
direct worker ended `BLOCKED` for independent STT/TTT component disagreement;
the N=7–9 direct worker explicitly stops before ED and points to cache
handoff. A defensible N=6–9 correction would SHA-lock the tuned-g projected
states, apply explicit `red_q=0` to rank-2 and Q_G terms (or independently
validated Zhou equivalents), redo stress-null β and vacuum subtraction,
tie Γ² S phase and F/G tensor phases, and verify both F/G components and
cross-insertion STT. Those corrected outputs are absent in the inspected
local artifacts. Earlier campaign planning allocated N=9 charged F at
8 CPUs, 64 GiB and 2 hours, whereas N=10 measured matvecs reached roughly
131–171 GiB RSS; neither figure measures the proposed operator-only replay.
Its resource cost therefore needs a cache/endpoint inventory before launch.
Fitting historical numbers would create a false continuum
result, so this report stops at the physically comparable five-channel
density analysis above.
