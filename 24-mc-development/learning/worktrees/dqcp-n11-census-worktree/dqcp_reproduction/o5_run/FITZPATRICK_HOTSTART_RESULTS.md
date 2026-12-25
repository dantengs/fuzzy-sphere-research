# O(5) Fitzpatrick warm-start results

All timing pairs use identical numerical settings:

```text
source states = 48
target states = 48
singlet anchor states = 64
K2 threshold = 0.8
eig tolerance = 1e-8
ncv = default (96 for 48 states, 128 for 64 states)
native FuzzifiED threads = 16
```

The cold pass writes one canonical ground-state seed per sector.  The warm
pass reloads all six seeds, adds deterministic relative noise `1e-6`, and
recomputes the full spectrum.  The reported values are single-run timings,
not medians over repeated benchmarks.

## Performance and numerical parity

| N_orb | cache hits | eigensolve cold -> warm (s) | eigensolve speedup | total cold -> warm (s) | total speedup | low-energy parity |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 6/6 | 1.2405 -> 1.2216 | 1.015x | 32.5561 -> 32.6086 | 0.998x | max diff 6.82e-12 |
| 7 | 6/6 | 9.8843 -> 7.7765 | 1.271x | 117.5513 -> 101.9498 | 1.153x | max diff 2.21e-11 |
| 8 | 6/6 | 183.4923 -> 172.4154 | 1.064x | 577.9526 -> 575.5290 | 1.004x | max diff 5.29e-12 |

The historical N=6 and N=7 Fitzpatrick CSVs agree with the new warm results:
the maximum checked differences are `7.38e-11` and `2.40e-10`.  There was no
historical N=8 Fitzpatrick result, so the new N=8 cold run is the old-mode
timing baseline.

At N=8, the T2 closure margin changes from `0.02045` to `0.02200`.  This is a
cutoff-boundary diagnostic: cold and warm ARPACK retain different members of
a high-energy near-degenerate multiplet at the 48-state boundary.  All three
closure margins remain positive, the projection/threshold dimensions agree,
and the low-energy spectrum, OPE data, and K2 subspaces pass the strict parity
test.

The main performance conclusion is consequently modest.  A single
ground-state initial vector can reduce the ARPACK part, especially at N=7,
but it does not accelerate Basis, Hamiltonian, Lambda, K2, or OPE operator
construction.  At N=8 those fixed costs dominate the end-to-end runtime.

## Physical trend

The table uses the accepted N=6 and N=7 warm results and the repaired N=8
`anchor=96` result.

| observable | N=6 | N=7 | N=8 (anchor 96) |
|---|---:|---:|---:|
| Delta_phi (Delta_T=3 normalization) | 0.527351 | 0.526754 | 0.527157 |
| Delta_S | 1.558592 | 1.579538 | 1.597656 |
| Delta_T2 | 1.228223 | 1.222612 | 1.219993 |
| vacuum leakage, improved | 1.406e-4 | 2.719e-4 | 4.348e-4 |
| F_phi raw -> improved | 0.876600 -> 0.994150 | 0.863296 -> 0.994142 | 0.852874 -> 0.994182 |
| F_T2 raw -> improved | 0.957247 -> 0.997294 | 0.949496 -> 0.996962 | 0.943287 -> 0.996748 |
| lambda_phi_phi_S | 0.275394 | 0.285980 | 0.294734 |
| lambda_phi_phi_T2 | 0.834661 | 0.845220 | 0.852986 |
| lambda_phi_phi_Sprime (K projected) | 0.011368 | 0.013018 | 0.014399 |
| Delta_Sprime (K projected) | 3.509666 | 3.547614 | 3.583377 |
| descendant K2 / (4 Delta_S - 2) | 0.766389 | 0.841633 | 0.899308 |

The last line shows the cleanest finite-size trend toward the CFT generator
algebra: the descendant K2 normalization approaches one from below.

## N=8 anchor repair

With `anchor_nstates=64`, only two singlet `ell=1` levels were retained:

```text
Delta = 2.4932616, 4.3021039
Delta_S + 3 = 4.5976565
```

Both lie below the target, so `d3singlet_bracketed=false` and the improved
columns are diagnostic even though the three constraint rows have rank three.
At `anchor_nstates=96`, a third level at `Delta=5.0265233` appears above the
target.  This changes both `d3singlet_bracketed` and
`generator_fit_accepted` to true.  The accepted N=8 spectrum/OPE/fidelity
values agree with the 64-state diagnostics to about `1e-13`; only the singlet
closure margin increases from `0.05297` to `0.07798`.

The repair costs 216.43 s of eigensolving and 620.58 s total, respectively
25.5% and 7.8% above the 64-anchor warm run.

## Files

- `results_fitzpatrick_hotstart/n6_cold`, `n6_warm`
- `results_fitzpatrick_hotstart/n7_cold`, `n7_warm`
- `results_fitzpatrick_hotstart/n8_cold`, `n8_warm`
- `results_fitzpatrick_hotstart/n8_anchor96` (accepted N=8 physics result)
- `results_fitzpatrick_hotstart/comparison_summary.csv`
- `compare_fitzpatrick_hotstart.py` (strict Python comparison)
