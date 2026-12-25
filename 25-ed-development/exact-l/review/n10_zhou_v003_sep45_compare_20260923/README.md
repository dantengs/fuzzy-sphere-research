# N=10 current Zhou vs September 4–5 legacy spectrum

This is a read-only numerical comparison. Run `python compare.py` here to
regenerate `candidate_spectrum_matches.csv` and `summary.json` from the two
archived source tables. No eigenvectors are copied.

## Source and scope

- Current: `../../.agent-worktrees/Zhou_v0.0.3/Zhou_v0.0.1/results/n10_v003_2861/raw_spectrum_h.tsv`; N=10, 18 `(sA,sB,L)` blocks, 610 saved states, `U=1`, paper `g=0.9437`.
- Legacy: `../n10_physics_comparison_20260922/old/spectrum_sector_states.csv`; N=10, 20 discrete PH/X1/X2/X/Ry sectors, 50 saved states per sector. It is the September 5 atlas assembled from September 4–5 runs. The separate September 4 vector file is `../n10_physics_comparison_20260922/old/weight11_sector_7.csv`.
- Legacy physical summary: `../n10_physics_comparison_20260922/old/summary.csv`, with `u0=1`, `v0=-0.9437`; the coupling signs use the respective implementations' conventions. Equal raw energies at the anchors check the model correspondence directly.

For each current row, the script chooses the legacy row with the same `L`
minimizing `|ΔE|+|ΔC2|`. It accepts a **spectrum candidate** when
`|ΔE|<1e-7` and `|ΔC2|<1e-5`. This does not establish eigenvector identity
or a one-to-one state correspondence: the two calculations use different
symmetry reductions and the legacy table lacks the subgroup basis mapping.

## Results

| Quantity | Value |
|---|---:|
| Current rows with a legacy spectrum candidate | 309 / 610 |
| Distinct legacy `raw_key` values among candidates | 207 |
| Largest accepted raw-energy difference | 3.3395508581e-13 |
| Largest accepted C2 difference | 1.6289192217e-12 |
| Current states at E < 23.15 with a candidate | 252 / 252 |
| First current energy without a candidate | 23.157315607482914 |

| L | Current rows | Candidate rows | Current rows at E < 23.15 |
|---:|---:|---:|---:|
| 0 | 205 | 68 | 53 |
| 1 | 207 | 117 | 92 |
| 2 | 198 | 124 | 107 |

The `E < 23.15` threshold is an observed common range in these saved
tables, not a proof that the legacy storage is complete below that energy.
The 301 unmatched current rows are not demonstrated disagreements: the
legacy run retained only 50 states per mixed-L sector. Higher-energy states
may be absent from the archive.

| Anchor | Legacy raw E | Current raw E | `|ΔE|` |
|---|---:|---:|---:|
| Ground | 13.317396353877907 | 13.317396353877918 | 1.07e-14 |
| φ | 14.267767806626569 | 14.267767806626628 | 5.86e-14 |
| internal tensor t | 15.684566128909621 | 15.684566128909607 | 1.42e-14 |
| SO(5) current J | 16.565310379798575 | 16.565310379798554 | 2.13e-14 |
| scalar S | 17.915367585776618 | 17.915367585776522 | 9.59e-14 |
| stress T | 18.189263577010021 | 18.189263577010141 | 1.21e-13 |

The September 4 raw weight-(1,1) vector file independently records
`Eφ=14.267767806626635`; it differs from the current `Eφ` by
`7.11e-15`. This comparison uses the same energy eigenvalue across
different SO(5) weights; it does not assert equality of the stored vectors.

With the same paper calibration `ΔJ=2`, the current
`αJ=2/(EJ-E0)=0.6157798463994412`, versus legacy
`0.6157798463994314`. The current `ΔT=2.9999976503388326` and the legacy
summary has `2.999997650338832`.

The current table's maximum H residual is `8.8423043341e-9`, while the
legacy atlas maximum is `2.2619325313e-7`. The windows and algorithms differ,
so this is a numerical-quality observation, not a runtime speedup. Legacy
L2/C2 residual columns are empty and cannot be compared as zero.
