# Fixed-g Delta-S scan

fixed-g N trajectories; no critical-coupling fit

paired nonlinear delete-one whole-chain jackknife; fixed central GLS weights

Counts: expected=2, valid=0, invalid=2, missing=0, failed=0

Production main: 801..2400; late: 1601..2400; full: 1..2400. Test-only smoke uses its declared three equal blocks. B3-B2 uses paired chains.
Projection gate: abs(A_rel) < 0.01. alpha_eff is energy per descendant level.

## Fixed g = 1.0

| N | Task | Status | ΔS (J) | α_eff | ΔS (desc) | A_rel |
|---:|---|---|---|---|---|---|
| 3 | ds_smoke_N03_g1.00_python | invalid | unavailable | unavailable | unavailable | 4.217978e-05 ± 3.26e-05 |

## Fixed g = 4.0

| N | Task | Status | ΔS (J) | α_eff | ΔS (desc) | A_rel |
|---:|---|---|---|---|---|---|
| 3 | ds_smoke_N03_g4.00_python | invalid | unavailable | unavailable | unavailable | 6.005617e-06 ± 3.44e-06 |

## ds_smoke_N03_g1.00_python

- main: ΔS(J) unavailable; ΔS(desc) unavailable
  - Python smoke uses built-in channels; it does not validate full nine-channel production coverage
  - singlet_S: raw connected GEVP metric is indefinite or ill-conditioned; inspect selected method
  - current_J: selected gap unavailable
  - phi_perp: selected gap unavailable
  - ddphi: selected gap unavailable
  - dJ: selected gap unavailable
  - tensor_T: selected gap unavailable
  - dT: selected gap unavailable
  - phi_para: selected gap unavailable
- late: ΔS(J) unavailable; ΔS(desc) unavailable
  - Python smoke uses built-in channels; it does not validate full nine-channel production coverage
  - singlet_S: raw connected GEVP metric is indefinite or ill-conditioned; inspect selected method
  - current_J: selected gap unavailable
  - phi_perp: selected gap unavailable
  - dJ: selected gap unavailable
  - tensor_T: selected gap unavailable
  - phi_para: selected gap unavailable
- full: ΔS(J) unavailable; ΔS(desc) unavailable
  - Python smoke uses built-in channels; it does not validate full nine-channel production coverage
  - current_J: selected gap unavailable
  - phi_perp: selected gap unavailable
  - dJ: selected gap unavailable
  - tensor_T: selected gap unavailable
  - dT: selected gap unavailable
  - phi_para: selected gap unavailable
- B2: ΔS(J) unavailable; ΔS(desc) unavailable
  - Python smoke uses built-in channels; it does not validate full nine-channel production coverage
  - singlet_S: raw connected GEVP metric is indefinite or ill-conditioned; inspect selected method
  - current_J: selected gap unavailable
  - phi_perp: selected gap unavailable
  - ddphi: selected gap unavailable
  - dJ: selected gap unavailable
  - tensor_T: selected gap unavailable
  - dT: selected gap unavailable
  - phi_para: selected gap unavailable
- B3: ΔS(J) unavailable; ΔS(desc) unavailable
  - Python smoke uses built-in channels; it does not validate full nine-channel production coverage
  - singlet_S: raw connected GEVP metric is indefinite or ill-conditioned; inspect selected method
  - current_J: selected gap unavailable
  - phi_perp: selected gap unavailable
  - dJ: selected gap unavailable
  - tensor_T: selected gap unavailable
  - phi_para: selected gap unavailable
- Paired B3−B2 ΔS(J): unavailable; z=None

## ds_smoke_N03_g4.00_python

- main: ΔS(J) unavailable; ΔS(desc) unavailable
  - Python smoke uses built-in channels; it does not validate full nine-channel production coverage
  - current_J: selected gap unavailable
  - dJ: selected gap unavailable
  - tensor_T: selected gap unavailable
- late: ΔS(J) unavailable; ΔS(desc) unavailable
  - Python smoke uses built-in channels; it does not validate full nine-channel production coverage
  - singlet_S: selected gap unavailable
  - current_J: selected gap unavailable
  - tensor_T: selected gap unavailable
  - dT: selected gap unavailable
- full: ΔS(J) unavailable; ΔS(desc) unavailable
  - Python smoke uses built-in channels; it does not validate full nine-channel production coverage
  - singlet_S: selected gap unavailable
  - tensor_T: selected gap unavailable
  - dT: selected gap unavailable
- B2: ΔS(J) unavailable; ΔS(desc) unavailable
  - Python smoke uses built-in channels; it does not validate full nine-channel production coverage
  - singlet_S: selected gap unavailable
  - current_J: selected gap unavailable
  - dJ: selected gap unavailable
  - tensor_T: selected gap unavailable
- B3: ΔS(J) unavailable; ΔS(desc) unavailable
  - Python smoke uses built-in channels; it does not validate full nine-channel production coverage
  - singlet_S: selected gap unavailable
  - current_J: selected gap unavailable
  - tensor_T: selected gap unavailable
  - dT: selected gap unavailable
- Paired B3−B2 ΔS(J): unavailable; z=None

