# P1: external-OPE singlet operator shortcut audit (2026-09-24)

This is a read-only audit of existing source and receipts. No historical artifact was changed and no large ED or N=10 cache action was rerun.

## Finding

The pinned FuzzifiED `Operator` API permits `red_q=1` only when source and target have exactly the same quantum numbers, the operator fully respects the basis symmetries, **and** all basis `cffac` coefficients have the same absolute value. Its single-basis constructor defaults to `red_q=1` (and `sym_q=1`); the explicit two-basis constructor defaults to `red_q=0`. See `/nfs/work/researcher/Zhou_v0.0.3_so5n10_20260923/FuzzifiED.jl/src/core/operator.jl:13,41,46,54`. The action path passes `red_q` into the native kernel (`:68-73`); it does not use `sym_q`, so the measured action discrepancy below isolates `red_q` despite the safe oracle also setting `sym_q=0`.

The historical N=10 adapter builds both (B_\rho^{L=0}) and (B_\Delta^{L=0}), both (L=2) stress probes, and all S/T diagonal singlet probes with `Operator(single_basis, terms)` (default `red_q=1`): `n10_cached_fg_scientific_adapter.jl:330-337`. The historical N=6–9 action factory has the same pattern (`n6_n9_action_factory.jl:78-84`); the earlier N=6 direct worker likewise uses one-basis defaults (`direct_external_ope_n6_n9.jl:625-628,781-783`). The source comment that scalar probes preserve charge/Cartan sectors does not establish the API's full off-diagonal-symmetry and equal-`cffac` requirements.

The zero-weight basis uses diagonal particle number, angular momentum and flavor charges and five off-diagonal projectors: particle-hole parity, two flavor permutations, another flavor permutation, and (R_y) (`dqcp_k_projection.jl:186-203`). The Job 2960 script notes that individual A/B and ordered-cross terms do not separately preserve those off-diagonal projectors (`gate_rank2_state_amplitudes.jl:140-145`). Its receipt establishes that the **full** (B_\rho/B_\Delta) spin-2 action violates at least one `red_q=1` precondition in the tested projected basis. The current receipts do not isolate whether full-operator particle-hole parity, (R_y), another off-diagonal symmetry, or nonuniform `cffac` is the decisive failed condition. A specific symmetry attribution would require a separate conjugation/orbit audit; the observed shortcut error itself is unambiguous.

## Independent numerical evidence

Job 2960's `/nfs/work/researcher/ZhouSingletOPE_20260924/results/rank2_state_fullcheck.csv` compares exact four-flavor Fock actions with a separate Zhou reduced-space construction on matched vacuum and stress states at g=0.9437. The four-flavor **explicit `red_q=0`** local and crossed parts agree with Zhou to at most about 5.1e-17. At N=6, stress energy 13.234334675487244, the full spin-2 responses are:

| probe | explicit `red_q=0` | default `red_q=1` | Zhou |
|---|---:|---:|---:|
| Bρ | +0.0005281029203863279 | −0.0014849942364342109 | +0.0005281029203863343 |
| BΔ | −0.002810657962332736 | −0.003062295106935303 | −0.002810657962332738 |

Both N=4 stress levels show the same safe/Zhou agreement and a clear default/safe disagreement. Job 2960's `RANK2_STATE_GATE_COMPLETE` marks this small-N action gate, not an N=10 OPE certification. Its N=6 coupling is g=0.9437, so these particular numbers should not be substituted into the historical stress-tuned N=6 series at a different coupling.

Job 2951's independent N=10 `/nfs/work/researcher/ZhouSingletOPE_20260924/results/n10_minimal_v2/raw_candidate_responses.csv` agrees with the historical **raw L=0** ⟨S|B|0⟩ responses within about 4e-16; the two individually normalized candidate SSS proxies agree with historical values within 3.3e-12, and each candidate's T_F/T_G diagonal pair agrees within 1.3e-16. Thus these **tested matrix elements** are not numerically contaminated by the default shortcut. This does not validate the full `red_q=1` operator in every state sector.

The N=10 **(L=2)** stress responses do differ materially. Historical values are ≈(+0.000623665348402533,+0.001605706685098490); Job 2951 raw values are ≈(−0.000323648512048960,+0.001487292452542074). No single phase converts one response pair into the other. The two-candidate equation (R\beta=(0,1)) therefore changes: historical β=(1833.6660142061571,−712.2060113573116), independent raw-only diagnostic β=(876.7902737582257,190.79762490277466) after row-phase alignment. The Job 2951 composite output is explicitly `BLOCKED_RAW_ONLY`; its SSS/STT numbers are diagnostic and must not replace historical values as certified CFT OPEs.

The action norms and the scale-independent isolation condition also inherit the incorrect spin-2 action: historical N=10 condition 10.748634698365509 versus Job 2951's 4.950958475658126. A small historical algebraic null residual only shows that β solves the historical response matrix; it does not check that matrix against the correct operator action.

## Phase and affected observables

The independent N=10 raw S responses are both negative and match the historical raw S responses. Job 2951 records `response_S_phase=-1`: the raw S state has (Z_S=-1) relative to its positive-overlap convention, while the aligned S state has (Z_S=+1). Indeed the historical β dotted with the **raw** historical S-response row is −1, although its `singlet_isolation.csv` prints `Zs=1` from the separately phase-aligned row. A signed SSS or STT coefficient depends on this fixed S-field phase. Bare S/T diagonal matrix elements alone are phase invariant, while the normalized (O_S) and odd-S OPE coefficients change sign when the S phase convention changes. Historical/new SSS and STT signs should therefore be compared only after placing both in one VVS-positive, (Z_S)-documented gauge. Their β vectors and response magnitudes differ even after allowing a global sign, so the discrepancy is substantive beyond phase.

| Historical quantity | P1 assessment |
|---|---|
| N=6–10 singlet stress response, stress-null β, composite λSSS and primary O_S-diagonal λSTT | **Withdraw prior physics PASS.** N=10 has a directly measured wrong stress-response pair. N=6–9 share the unsafe code pattern, so their values are at risk but have not each been checked at their own tuned coupling; they need same-coupling replay. |
| N=10 raw (L=0) S responses, individually normalized candidate SSS proxies, individual (B_\rho/B_\Delta) T_F/T_G diagonals | **Specific matrix elements checked**, agreeing with independent Job 2951 at stated precision. They do not rescue the composite β-dependent result. |
| F-side crossed STT matrix element and (Z_{T,F}) | The (Q_F/Q_F^\dagger) transitions use explicit `red_q=0` and do not depend on the (B)-probe shortcut; this audit does not find the singlet-probe defect on that path. The G-side crossed proxy uses (Q_G) with a one-basis default and still needs its own check. |
| λTTT trace/isometric and (Z_{T,G}) | **Not directly dependent on (B_\rho/B_\Delta) or β; N=10 remains provisional pending (Q_G) safe/default replay.** FGF and GGG use single-basis default (Q_G), so their internal agreement alone does not prove absolute correctness. |
| State energies, cached projected states, K†K selection | Not produced from the external (B)-probe contractions under audit; this finding does not overturn those separate state receipts. |

For (Q_G), an independent N=4 check at the same (g=0.9437) finds FGF numerator 0.01519968960511386 (`red_q=0`) versus 0.015199689605113854 (default), and GGG 0.03039937921022772 in both paths. Source: `/nfs/work/researcher/ZhouTensorOPE_v003_20260924/results/n4_four_flavor_oracle_safe.csv` (SHA-256 `678841d80223331c27a3458772f32f73a917815e80f204b685bf9eacc8092b1e`). This protects that N=4 test only; there is no N=10 (Q_G) shortcut comparison yet.

Historical `SCIENTIFIC_READY` and `SHARD_READY` markers and matching output SHA ledgers certify the files as produced, not the missing operator precondition. They cannot reinstate the withdrawn SSS/STT physics PASS.
