# Independent scientific review — N12 extended identities and OPE

2026-10-10. Final implementation review: PASS for the gated two-job submission described below; no completed new N12 result is asserted. Reviewer owns this file and optional `review/` tests only, and performs no submission or mutation of Job3101 artifacts. The large-math-project-orchestrator science-first workflow applies.

## Scope and immutable inputs

Use N=12, g=1.0092383457693275 and the actual optimized package already validated for Job3101. Old spectra, bases, generator calibration, norm and exports are immutable evidence with their original producer SHA and original indices. New expanded views/operator columns have new consumer receipts; they do not relabel old payloads or imply a new eigensolve. The 177 saved eigenstates across seven integer blocks and the 40 previously selected KK sources are different counts. The 20 retained KK vectors are not 20 established conformal primaries.

Run primary identity work on the separately bounded EPYC allocation and expanded OPE work on the Xeon allocation. These tasks may read the same immutable inputs, but must write disjoint output roots. Respect the actual allocated physical-core denominator and aggregate RSS guard for each job; resource-monitor repairs need their own failure/cleanup regression evidence.

## Concrete scalar ambiguity and decisive existing evidence

The actual imported calibration gives alpha=0.6363114904078008, Delta(S)=2.8158406962955116 and E(S)=18.675178037720606. A level-two gap of two in these units predicts E=21.81829273885. The measured lowest singlet L1 state has E=20.350923173439316, giving a first gap1.06629588485 rather than exactly one. These finite-N discrepancies cannot be treated as numerical residuals or hidden by retuning the calibration.

| Original L0 index | Energy | Scaled dimension | Gap from S minus2 | Initial interpretation |
|---:|---:|---:|---:|---|
|1|14.24992289343445|0|not applicable|vacuum|
|5|18.675178037720606|2.8158406963|not applicable|existing lowest S candidate|
|12|22.110642158002701|5.0018659909|0.1860252946|serious level-two descendant candidate|
|14|22.584534940208787|5.3034094135|0.4875687172|additional scalar candidate; do not infer parity|
|20|23.488498162915597|5.8786115990|1.0627709027|requires further lowering evidence|

The old full L1 spectrum contains singlets at original indices4,18,23,25 with energies20.350923173439316,23.477265205747621,23.775627962286684,23.929380745847968. Thus index4 is the only lower singlet for L0 indices12 and14; indices4 and18 are lower for L0 index20. The full L1 ceiling23.9293807458 is above all five scalar energies. With the existing closed global frontier and residual guards, all five scalar lowering problems can be completed using saved spectra; no additional eigensolve is needed for this scalar question.

I directly read `inputs/full_post/exports/kk_L1_L0/candidate1.csv`, `candidate2.csv` and `calibration.toml`. Combining their entries at source column4 with the fixed coefficients[-831.7965187236872,842.4090797466838] gives reverse amplitudes:

| L0 target index | Reverse amplitude from L1 index4 | Contribution to scalar lowering K2 |
|---:|---:|---:|
|12|-2.998240274379771|8.989444742912884|
|14|-6.855976425159067e-14|4.700441274233690e-27|
|20|-0.012775813826891191|0.00016322141893938415|

The project's reduced conjugacy is M(1→0)=-sqrt(3) M(0→1)†, while scalar lowering weight is3; hence these squared reverse amplitudes equal the corresponding weighted forward contributions. For indices12 and14 these are complete raw-state lowering norms, conditional on the already validated old frontier/provenance. For index20 the value is only a lower bound: the row for L1 index18 is still missing from the old prefix-source reverse operator. Index18 lies only0.0112329572 below index20, but this is larger than the numerical energy guard and cannot be omitted as equal energy. Amplitudes from scalar vacuum/S to higher L1 index4 are raising contributions and must not enter their lowering norms.

This supports a descendant-like raw state at index12 and a low-K2 energy-eigenstate candidate at index14. It does not alone prove exact conformal ancestry, physical parity, or a unique complete primary list. The follow-up should export the complete lowering chain index12→L1 index4→S, normalized daughter fractions, both dimensionless gap mismatches, and calibration dependence. The first derivative relation was used in fitting the generator, so its fitted magnitude is not independent validation. The new level-two relation is additional evidence.

## Minimal new work and target-window acceptance

1. Reuse the reverse exports above rather than rebuilding their already known matrix elements. Measure the missing L1 index18 contribution needed for L0 index20, plus any independently chosen cross-check columns. Expand raw singlet OPE columns to indices5,12,14,20 using existing eigenvectors and the existing fresh-g vacuum/phi norm.
2. Source and target views retain full producer SHA and explicit indices. Sparse C2-selected views must be identified as such; they are not contiguous low-energy spectra or k5 eigensolves. Certify lowering completeness using the full original spectrum, not the maximum energy among the selected singlets.
3. For every source, require every permitted angular lowering channel and Et<Es-max(1e-8,10(rHsource+rHtarget)). A globally closed full frontier can certify an empty C2 contribution; missing operator rows, missing angular channels or an insufficient global frontier cannot become zero.
4. Do not extend unrelated spectra automatically. In particular, old L2 maximum energy22.87473672630617 is below L1 singlets18/23/25. Their *full vector K2* would require more L2 spectral coverage and cannot be certified from present targets. This does not obstruct the five scalar lowering problems above or the already covered lowest L1 index4 chain.
5. Hard numerical gates preserve the original absolute H/C2 residual and orthogonality tolerances. A projection residual is a separate quantity: report sigma_E=norm((diag(E)-Ebar)q), alpha*sigma_E and weights in original eigenstates/closed energy clusters. A low K2 combination spread over distinct energies is a mode, not an identified energy eigenstate.

## Naming and threshold acceptance

Keep raw labels `L0_C2_0_index12`, etc., until the complete evidence is available. Use `descendant-like_of_S`, `low_K2_scalar_candidate` and `unresolved` as explicit finite-N evidence statuses. Introduce S-prime/S-double-prime aliases only for an energy-ordered sequence of additional candidates after descendant exclusion; include the mapping to original index or explicitly normalized projected vector. If only one extra candidate is supported, report one and leave the next alias unresolved.

Use the old fixed generator normalization and threshold0.25 as the reference. Report sensitivity at0.1 and0.5 without tuning the threshold to obtain a desired number of primaries. Also report the full K2 spectrum and each raw-state diagonal lowering norm so readers can distinguish numerical smallness from threshold classification. Near zero, large calibrated coefficients cause cancellation; export the two separate candidate amplitudes and signed combined amplitude rather than only a rounded norm.

For a projected primary-like state, verify Q†Q, Q†K2Q, Q†HQ, sigma_E and its association with an original eigenstate or closed near-degenerate energy subspace. Threshold-stable subspaces should be compared through singular values/projector overlaps; arbitrary phases and degenerate rotations are not failures. State explicitly any chosen overlap/mixing cut and show the underlying values. Do not require a finite-N CFT symmetry error to satisfy the eigensolver's1e-6 numerical tolerance; conversely do not present large physical energy mixing as solver roundoff.

C2=0 determines the singlet representation type, but not its primary/descendant status. Physical spatial parity remains unmeasured unless an actual parity operator is implemented and validated. Bare segment exchange and near-zero amplitudes do not provide a parity eigenvalue. General C2 aliases and repeated-copy identity remain separate from conformal ancestry.

## OPE acceptance

The immediate reproducible deliverable is phi-phi matrix-element ratios for every nonvacuum saved scalar singlet, with original index, energy, C2, signed amplitude, absolute ratio, denominator SHA and identity status. Scalar factors remain the existing convention. A raw descendant matrix element is valid data but is not an independent primary OPE coefficient. Additional spin/internal-representation channels must identify their rank, component and CG factor explicitly; do not reuse scalar normalization factors indiscriminately.

Preserve raw and projected estimates separately. For every projected estimate export the coefficient vectors and independently replay q_target† M q_source. Use the same fixed vacuum-to-phi norm when the intended quantity is the same raw normalization; a separately projected denominator must be labeled as a changed definition. Record state phases as arbitrary unless a complete phase convention is enforced. Require finite values, same-g/payload/source bindings, residual gates, signed reverse checks where applicable and known unchanged channels reproduced within numerical tolerance.

An independent small-N actual test should exercise expanded singlet selection and at least one non-primary raw scalar without renaming it by energy order. Independent Python replay should reconstruct lowering masks, angular weights, K2/projected-H diagnostics and OPE ratios from exports. Negative tests should reject old g, missing required target rows, falsely certified frontier, changed input SHA and swapped raw/projected state identities. Existing valid spectra must remain byte-identical.

## Disposition

**PASS for the authorized gated OPE calculation and dependent primary analysis.** Final source review and existing actual N4/N6 export replay passed. The jobs must retain the reviewed low-N, independent-verification, immutable-input and afterok gates. The parent owns deployment checksum closure and submission. No new spectrum is requested and no completed N12 extended result, physical parity assignment, unique S-prime/S-double-prime list or exact CFT certification is asserted.

## Independent formula review

Both proposed formulas are correct under the conditions below. I independently derived them from radial-quantization conventions P_i†=K_i, [D,P_i]=P_i, [K_i,P_j]=2 delta_ij D−2 M_ij and [M_ij,P_k]=delta_jk P_i−delta_ik P_j. The standard radial-adjoint/conformal-algebra framework and scalar null-state exception are documented in [Simmons-Duffin, TASI Lectures on the Conformal Bootstrap](https://arxiv.org/abs/1602.07982). The following derivations and numerical substitutions are this review's own calculations.

### Raw-state spectral norm asymmetry

For a normalized raw energy eigenstate j, define

    S_Lambda(j) = sum_lf [(2lf+1)/(2li+1)] c† G_lf,j c,
    W_minus(j) = sum_lf,t:Et<Es−tau weight * |M_tj|²,
    W_equal(j) = sum_lf,t:|Et−Es|<=tau weight * |M_tj|².

Here G is the full-Hilbert image Gram within that angular output sector, not the Gram of overlaps onto the saved eigenstates. With complete angular coverage and complete lower/equal target bands,

    S_Lambda − W_equal − 2 W_minus = W_plus − W_minus.

This is spectral orthogonal decomposition, so no saved high-energy completion is required: the full image norm supplies the remaining upper weight. It does require all equal-band and lower states. Require the saved target frontier to lie strictly above Es+tau with terminal cluster closure. Do not subtract just the same-L diagonal: accidental/true degeneracies across every allowed angular channel and all states in the equal band also count. Missing lower/equal states incorrectly inflate the inferred upper weight.

If Lambda=P+K and its spectral upper/lower parts are the conformal P/K, then

    W_plus − W_minus = sum_i <[K_i,P_i]> = 2d Delta = 6 Delta (d=3).

The rotation term in [K_i,P_i] vanishes because M_ii=0. An added energy-preserving rotation component in Lambda is instead part of W_equal and must be removed through its whole norm, including interference with any other equal-band part. No arbitrary fitted-mu subtraction is needed once the full equal projection is removed. The project's same-L identity ambiguity is thereby separated from the spectral asymmetry, provided the equal-energy band is genuinely complete.

For this finite-N fitted local Lambda, comparison with6Delta is a **conformal-algebra diagnostic**, not an exact numerical identity, proof of primary status or reason to tune coefficients again. Extra nonconformal transitions or energy shifts may spoil the equality. Report S_Lambda, W_equal, W_minus, inferred W_plus, absolute difference and relative/scaled difference separately. At vacuum Delta=0 use absolute difference or divide by max(1,|6Delta|), never Delta. At finite tau, report that the decomposition uses an equal-energy tolerance band.

Use all C2 target rows in the spectral sums, or demonstrate that the generator preserves C2 to the required tolerance; otherwise leakage into a different represented sector must not be silently counted as unseen raising. Include every allowed angular channel: L0→L1, L1→L0/L1/L2, L2→L1/L2/L3 with the already validated weights. Full image norms restricted to one angular output alone cannot be compared to6Delta.

The stored Gram has candidate indices p,q for a fixed source j, not cross-source indices. Therefore this diagnostic is valid for those raw eigenstates only. A Q mixture requires cross-source image products <Lambda_p psi_i|Lambda_q psi_j>, which cannot be recovered from the existing per-source Gram. Do not substitute a weighted sum of diagonal Grams. Large calibrated coefficients also require finite/PSD/cancellation checks: show separate contributions or a roundoff-conditioning bound and report any tiny-negative correction explicitly.

### Normalized scalar level-two descendant

For a normalized scalar primary |S> with K_i|S>=0, M_ij|S>=0 and Delta=Delta_S, set A=Delta+1−d/2. Directly commuting gives

    K_i P²|S> = 4 A P_i|S>,
    sum_i ||P_i|S>||² = 2d Delta,
    ||P²|S>||² = 8d Delta A.

Consequently, for |chi>=P²|S>/sqrt(8d Delta A),

    sum_i ||K_i|chi>||² = 4 A = 4(Delta_S−1/2),  d=3.

The Delta in this formula is the parent Delta_S, not Delta_chi=Delta_S+2. Require a nonzero descendant norm. The identity Delta=0 and a scalar saturating Delta=(d−2)/2 have null descendants, so the normalized-state formula cannot be applied there by dividing zero by zero. This is the total three-component Cartesian norm, which matches the project's reduced scalar weight3 convention.

At the actual calibration Delta_S=2.8158406962955116, the prediction is9.263362785182046. Raw index12 gives8.989444742912884, difference−0.273918042269162 (about−2.957%). Combined with the independently reported gap mismatch and daughter chain, this supports a finite-N level-two-descendant comparison. The parent-derivative normalization was used to calibrate Lambda, so the level-one magnitude is not an independent check; the level-two magnitude adds evidence but does not remove the fitted-generator or finite-N limitations.

### Scalar insertion ratio for the same descendant

The proposed ratio is also correct under a stronger operator-identification assumption. For identical external scalar primaries and a normalized primary S, place the outgoing phi at radial infinity and the inserted phi at a unit vector n. The three-point dependence on the position x of S is

    <phi(infinity) phi(n) S(x)> = f / |n−x|^Delta_S.

Taking the x Laplacian at0 produces Delta_S(Delta_S+2−d) times f. Dividing by the normalized level-two descendant norm above gives in d=3

    |<phi|phi(n)|normalized P²S>| / |<phi|phi(n)|S>|
      = |Delta_S(Delta_S−1)| / sqrt(24 Delta_S(Delta_S−1/2)).

Angular averaging to the scalar harmonic preserves this result because the derivative at x=0 is independent of n. The expression uses the parent dimension and excludes null descendants. It presumes the microscopic Gamma2 insertion is proportional to the pure conformal phi operator, that the outgoing state is the same normalized phi primary, and that the cylinder/unit-sphere radial mapping applies. The common operator/component normalization cancels in this ratio; generic higher-operator admixtures do not. Therefore use the prediction as a finite-N diagnostic with those assumptions stated, not as a hard residual tolerance or an exact identity of the density operator. If the S amplitude vanishes, report the two amplitudes instead of forming an unstable ratio. Signs additionally require a coherent parent/descendant phase convention; the stated magnitude ratio avoids that unsupported assumption.


## Implementation review and independent raw replay

The OPE design explicitly extends the same saved L0/L1 eigensystems, reuses old complete operator columns, fills real rank0 Hermitian partners, independently reapplies vacuum/phi columns, and computes rank2 amplitudes from raw phi with independent singlet reverse actions divided by sqrt(5). The rank2 factor sqrt(15/8) retains the validated original convention. Higher spin2 rows remain raw singlets, not newly certified stress-family primaries. Scalar projection thresholds are0.05,0.1,0.25,0.5; none is selected to force a primary count. Existing Julia issues (normalization dictionary shadowing `norm`, and an empty-state guard parenthesis) were reported to the owner for correction.

Reviewer script `review/replay_scalar_evidence.py` independently reconstructs raw scalar lowering from direct/reverse entries without importing the primary implementation. It checks lower-state indices, global frontier status, available full-Gram spectral asymmetries and both descendant formulas. It passes on old actual N12 inputs and actual N6 extended exports; receipts are `review/N12_original_scalar_replay.json` and `review/N6_extended_scalar_replay.json`. The highest N6 scalar remains incomplete despite all saved lowering rows being known because its full L1 spectral frontier is too low. This is a useful fail-closed case; no false zero or primary assignment replaces missing spectral coverage.

Verifier gaps identified before freeze: invariant Q plus the correct dimension is insufficient to establish the low-K2 eigenspace; Q_full must bind to embedded channel Q and its metadata; rank2 rows must bind to full-target indices/amplitudes; complete-Hilbert flags and terminal gaps must be recomputed; and the verification receipt must hash all consumed small exports to prevent changed matrices retaining stale PASS. These are verifier/receipt changes and do not require repeating unchanged Julia calculations. The final disposition must record their resolution and frozen tests.

Deployment review confirms actual N6 extension and verification before N12. Primary follows OPE with afterok, requires completed verified extended exports, and uses1 CPU/8GiB with a7GiB guard because it processes only small matrices. OPE uses96 physical CPUs,1450G and a1350GiB aggregate RSS guard. The updated monitor removes unsupported sstat --units=K and parses default unit suffixes. The exact production Python runtime passed15/15 Linux tests; the supplied real-cluster compatibility receipt shows a successful sstat read. CPU/RSS scopes remain explicitly separated; telemetry availability does not establish scientific completion.


## Final freeze and acceptance evidence

All verifier gaps listed in the implementation review are resolved in the frozen source: low-K2 subspace eigenvalues are checked; Q_full is matched column-by-column to embedded channel Q and energy/mixing/K2 metadata; raw/projected absolute amplitudes, literal normalization and state fields are recomputed; rank2 rows bind to full target amplitudes and original verified energy/C2 rows; complete flags and terminal gaps are recomputed; matrix/Gram coordinates are bounded and unique; N12 requires rank2 output. The OPE receipt hashes126 small artifacts per low-N run. Primary checks the exact verifier source SHA, the full artifact manifest, completion/N/g/source identities and imported calibration/norm before consuming extended data. An artifact change after verification is rejected. No expensive Julia action was repeated for these verifier-only repairs.

The actual N4 and N6 Julia calculations both exercised producer SHA895820a7dbc90bc3798d58f01c7dda1414067b09f216b0736aed2293cb592e60. The owner's `ope/tests/freeze_receipt.json` binds these actual runs, final verifier and six rejection cases. I independently ran `review/replay_pipeline.py` against reviewer-owned copies of those existing exports using the final source hashes. This replay runs OPE verification, the complete primary analysis, and the separate reviewer raw-lowering/full-Gram/formula script. All stages PASS and source hashes remained unchanged during execution. The durable receipt is `review/final_pipeline_replay.json`; detailed logs/results are in its recorded reviewer work directory.

| Actual test | Raw scalar/tensor rows | Raw spin2 singlets | Audited projected modes across four thresholds | Signed KK reverse error |
|---|---:|---:|---:|---:|
|N4, g=.95|7|6|29|1.75846e-17|
|N6, g=.95|11|6|30|3.04733e-17|

The three old leading channels phi-phi-S, phi-phi-T14 and phi-phi-stress are reproduced with zero reported double-precision difference in both N4 and N6. There are12 and16 nonvacuum raw ratios in these tests, respectively; these counts include descendants and are not counts of independent primary OPE coefficients. Final primary replays retain18 old threshold0.25 modes in each low-N case, of which5 fail the declared energy-alignment heuristic. The output correctly keeps their mixed-mode status. Original source counts39/40 and expanded raw lowering-complete counts44/55 refer to different sets and remain separately recorded.

Six deliberately corrupted exports were rejected by their specific guards: a high-K2 invariant subspace of the correct dimension, wrongly embedded Q_full, self-consistently falsified rank2 tower amplitude, a zero matrix index, a wrong absolute-amplitude field and missing required rank2 output. These are synthetic rejection tests, not additional physical data. See `ope/tests/negative_results.json`.

For production, the primary evidence criterion Delta-energy mixing<=0.05 and dominant raw-state weight>=0.8 is an explicitly reported heuristic, not a numerical theorem. Thresholds0.05/0.1/0.25/0.5 and calibration-direction perturbations are diagnostic sensitivity checks, not statistical uncertainties. Broad finite-N Ward defects remain reportable physical/model limitations; they do not justify silently changing calibration, deleting measured OPE rows or claiming exact conformal identities.

### Frozen reviewed sources

| File | SHA256 |
|---|---|
|ope/extended_ope.jl|895820a7dbc90bc3798d58f01c7dda1414067b09f216b0736aed2293cb592e60|
|ope/verify_extended.py|9f622d1f74b4071c6849d121075909be5dc9e0180e6255ace712ae17a599b21b|
|primary/primary_analysis.py|fb0e34656d9f8a80110425791b5b48a26e31d6ccca5a9e64e5d55bf8dc80e448|
|deploy/resource_monitor.py|78dd6f50075954ac6fc41528aeaf744283b21a1562831460c14bffdb6c128e27|
|deploy/run_ope.sh|617b221f26418237c7f487327e1b54356510703716660d274a1fda408fd73f50|
|deploy/run_primary.sh|9861b840efb4749fc37a2f8ceb04d46a1a60b8465ed6ec1a341017350402cfea|
|deploy/ope.sbatch|8c0c577925ee429d88ff9514ff4739035710331ab5e5e0b3caf1c32a275af8fe|
|deploy/primary.sbatch|5cfb2feb01736663472fbe5629b9990fbd2f905863c82731428cc6132dc787b0|

No remaining scientific implementation blocker for this frozen gated submission. Any later runtime-source change must be reviewed against these evidence scopes. Reviewer made no job submission and changed no old producer output.
