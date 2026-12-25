# Independent prospective tabulation review

**Blind source review completed. I would request revisions before granting unconditional verification approval.** I found two numerical consistency issues, a partial-data reporting issue, and several limitations in the verification chain.

No physical results, archives, scratch files or historical reports were accessed. No tests or calculations were executed, and no files were changed. Git access was restricted, so branch verification relies on the dispatcher.

## Findings

### 1. High — Trial and population ratios use different arithmetic

- `so3_deep/paired/joint.py:62–71`
- `study/summary_tables.py:78–87,118–122`
- `study/verify_paired_tables.py:103–117,440–465`

The trial computes energy differences and the ratio in extended precision before conversion to binary64. The population calculation subtracts and divides directly in binary64.

Consequently, identical input energy triples can produce different recorded ratios. The two expressions are

\[
\operatorname{round}_{53}\left(
\frac{2\,\operatorname{round}_{64}(E_S-E_0)}
{\operatorname{round}_{64}(E_J-E_0)}
\right)
\]

and

\[
\operatorname{round}_{53}\left(
\frac{2\,\operatorname{round}_{53}(E_S-E_0)}
{\operatorname{round}_{53}(E_J-E_0)}
\right),
\]

with the first expression also subject to extended-precision division rounding. They need not agree near rounding boundaries.

Both exporter and verifier reproduce this discrepancy. It can enter `delta_minus_pop` and be amplified in `offset_sigma`, which is populated whenever the standard error is positive, including unresolved diagnostic rows.

**Fix:** Apply the same declared arithmetic to both sides of the comparison. Preserve the archived trial values and distinguish numerical-floor comparisons from statistically interpretable offsets.

### 2. High — Exact rational decisions can reject legitimate floating-point decisions

`study/verify_paired_tables.py:224–269,331–351,394–409`

The rational reconstruction is valuable, but several categorical assertions assume exact arithmetic and production arithmetic necessarily produce the same classification.

The clearest counterexample is the replica gate. Production uses

```python
z = abs(a - b) / math.hypot(se_a, se_b)
```

The verifier additionally requires

```python
(z > 4) == (diff*diff > 16*variance)
```

Suppose the floating-point hypotenuse rounds upward to \(h\), and the representable difference equals \(4h\). Production obtains exactly the acceptance boundary, while the exact squared comparison exceeds it. A valid production decision then fails verification.

Related cases occur at the low-signal and bias thresholds and the Fieller boundaries \(a=0\) and \(D=0\). Production explicitly permits limited discriminant roundoff in `joint.py:117–128`.

**Fix:** Replay the declared floating-point decision operations and separately evaluate the rational classification. Require agreement outside a justified rounding interval. Record boundary ambiguity separately without changing the frozen acceptance policy.

The verifier also assumes exactly 64 significand bits in `extended()`, whereas the production checks permit **at least** 64. Bind the actual precision metadata or explicitly establish the supported arithmetic contract.

### 3. Medium — Available partial energies disappear from paired tables

`so3_deep/paired/solve.py:89–94,136–142`
`study/summary_tables.py:95–109`
`study/verify_paired_tables.py:139–142,447–458`

When either sector lacks the required rank, `full["values"]` becomes `None`. Individual available roots remain in `diagnostics["channels"]`, but the exporter blanks all trial energy columns.

This case is structurally possible whenever the scalar basis has fewer than two directions. The population export already preserves available individual roots.

**Fix:** Export independently available full-ensemble energies from the authenticated diagnostics, or explicitly document that these columns represent complete joint tuples only. Keep unavailable ratios, joint uncertainties and accepted estimates blank.

### 4. Medium — Boundary nesting contains a stronger condition than the producer

`boundary/evaluate.py:167–184`
`boundary/check_nested.py:61–74`
`study/verify_boundary_tables.py:186–204`

Production assigns `UP_ROUNDOFF` to `split` using its comparison with `inside`. The supplementary gate and table verifier additionally demand that the same flag cover a direct comparison with `parent`.

Two individually subthreshold increases can have a cumulative increase exceeding the diagnostic threshold. Production then correctly emits no predecessor flag, while the supplementary condition rejects the row.

This restriction already exists upstream, so it introduces no additional discrepancy for records that genuinely passed that gate.

**Fix:** Distinguish predecessor and direct-parent diagnostics, or explicitly document the cumulative condition as an additional release requirement. Preserve the direct-parent hard tolerance.

### 5. Medium — The effect decomposition has an unconditioned absolute tolerance

`study/summary_tables.py:63–68`
`study/verify_boundary_tables.py:293–302`

The decomposition itself is correct:

\[
\Delta R =
\frac{2\Delta E_S-R\Delta E_J+(R-2)\Delta E_0}{j'}.
\]

However, a rounding error in the old ratio contributes an error proportional to \(j/j'\). The positive-denominator requirement alone provides no lower bound on \(j'\). Consequently, the fixed absolute residual requirement can reject a legitimate, poorly conditioned decomposition.

**Fix:** Check the identity using exact rational representations of the archived energies, then separately bound the floating-point decomposition error using the magnitudes of its terms and denominator.

### 6. Medium — Authentication is not bound across verifier invocations

`study/verify_extra.py:302–304,475–479`
`study/verify_boundary_tables.py:381–471`
`study/verify_paired_tables.py:513–591`

The offline verifier authenticates the release against pinned sources. Both subsequent table verifiers independently reopen the receipt and archive.

Their internal rereads detect changes during their own invocation. They do not establish that the archive is the identical object authenticated by the preceding invocation.

**Fix:** Have `verify_extra.py` return the authenticated archive digest and require that digest as an independently supplied argument to each table verifier. Alternatively, perform all checks against the same immutable in-memory archive.

## Checks that passed source review

| Area | Assessment |
|---|---|
| Boundary grid and ordering | Matches the producer, including overlap of explicit and common scans |
| Boundary CSV coverage | 972 all, 10 main, 50 effects, 18 explicit |
| Nested metric thresholds | Correct distinction between fixed parent cutoff and addition cutoff |
| Direct variance and flags | Correct placement, signed variance handling and missing-root padding |
| Boundary ratios | Correct shared vacuum, positivity conditions and ratio identity |
| Sensitivity | Correct primary-cut, first-leg baseline and comparison scale |
| Paired coverage | 500 all, 10 main, 1,280 primary deletions, 62,720 synchronized deletions checked |
| Jackknife covariance | Correct centering, weight, bias and shared-vacuum covariance |
| Delta-method errors | Correct joint, separate-sector and zero-gap-covariance expressions |
| Fieller algebra | Correct quadratic coefficients, discriminant scaling and endpoint identities |
| Primary eligibility | Correct pooled selection, replicate requirement, failure aggregation and report suppression, subject to finding 2 |
| CSV schema | Headers, column order, BOM, line endings and blank representation match |
| Archive schema | Expected JSON membership, receipts, manifest structure and producer/audit wiring agree with the declared exporter |

## Independence limitations

Some flags cannot be reconstructed completely from the summary JSON alone.

- Boundary `GALERKIN` flags are transferred from the upstream numerical audit.
- Paired deletion metric-edge flags and population metric-edge flags depend on upstream verification.
- Paired separation warnings are bounded using marginal uncertainties. Their exact reconstruction requires the covariance of the influence vectors, which the summary does not provide.

These dependencies are acceptable when the prior numerical audits are authenticated and their scope is stated accurately.

**Disposition:** The principal formulas and export layouts are consistent. I recommend resolving findings 1 and 2 before release, addressing the reporting and authentication gaps, and documenting the stronger boundary gate explicitly.

This is a prospective, independent source review only. Actual raw-output verification remains unperformed under the requested blindness restrictions.

## Disposition before the first export

1. Both ratios now use the 64-bit significand convention. The new runtime proof verifies the actual sample and reverse metadata. The verifier uses a separate integer implementation. Offsets in units of the error require a resolved row and, for the main comparison, a successful pair of replicas.
2. Only the authenticated decision made at the declared precision can be used. Independent rational reconstruction rejects disagreements outside the operation-specific rounding envelopes. The verifier reports the count and digest of cases at floating-point boundaries. Any such records must be reviewed separately. This does not change any estimator, uncertainty, eligibility rule or stored trial row.
3. Preserve the available roots and differences of incomplete tuples using the approved diagnostics. Joint uncertainties, the ratio and the primary report remain missing when not supported. Deleted samples record exactly the available joint output from the original worker.
4. The independent nested gate deliberately imposes the additional cumulative parent check. For split, the flag is assigned by the original code relative to inside. The additional gate requires that it also cover any direct parent increase above the warning tolerance. Increases above the hard tolerance invalidate the check in either comparison. This can block release of a technically legitimate row and never justifies adjusting it.
5. Check exact rational effect identities against the archived roots and bound floating evaluation separately by the conditioning of each contribution.
6. The authentication verifier now passes the pinned archive digest to the separate table verifiers. Both also re-read the receipt and archive. Each paired group carries the independently reviewed runtime evidence.
