# Independent pre-release review of the scaling-dimension report

**Blind review verdict — formulas pass, with three reporting and verification issues to address before release.**

1. **Medium — Flagged control estimates appear indistinguishable from verified estimates.** `study/publish.py:40–45` plots every deep estimate with the same markers, regardless of `verified_low_modes`. The accompanying table distinguishes failures correctly, but the figure alone could imply verified convergence. Separate verified and flagged markers while retaining every attempt. Keep `depth2_matches` distinct from low-mode verification.

2. **Medium — The portable verifier trusts some derived fields.** `study/readback.py:161–170` checks control ratios against `dimensions.csv` and confirms the relationship between flags and verification status. It does not independently reconstruct the final gaps from raw control roots or validate `depth2_matches` against `cross-space.csv`. Coordinated changes to derived fields and manifests could therefore pass standalone readback. The upstream release verifier provides stronger protection. Either strengthen portable readback or narrow the verification claim at `publish.py:110–112`.

3. **Medium — Missing-value provenance is lost in the combined table.** `readback.py:139–142,171–174` validates calibration statuses but omits them from `DeltaS.csv`. The summary consequently conflates missing scalar roots, deficient reference rank and nonpositive denominators. Preserve the status columns and explain explicitly that N=2 lacks a second independent scalar **within the prescribed trial space**, while N=3 has no eligible two-column T calibration. Also identify the coincident pair/shared2 spaces at N=3,4 so agreement cannot be mistaken for independent convergence.

**Checks passed**

- The primary and alternative normalizations, scale ratio, vacuum substitutions and residual denominators agree with the approved definitions and producer schemas.
- Missing J/T second roots receive no one-column substitution. Nonpositive reference gaps retain their signs and produce undefined ratios.
- N=2 remains in the CSV and is intentionally excluded from residual and control figures.
- The Markdown correctly limits interpretation to conditional finite-size estimates. I recommend adding “finite-size conditional estimates” to the main title and reiterating that Ritz energy bounds do not establish bounds on gaps or scaling dimensions.

I found no evidence in the reviewed source of target-based root selection, selective size removal or an explicit claim to the true CFT dimension.

**Scope:** Static source review only. Git access was restricted, so I relied on dispatcher branch verification. No physical data, archives or runtime outcomes were inspected or verified. No code was executed or modified.

All three findings are addressed by the study exporter and portable verifier. The frozen numerical sources, tolerances, publications, and root choices are unchanged.
