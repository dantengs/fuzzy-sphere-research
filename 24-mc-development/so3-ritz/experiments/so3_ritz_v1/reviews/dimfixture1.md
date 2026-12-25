# Independent review of dimfixture1

**Verdict: PASS for `dimfixture1` synthetic evidence and mathematical implementation.** No evidence of fabricated values, target-driven selection or hardcoded physical answers was found in the reviewed sources. Production publication remains separately subject to authentication.

### Independently verified evidence

All **17 SHA-256 identities matched** the manifest, covering five source files and twelve synthetic artifacts.

| Fixture | CSV rows | Plotted series counts | Missing crosses | Verdict |
|---|---:|---|---:|---|
| flat | 19 | 18/18/18/18/19 | 2 | PASS |
| slope | 19 | 18/18/18/18/19 | 2 | PASS |
| holes | 19 | 14/14/15/11/14 | 16 | PASS |

- Independently reconstructed all 57 CSV rows, both Markdown tables per fixture and the highlighted summaries.
- Verified all 250 data markers and 20 crosses against PNG pixels and decompressed PDF drawing instructions. Maximum PDF coordinate discrepancy was below \(5\times10^{-7}\) points.
- Axis labels, legends, reference lines and missing-data neighbors agree. In `holes`, the right panel correctly retains triangles at N = 2, 5 and 12 alongside missing-data crosses.

### Code and mathematical review

- The standalone CLI accepts distinct integers \(N\ge2\) in supplied order. The publication workflow independently enforces its fixed 19-size grid.
- The vacuum, J and T seed norms agree with independent projection algebra. In particular, the J norm reduces to \(Z N^2(N-1)/15\), and the T partial-trace subtraction has the correct coefficient.
- Rank selection, rational characteristic polynomial, stable radical subtraction, same-depth vacuum subtraction, missing-status propagation and downstream calibration are consistent.
- All **54 negative-test rejection paths** are logically valid. Each fixture exercises 13 CSV alterations and five additional corruptions. The manifest records aggregate rejection counts only, so individual historical rejection events cannot be independently authenticated.

### Actionable findings

1. **Strengthen graph validation.** `publish_dimensions.py:117–120` checks PDF and PNG signatures and image dimensions. Add semantic coordinate verification to publication. The reviewed synthetic graphs themselves passed.
2. **Bind publication to tested sources.** The publisher pins current Git sources and authenticated campaign evidence, but does not explicitly require matching `dimfixture1.json` source hashes.
3. **Expand synthetic coverage.** Add unequal positive calibration ratios and fractional, non-unit ratios. Current fixtures cannot expose every interchange of numerically coincident series.
4. **Large-N caveat.** `verify_dimensions.py:65–66` uses decimal integer parsing and formatting that can encounter Python’s integer-string digit limit at sufficiently large sizes.

The publication path genuinely requires committed proofs, review approvals, authenticated archives and remote revalidation. It retrieves full selected documents before exporting only vacuum, J and T moments.

Git access was restricted, so I relied on the dispatcher’s branch verification. No project code, simulations, network operations or writes were performed. **尚未进行真实数据核验。**

Dimfixture2 and dimfixture3 supply unequal calibration series and semantic vector/raster tests. The archive verifier uses exact large integer parsing.
