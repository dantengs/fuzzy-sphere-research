# Post-run distribution review and exact scope of first smoke test

**Verdict — Partial clearance.** The standalone v2 distribution, synthetic evidence and calibration equivalence pass review. Full independent raw-output equivalence remains unverified.

### Verified

| Check | Result |
|---|---|
| Actual distribution ZIP | PASS — all 29 members, CRCs, paths and SHA-256 entries |
| Source integrity | PASS — 26 direct byte comparisons and all 16 V1 source pins |
| Synthetic evidence | PASS — all 12 stdout/stderr hashes and 12 individual test records |
| Clean-directory CLI | PASS — recorded job `29683`, Python `3.9.25`, successful completion |
| Calibration equivalence | PASS — exact digest match against `bs_check4` |
| Replay integrity | PASS — five matching raw-output digests and reconstructed audit digest |

The exact contraction correctly enforces \(0\leq z^TGz<10^{-18}\) using rational arithmetic on the floating-point defect. The production solver checks exact Gram pivots and null-space compatibility. The independent global positivity check remains tolerance-based.

### Concrete findings

1. **Raw-output verification gap.** portable_check.py (`portable_check.py#L62`) records matrix, CSV and ZIP digests, but the approved proof supplies only a directly comparable calibration digest. The matrix payload also omits the `n` field present in the original worker representation. Full matrix and eigenvector equivalence cannot be certified from these receipts.
2. **Incomplete CSV validation.** portable_check.py (`portable_check.py#L54`) permits duplicated space rows and omits checks of vacuum, gaps and scale columns. Require exact ordered space coverage and every exported field.
3. **Weak overwrite test.** release.py (`release.py#L72`) uses `README.md`, which independently fails the extension check. An existing valid `.csv` destination would isolate overwrite protection.

I found no evidence of embedded physical answers, target-dependent root selection or historical-data access in the distributed solver.

**Verified distribution SHA-256**

`ffd482892b5743b27b2a1382cab403f8ff217066f762143447075428fadc23be`

Git access was restricted, so I relied on dispatcher branch verification. The separate `reviews/bs_check4.json` approval was absent. I verified available technical evidence without decrypting or inspecting physical data, executing scientific code, or modifying files. The prior failure record remains intact.

The following test portable2 retains the exact same release ZIP. It checks existing valid CSV refusal, exact header order, all fields, all five spaces, and produces digests of complete pole rows including N, cost, all roots, coefficients and weights, and of the entire audited subset of anchor points. Verified raw comparisons are mandatory in publish_block.py.
