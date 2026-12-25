# Review of the requested finite-size comparison

**Verdict — Conditional PASS for descriptive sharing.** Independent raw-file sign-off remains incomplete.

- The implementation follows the declared grid, calibration formulas, missing-value rules and fixed primary settings. I found no evidence of selective omission or result-dependent tuning.
- The independent checker reconstructs all 1,920 points, 1,728 adjacent comparisons and 192 tracks using rational arithmetic and byte-level comparisons. The supplied pre- and post-commit checks passed.
- I independently matched all five source and input-receipt hashes and the trend receipt SHA-256 `efd84b254efd2830c8fe5fd5c48c680af372421ee1e90c5a26693ceff0512cfc`.

**Reporting caveat.** Retain the adjacent-table flags alongside the five-size summary. Endpoint changes can span missing intermediate points. Describe the analysis as post hoc and conditional, without claiming convergence, statistical significance or an infinite-size limit.

**Verification limitation.** Sandbox provisioning and approval failures prevented independent hashing of the two CSVs. I relied on the dispatcher’s branch verification and supplied masked checker evidence. Full independent raw-output approval remains pending.

Blindness was preserved. No scientific code was executed or files modified.

## Dispatcher resolution of the CSV check

The [independently authored program](../../../../../../04-so3-ritz/20261215-ising/experiments/so3_deep/study/verify_trend.py) was run on the actual pinned source archives and both original CSVs before and after the receipt (`trend1.json`) was committed. A separate Windows SHA-256 pass over both stored files also matched the independently inspected receipt. This establishes raw-output byte equality and the reconstructed arithmetic without dependence on the reviewer's shell access.

~~~text
SEALED trend1 efd84b254efd2830c8fe5fd5c48c680af372421ee1e90c5a26693ceff0512cfc
PASS 1920 1728 192 efd84b254efd2830c8fe5fd5c48c680af372421ee1e90c5a26693ceff0512cfc 0
PASS 1920 1728 192 efd84b254efd2830c8fe5fd5c48c680af372421ee1e90c5a26693ceff0512cfc 1
adjacent.csv 5cadd16be9f603431d2641db87cbd0d20db6cf9f8f56ef1527ef1ae3a27f272e
N8-N12.csv e97b33cbe8f1830e9dd9171d240c8c663f800bdc9a007dd11f0f7885e86fab2e
~~~

Publish both tables together. Neither change in a truncated energy ratio nor agreement across settings is evidence of an exact trend.
