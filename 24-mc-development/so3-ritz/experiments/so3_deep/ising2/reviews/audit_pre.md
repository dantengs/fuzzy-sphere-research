**Verdict: BLOCKED pending corrections.** Independent, source-only review using the dispatcher’s branch confirmation. No scientific execution or real-data validation was performed.

### Blocking findings

1. **Reference memory budget** — `total.py` and `reference.py:102–169` allocate dense annihilation and pair tensors simultaneously. At the largest planned size, their combined allocation exceeds the 4 GiB job budget. Both implementations also violate the frozen sparse-contraction requirement. Use sparse spectator-index contractions or bounded chunks and establish a peak-memory bound before submission.

2. **Inconsistent rank criteria** — `trial.py:186–191` and `total.py:300–307` compare QR diagonal magnitudes, while `replay.py:130–135` compares singular values of the triangular factor. These criteria are mathematically inequivalent. Freeze one definition and implement it consistently across all three paths.

3. **Decision verification gap** — `evaluate.py:289–309` independently reconstructs spectra and jackknife statistics but applies the final classification only to the original statistics. Numerically close values can fall on opposite sides of a strict threshold. Independently classify the reconstruction and require exact agreement of every decision flag. Preserve discrepancies as audit failures.

4. **Audit integrity** — `ischeck.py:23–46` relies on removable Python assertions, including its own debug guard. Replace critical assertions with explicit exceptions. `proof.py:113` accepts any nonempty acceptance dictionary. Validate its exact schema, Boolean consistency and failure codes. Keep technical verification separate from scientific acceptance and enforce the mandatory campaign-wide gate.

### Floating-point equality

For independently computed numerical identities, use finite, shape-checked absolute-plus-relative residuals within the frozen audit tolerance. Maintain exact comparisons for integer grids, counts, metadata, hashes and discrete decisions. Exact symmetry remains appropriate where guaranteed by construction.

The deliberately saturated control makes deterministic equality particularly sensitive to rounding. Use independently verified algebraic identities or a predeclared higher-precision diagnostic to investigate discrepancies. **Retain every original classification**, including variational bounds, nonincreasing energies, rank thresholds, bias and denominator requirements. Never introduce an acceptance epsilon or retroactively rescue failures.

### Checks that agree

The operator conventions, trial-column ordering, archive shapes and dtypes, sampling streams, paired deletions, joint covariance, coordinate ordering and Bonferroni contrast count are mutually consistent on static inspection. Extended-precision availability should additionally be checked before launching producers.
