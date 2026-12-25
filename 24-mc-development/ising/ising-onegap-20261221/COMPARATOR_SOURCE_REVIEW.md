# Comparator draft review

**CLEAN. Draft blocked. Final hash review pending.** Reviewed compare_onegap.review-draft.py SHA-256 `0e3f786aebe62500e045f6d1a085960841d6cd84b91cb441428bd080eca12df5` against ONEGAP_PLAN.md at `38209b06258dd66a9fd498a7298ffaf11b2af478`. Static review only. No execution permission.

## Required fixes

1. Draft 31–32,386–435 vs PLAN 140–167. STEP_FACTOR=None disables conditional S=A, agreement and L. Enabling the branch would present conditional positivity as unqualified. Compute and label the scenario separately, keep unconditional projected resolution INSUFFICIENT_SYSTEMATIC_CONTROL and give each nonpositive screen its unresolved status.

2. Draft 319–334,405–409 vs PLAN 154–155. A failed fine trial still supplies main estimates. Gate finite-setting positivity on both fine trial diagnostics passing, leaving it undefined otherwise.

3. Draft 243–246,308–317,336–344 vs PLAN 102–104,129–130. ED failure or failed clean-exit attestation prevents retention of emitted target support flags. ED onegap.jl:134–155 emits both states before generic support failure. Preserve available flags and failure reasons from authorized, locked, verified evidence only, without accepting failed references or bypassing access controls.

For the first fix, retain per-observable S, projection and agreement, and the gap lower limit with its components. A failed projection remains insufficient. Step compatibility alone cannot establish halving of bias, particularly for a difference of energies.

## Interface alignment already pending

ED `4b38d211788554bb598158ecfc089fcd439865bc`, onegap.jl:98–116,133–155 emits 13 finite fields including the tag. Draft 282–289 expects 12. Parse trailing ue, uo, ug, require finite nonnegative values and ug = ue + uo. Keep target eta separate. Preserve the literal absent_or_unresolved category where ED cannot distinguish its causes. Resolve draft constants and release locks (13–18,445–448) only through final review.

## Checks that match the PLAN

- Lines 20–30,103–235 implement ordered discard/retained input, paired ratio deletions, all four windows, phase, bias, deletion, SE ratio, halves, imaginary means and direct lag ESS. Constant or untruncated series fail ESS. Zero-SE diagnostic differences must vanish. Energy SE must be positive. The halves screen is diagnostic and required.
- Lines 302–383 combine independent trial and stage SEs in quadrature, add absolute ED errors, preserve signed projection changes, and gate equal-beta, warm and fine comparisons separately. Stream identity and independence rely on verified external metadata, since scalar rows carry no seeds. Shared-reference contrasts remain correlated.
- Lines 451–503 distinguish failed, blocked and later unrequested stages. A failed prefix cannot advance. A complete fine prefix permits reporting only. Keep failed diagnostic details separate from usable claims.

## Synthetic check

New unexecuted `check_compare_onegap.py`, SHA-256 `6d6b2d30cdf5ebd82df4915f210d8b722eebb6e31fdc566b92ca30b1551595ab`, takes the final comparator path and its SHA-256. Artificial inputs only. Covers explicit leave-block ratios, uncertainty addition, invalid ED rows, zero variance, zero-SE screens and missing pilot data blocking warm. It expects the final 13-field ED layout and current draft helper, attestation and report keys. Recheck those names at final delta review. No sampler, real records or jobs used.