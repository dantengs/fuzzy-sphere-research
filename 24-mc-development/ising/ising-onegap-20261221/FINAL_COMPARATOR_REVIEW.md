# Final independent comparator source review

**CLEAN. Release approved for synthetic checks and precheck.** No remaining release blocker for the frozen producer and verified input layout. After those checks pass, this comparator is approved for the frozen staged comparisons only, with independent locks and separate authorization at each transition. No stage outcome, execution permission or production approval follows from source review.

| Reviewed input | Pin or SHA-256 |
|---|---|
| compare_onegap.py | `101fab7bccb4049e18e8022d9f38e4efa0e6f44dd976c7f600b7d1225d0f15fc` |
| ED_REFERENCE_SCHEMA.md | `8315dab005f543e5b20d9c14bc12eeca8f8c0703b8da192ef57ddb638b61ffd6` |
| MC PLAN | `38209b06258dd66a9fd498a7298ffaf11b2af478` |
| ED source | `4b38d211788554bb598158ecfc089fcd439865bc` |

## Closure of draft findings

- **B1 and failed references** (compare_onegap.py:242–324,339–395). The 13-field finite row checks both absolute energy uncertainties and their sum. Asymptotic eta sums remain distinct. Projection uncertainties add. Authorized locked records preserve both support states and failure rows even on failed exit. Invalid references cannot pass.
- **B2 and B3** (399–495). Both fine trial diagnostics and clean MC execution are required for finite-setting positivity. ED positivity is independent. Each observable uses S=A only under the explicitly unverified contraction assumption. The conditional lower limit and agreement checks are separate from unconditional insufficient systematic control. Failed stages or inadequate projection cannot yield conditional resolution.
- **B4 and progression** (81–239,339–375,499–571). Fixed windows, paired deletion, ESS, zero-SE handling, phase and imaginary checks match the PLAN. Independent errors combine in quadrature. Warm and fine contrasts gate progression, intermediate depth contrasts remain descriptive. Failed, blocked and unrequested slots remain distinct. Fine ends in reporting only.

Operational reliance remains on truthful stage, stream and trial attestations. The parser checks support flags and positive interval endpoints but does not independently reconstruct support from the weight (269–274). This review assumes verified records from the pinned producer. No new statistical condition is proposed.

## Separate synthetic check

`check_compare_final.py` SHA-256 `ca33455741f3b07e261903f898dc6329ecd81cd75163667e331463b49e5a7b8b`. The script verifies the comparator digest, accepts its path as the first argument or uses a sibling copy, and uses only temporary artificial records. It covers explicit deletion, passing prefixes, failed and missing evidence, support preservation, projection and conditional decisions. Prepared for ROOT on epyc9755. No imports, tests, numerical work, jobs, result access or frozen source changes during review.