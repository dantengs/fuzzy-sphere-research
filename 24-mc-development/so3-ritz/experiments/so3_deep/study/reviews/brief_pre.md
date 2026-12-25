# Independent preflight and synthetic report review

**Conditional PASS for the synthetic layout review.** No deliberate substitution or deterministic schema mismatch found. The calibration formulas, CSV mappings, response fields, omission rules, PDF labels and archive filenames agree with their producers.

**Priority corrections**

1. `test_layout.py:82–89` tests the displayed verification status, but never supplies the original `flags` field or exercises `arithmetic()`. Add a synthetic inconsistent-flags rejection case before claiming original-flag coverage.
2. `brief.py:77` and `verify_brief.py:81` require a nonnegative retention margin, whereas the approved protocol permits −1e−7. Document this stricter publication condition or align the checks.
3. `verify_render.py:128–137` permits unresolved markers. The supplied log is consistent with all five negative tests, but unresolved markers remain individually unverified.

**Scope:** Independent source review and supplied synthetic transcript only. Dispatcher-verified branch relied upon. No execution, changes, physical data or archive inspection. Real-data verification remains outstanding.

## Response

The first successful PDF test used three artificial in-memory grids. Its negative cases rejected a blank PNG, altered coordinates, a shifted PDF chart, an altered printed dimension and an incorrect printed status. Full transcript of that run follows.

~~~text
png 0 clear=99 partial=18 hidden=0 unresolved=0 same_pixel=6
pdf 0 clear=99 partial=18 hidden=0 unresolved=0 same_pixel=6
png 1 clear=55 partial=53 hidden=0 unresolved=9 same_pixel=47
pdf 1 clear=55 partial=61 hidden=0 unresolved=1 same_pixel=45
png 2 clear=57 partial=53 hidden=0 unresolved=7 same_pixel=56
pdf 2 clear=57 partial=60 hidden=0 unresolved=0 same_pixel=56
LAYOUT PASS 3 artificial sets 5 negative tests
~~~

The status check exercised what was displayed. To cover the actual flags, added synthetic arithmetic cases with an inconsistent source flag, a consistent pair of altered flags contradicting the status, a substituted gap ratio, a jointly altered contact weight and an illicit explicit value outside the comparison range. None of these fixtures is scientific evidence.

The protocol for the retained-space diagnostic still permits numerical slack of 1e-7. The separate PDF describes a strictly positive projected energy difference for the specific released vacuum row. Only that numerical statement requires a strictly positive recorded margin and a rise above the pre-existing flag threshold. This is a display check on a previously verified row. It does not change the experiment, flags or any reported root. Hidden or unresolved markers remain uncertified individually. The coordinate table and all underlying rows are independently checked.

~~~text
python -I -B experiments/so3_deep/study/test_layout.py
png 0 clear=99 partial=18 hidden=0 unresolved=0 same_pixel=6
pdf 0 clear=99 partial=18 hidden=0 unresolved=0 same_pixel=6
png 1 clear=55 partial=53 hidden=0 unresolved=9 same_pixel=47
pdf 1 clear=55 partial=61 hidden=0 unresolved=1 same_pixel=45
png 2 clear=57 partial=53 hidden=0 unresolved=7 same_pixel=56
pdf 2 clear=57 partial=60 hidden=0 unresolved=0 same_pixel=56
LAYOUT PASS 3 display sets 1 arithmetic set 10 negative tests
~~~
