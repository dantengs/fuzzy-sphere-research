# Independent rendering and artificial layout review

**Verdict: Conditional approval for the rendering audit, with three gaps to address before release.**

- **Receipt binding.** Require `verify_final.py` to pass before and after committing the receipt, with identical archive and receipt hashes. `verify_render.py` authenticates the committed receipt but does not enforce those preceding checks itself.
- **Rendering coverage.** `verify_render.py:128–137` permits hidden and unresolved markers. Report these as unverified individually. Both synthetic negative tests target PNG. Add a corrupted-PDF test and verify the merged PDF’s chart page against the authenticated original.
- **Labelling and integrity.** `brief.py:196–197` contains fixed interpretive statements that the layout tests cannot substantiate. Independently check them against authenticated evidence before publication. Verify legends, axis labels, missing-value symbols and failure highlighting alongside the separate numeric text audit.

The supplied synthetic log is consistent with the test implementation. I found no deliberate data substitution in the reviewed rendering code.

**Limitations:** Source-only review and supplied synthetic transcript. Git access was restricted, so I relied on dispatcher verification. No production data, archives, scientific execution or file changes. Real-data verification remains outstanding.

## Follow-up on artificial inputs

The first attempt stopped at a missing local import path. The second stopped on a missing CJK font glyph (subscript zero). Added the artifact utility path and used supported text labels. These checks have no numerical solver input or output. The initial artificial test with two negative controls completed. Following the review, added a shifted vector-PDF negative control, clarified both scalar-calibration column headings and tied the vacuum statement to the recorded positive rise, original flag and projected upper bound. The report also checks the primary low-mode masks against the contact table.

~~~text
python -I -B experiments/so3_deep/study/test_layout.py
png 0 clear=99 partial=18 hidden=0 unresolved=0 same_pixel=6
pdf 0 clear=99 partial=18 hidden=0 unresolved=0 same_pixel=6
png 1 clear=55 partial=53 hidden=0 unresolved=9 same_pixel=47
pdf 1 clear=55 partial=61 hidden=0 unresolved=1 same_pixel=45
png 2 clear=57 partial=53 hidden=0 unresolved=7 same_pixel=56
pdf 2 clear=57 partial=60 hidden=0 unresolved=0 same_pixel=56
LAYOUT PASS 3 artificial sets 3 negative tests
~~~

The fixtures intentionally include coincident markers. No artificial images or data enter any actual report. Both the ZIP and the receipt digest must be unchanged across the commit, followed by separate real marker verification, a visual review and the printed-table audit.
