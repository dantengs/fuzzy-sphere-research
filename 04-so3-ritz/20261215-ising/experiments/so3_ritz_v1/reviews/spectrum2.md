# Independent review of spectrum2

**Verdict: synthetic evidence passes, but publication clearance is blocked.**

| Check | Independent finding |
|---|---|
| `spectrum2` | ZIP SHA-256 `bb81f5adc1cad8cf4579a74b3069bf14c3a72c62b481bfb4d3cda5e45dfb3b19` confirmed. All 21 entries, CRCs, unpacked files and internal checksums agree. |
| Solver | All 11 solver, test and validation Python files match active source. Six recorded synthetic tests pass, with matching raw output digests. |
| Fraction parser | Correct exact conversion through `Decimal` and `Fraction`, including canonical-form rejection. The synthetic test covers a 5,001-digit integer, though large denominators remain untested. |
| `dimfixture2` | All 16 artifact hashes, 76 reconstructed CSV rows, Markdown tables and 363 plotted positions agree. |
| `vector1` | All six scalar artifact hashes and 210 plotted positions agree. |

**Two release issues**

1. **Definite scalar publication failure.** `publish_s.py:119–121` includes `plotcheck.py` in the manifest, while `verify_s.py:21–22,265–272` omits it and requires exact manifest equality. Publication will fail verification.
2. **Source drift.** Archived `dimensions.py` starts with SHA-256 `6fcf4a1a`, active source with `df7569cd`. Calibration logic is unchanged, but import and integrity checks differ. Active `publish_dimensions.py:150` requires `dimfixture3.json`, outside this review’s authorization. The supplied `dimfixture2` cannot certify that version.

I found no evidence of fabricated values, selective omission or manipulated coordinates. Negative-test rejection counts are documented but lack individual raw failure records.

**Blindness preserved.** I relied on dispatcher branch verification because Git was restricted. No project code, physical calculations, historical results or production data were accessed or executed. No files were changed.

The two blockers were resolved before publication. The scalar publisher binds plotcheck.py through the committed vector1.json test marker, independently of the exact source inventory in verify_s.py. The active release has a new identifier spectrum3 and its own fixture and review.
