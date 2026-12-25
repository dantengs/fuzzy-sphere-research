# Independent verification of the fixed and tuned comparison

**Fuzzy1 retrospective review — PASS for technical integrity, with qualifications.** Blindness was maintained throughout.

### Independently verified

- All four bound source and receipt files match their recorded SHA-256 hashes.
- All three CSVs match their receipt hashes, using byte-only verification without decoding any rows.
- The public revision, three public input hashes, capped archive hash and manifest hash agree across the authorized sources.
- The receipt matches both supplied checker runs.

**Receipt SHA-256**

`486f54452cbe7e3d87cd8a1175e935e69fae0e445d8ecbd203cced27680f6039`

The comparison formulas, signed discrepancy decomposition, fixed-grid coverage, separate tuned series and predetermined capped selection are consistent with the protocol. The independent checker uses exact rational arithmetic. I found no solver-feedback path, result-dependent selection or numerical formula bug in the reviewed comparison code.

### Qualifications

| Finding | Assessment |
|---|---|
| `fuzzy.py:101–103` | Tuned discrepancies are combined into one maximum and flag. Individual signed discrepancies are unavailable in that output. |
| `fuzzy.py:125` | Original row flags are preserved, but separate cross-threshold sensitivity flags are omitted. |
| `verify_fuzzy.py:87–105` | The numerical tolerance permits sufficiently small signed errors to become zero. Exact discrepancy preservation is enforced only for the aggregate `diff` field. |
| `fuzzy.md:9–10` | Absolute-energy convention equivalence and the separate literature comparison remain outside this verification. |

None of these findings establishes manipulation or invalidates the verified receipt.

**Verification boundary:** The supplied pre-commit and post-commit checker passes support raw-data verification. I independently verified the authorized artifact hashes and implementation, without rerunning the checker or accessing upstream physical data. Git access was unavailable, so branch verification relies on the dispatcher as authorized.

No files were changed, scientific code executed, or physical outcomes inspected.

## Additional dispatcher checks

An independent blind reviewer supplied verify_fuzzy.py. The only change to that code was safe traceback line numbers on error. The dispatcher ran the following checks on the complete archived inputs in an isolated interpreter, including a second pass after the receipt was committed.

    python -I -B -S experiments/so3_deep/study/fuzzy.py
    0
    SEALED fuzzy1 486f54452cbe7e3d87cd8a1175e935e69fae0e445d8ecbd203cced27680f6039

    python -I -B -S experiments/so3_deep/study/verify_fuzzy.py
    0
    PASS fixed=160 joins=192 tuned=8 matched=8 sha256=486f54452cbe7e3d87cd8a1175e935e69fae0e445d8ecbd203cced27680f6039 committed=0

    python -I -B -S experiments/so3_deep/study/verify_fuzzy.py
    0
    PASS fixed=160 joins=192 tuned=8 matched=8 sha256=486f54452cbe7e3d87cd8a1175e935e69fae0e445d8ecbd203cced27680f6039 committed=1

PowerShell independently recomputed the three exported SHA-256 hashes. They match the recorded output digests. No physical results were displayed during either run.
