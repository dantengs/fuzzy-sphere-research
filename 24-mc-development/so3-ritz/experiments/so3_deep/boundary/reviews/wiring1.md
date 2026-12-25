# Preflight staging review of the first request

**Readiness: HOLD before freezing.** Two audit gaps need correction.

- `border_audit.py:192` calls `cap_audit.assess()` directly, bypassing `validate_row()` and its independent parent dimension and analytic normalization checks.
- `plan.json:815–832` and `border_audit.py:243–244` declare explicit-control checks for the final group despite having no explicit workers. `proof.py:88–93` accepts that declaration without independently checking assessment coverage.

**Verified:** Exact membership across all 26 job labels, separate producer payloads, prescribed resource limits, output shielding, and staged release approvals. No external numerical inputs or solver feedback identified.

The builder, both C++ sources and library match `native1.json`. Library SHA-256 is `6a99df5bf3ae5f4539f50c6baf123d016e49dc9334668eca547d3302e344694f`.

Git verification relied on the dispatcher. No scientific code, library loading, tests, or outcome inspection occurred. Runtime and raw-outcome verification remain pending.

## Disposition

The parent dimension and normalization checks have been reinstated for each numerical path. zf1 has neither an explicit worker nor an explicit or cap-scan verification claim. The live proof independently enumerates the required rows for each N and comparison type. Common-start checks are identified by actual size coverage. No numerical submission preceded the correction.
