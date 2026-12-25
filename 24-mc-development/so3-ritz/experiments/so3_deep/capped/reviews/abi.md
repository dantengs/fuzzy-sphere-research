# Independent post-test audit of loader and CLI

**Verdict — GO for the loader, numerical solver and standalone CLI within the reviewed scope.** No material physics defect or evidence of reference leakage, fitted targets or selective root substitution found.

| Check | Assessment |
|---|---|
| Slurm loader | PASS. Job `30264` records sealed loading and symbol resolution without kernel invocation. |
| Native integrity | PASS. Independently recomputed SHA-256 for the library, builder and C++ source. All match `native3.json`. Confirmed x86-64 ELF, immediate binding and exported `orbit_moments`. |
| Numerical safeguards | PASS. Mandatory high/low components, consistent provenance, deflation checks, joint positivity, signed residuals and effective 64-bit precision enforcement are present. |
| Explicit isolation | PASS. All three `charges.py` helper definitions match their originals exactly. The staged explicit inputs exclude the many-body eigensolver. |
| CLI | PASS. Fixed sector coverage, depths, cutoffs, common vacuum, missing-value handling and non-overwriting export are consistent. |

**Remaining qualifications**

- The standalone CLI uses one quadrature leg and omits cross-cut sensitivity flags. The campaign comparison supplies those diagnostics. Its plaintext exports are unsuitable for blind production.
- Gap subtraction uses binary64 absolute energies despite retaining extended-precision shifted energies. Near cancellation could affect gap signs or ratios.
- The loader receipt establishes load compatibility on the recorded node. Independent scheduler authentication and native execution verification remain outstanding.

**Verified library SHA-256**

`5a7bca18f04b75d2a2a9e73d46280375fb3528a8f463c90f94a7a156cb1d0639`

Production clearance remains conditional on the separate reconstruction preflight. Git access was restricted, so I relied on dispatcher branch verification. Blindness was preserved. No scientific execution, physical data inspection, remote operations or writes occurred. 尚未进行真实数据核验。

The final CLI also rejects non-distinct or out-of-range sizes during argument parsing and checks the complete ordered list of packaged sources whenever SHA256SUMS is present.
