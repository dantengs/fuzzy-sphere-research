# Independent preflight of the native3 build

## Verdict — Conditional GO for native3

The kernel and submission pipeline pass my blind structural review. **Hold the first submission until the separate reconstruction preflight is complete.**

### Findings by priority

| Priority | Finding |
|---|---|
| **P0** | `reconstruct.py` was absent at inspection. `campaign.py:73–76` freezes every module before the first submission, including audit modules. The dispatcher’s planned preflight must precede `pc1` preparation. |
| **P1** | `cap_audit.py:100–102,153–156` stores the return value of `inspect_study` without testing it. The reconstruction contract must raise on every failed check. A returned failure indicator alone would permit `verified=True`. |
| **P2** | `plan.md:17` requires at least 64 significand bits. `orbit.cpp:486`, `spectrum.py:47` and `cap_audit.py:45` accept 63. Align these guards with the frozen protocol. |
| **P2** | The ELF requires `GLIBCXX_3.4.29`. Compute-node compatibility remains unverified. Slurm resource validation does not load the library. |

### Independently verified evidence

All three local SHA-256 digests match `native3.json`.

| Artifact | SHA-256 |
|---|---|
| `build.py` | `64647a0e3666f6c396aa8e04c63077bd79eb8a7e81996c2341d53e987037f188` |
| `orbit.cpp` | `c30c2a0f11834d9618301c58de99f887b59eab8f2d6e6ce8c58c361e9cbe141b` |
| `orbit.so` | `5a7bca18f04b75d2a2a9e73d46280375fb3528a8f463c90f94a7a156cb1d0639` |

- Confirmed the 134,952-byte ELF is x86-64, exports `orbit_moments`, and uses immediate dynamic binding.
- Confirmed matching POPCNT compiler flags and the worker’s CPU-feature guard before library loading.
- Found no uninitialized C++ state or apparent template-width overflow. Native3’s additional layout checks compare both output components and all counters without replacing primary outputs.
- Checked all eight stage definitions, case coverage, unique labels, producer-to-audit mappings, resource limits, isolation, receipt binding and approval gates. No wiring discrepancy found.

### Integrity limitations

The alternate layouts share the same model and transition machinery. They cannot independently detect common mathematical defects. Likewise, `proof.py:88–94` authenticates the audit document and its digest but does not independently reconstruct its numerical claims. The separate reconstruction and post-test raw verification remain essential.

Git access was restricted, so I relied on the dispatcher’s branch verification. The double-build claim is supported by the receipt and builder source, without independent access to both build copies.

**Blindness preserved.** No scientific execution, physical data access, decryption, remote operations or writes occurred. No real-data verification has been performed.

No submission was made at this stage. The Python caller checks full mantissa equality and at least 64 significand bits including the leading bit, in addition to the compiled guard. Compatibility of the ELF with an actual compute node requires a runtime check.
