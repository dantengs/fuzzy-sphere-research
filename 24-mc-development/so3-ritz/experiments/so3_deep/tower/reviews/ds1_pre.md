# Independent preflight for the first input snapshot

**HOLD — ds1 requires corrections before submission.**

The staged evidence passes integrity checks. I found three implementation issues.

| Severity | Finding |
|---|---|
| Blocking | `tower/proof.py:184` ends without a CLI entry point. `campaign.py:125` requires `proof.py live ds1` to return `VERIFIED ds1`. Subsequent stages will be blocked. The verifier is frozen, so fix and restage before submission. |
| High | `proof.py:77–92` authenticates provenance and upstream energies but trusts the worker’s `verified` flag. It never independently validates the reported diagnostic quantities, discrepancies or flags. |
| High | `dipole.py:126–170` omits direct cross-implementation comparison of normalized `z`. Normalized discrepancies can also abort the job despite the plan requiring preservation of sensitive cases. |

**Verified independently**

- All 24 pinned source and configuration hashes matched.
- All eight ds1 archive members and both upstream archives passed checksum and structural verification.
- Freeze and tested pins matched the independently reconstructed digest.
- Both input links bind exclusively to approved analytic trial jobs. No ED input or circular numerical dependency was identified.
- The two Hamiltonian constructions, dipole convention, connected amplitude and commutator formulas agree algebraically with the plan.

**Evidence** — commit `65b9ea687c49d2e0fa177bbead1af0401a95f31b`, manifest `05b7873e3ebb45028937209ef11e419b56d6078ffb9f77e6b4e32ffa207ef61c`.

Branch ancestry relied on dispatcher verification because Git access was restricted. No scientific code was executed, no files were modified, and no physical outputs were opened. Raw numerical outcome verification remains pending production.
