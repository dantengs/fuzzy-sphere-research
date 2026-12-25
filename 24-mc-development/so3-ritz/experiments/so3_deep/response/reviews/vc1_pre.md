# Preflight vc1 held before submission

**HOLD — one material verification gap before launching frozen `vc1`.**

The measurement implementation and input isolation passed my static review. The remaining blocker concerns the frozen numerical acceptance rule.

### Material blocker

plan.md:45–49 (`plan.md#L45`) requires agreement between the two transformed-spectrum constructions.

- observe.py:135 (`observe.py#L135`) discards transformed roots beyond the selected S, J and T roots.
- independent.py:113 (`independent.py#L113`) consequently compares only those selected roots.

Both implementations check monotonicity across their full spectra. Their mutual agreement is only checked for the selected roots. A discrepancy elsewhere in the retained spectrum could pass.

I recommend comparing both complete retained spectra at the frozen tolerance before truncating the reported roots, then freezing a fresh submission. The verifier sources are already committed to the current measurement manifest.

### Checks passed

| Check | Status |
|---|---|
| All 35 source commitments | Matched |
| All 17 input archive members, types, permissions and hashes | Matched |
| Three independently reconstructed freeze pins | Matched |
| `pins.json` versus `tested.json` | Identical |
| Both approved capped anchor receipts and proof bindings | Matched |
| Measurement input isolation and explicit control separation | Passed |
| Native ELF identity and exported ABI | Passed |
| Operator signs, shifts, unrestricted second insertion and mixed-moment orientation | Passed static review |
| Connected response, cluster handling, fidelity and transformed-pencil algebra | Passed static review |

I found no reference injection, target-value substitution or evidence of manipulation in the inspected inputs.

### Evidence

- Frozen commit `ae923378726c38d9b617d7e9b5ae8e8fdc28b423`
- Manifest SHA-256 `177dded0a7cffc52e953bea3fdd7af56b39e9b4a25651a56a72a6cb83aa2de31`
- Input archive SHA-256 `ee83ac9b84faf37013cdd950243ec35215dd00bdd8d7b38cc6f575c56b8ce4d0`
- Native library SHA-256 `3cdfe8937506be26e23bd626f0d12a523e2a65961ac2502eaa8cf2dcca49d90d`

Git was restricted, so branch verification relies on the dispatcher. I independently checked the working files and permitted evidence using read-only byte access and in-memory integrity checks.

No scientific code was executed, no physical outputs were inspected, and no files were modified. **Real-data verification remains outstanding.**

The input check stopped here before any Slurm submission. The unchanged archive and manifest are retained in scratch/so3_response/vc1. The complete-spectrum check will be mandatory for all groups under a fresh submission label.
