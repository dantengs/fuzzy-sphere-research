# Preflight findings before first submitted group

## Independent blind review — HOLD rs1

I found no mathematical or C++/Python interface defect that prevents generating the matrices. **I recommend correcting the verification gaps before freezing rs1**, because the campaign locks the audit source across subsequent stages.

### Blocking findings

1. **The independent small-system residual tolerance is missing.**
   plan.md:40 (`plan.md#L40`) specifies a separate \(10^{-7}\max(1,r^2)\) comparison. norm_audit.py:113–157 (`norm_audit.py#L113`) incorporates the explicit discrepancy into the sensitivity budget and then tests agreement against that same budget. This makes the agreement check largely automatic. Require both stream residual squares to independently satisfy the prescribed tolerance against the explicit result.

2. **The final proof does not independently verify the reported residuals.**
   proof.py:75–91 (`proof.py#L75`) authenticates raw matrices, metadata, input hashes and the assessment digest. It never independently reconstructs `states`, signed residual squares, sensitivity classifications or ratios. An incorrect diagnostic calculation could therefore receive a valid proof. Add a separate sealed reconstruction using the authenticated raw matrices and approved coefficients.

3. **Strict ordering of V2 access is incomplete.**
   engine.py:265–300 (`engine.py#L265`) decrypts, parses and stages all verifier inputs before the matrix checks begin. The numerical verifier itself follows the intended reading order, and the production workers receive no V2 inputs. However, the stronger plan requirement would need a separate matrix-validation gate before staging V2 data.

### Mathematical and implementation review

| Component | Assessment |
|---|---|
| Single fixed right insertion with unrestricted left action | Correct |
| Shifted Hamiltonian and full residual formula | Correct |
| Fermionic transition signs and doublet rotation integral | Correct |
| Highest-weight construction and lowering recurrence | Correct |
| Explicit rational determinant calculation of full \(K\) | Correct |
| C++ buffer dimensions, ordering, types and cache lifetime | Correct |
| Scalar column selection and ordered-root reporting | Correct |
| Slurm resource requests and source-only production snapshots | Consistent by inspection |

I found no embedded physical answers, target-dependent root selection or assisted production inputs.

For larger sizes, the two stream calculations share substantial implementation code. Their agreement and the structural Gram checks cannot exclude a common error in the descendant–descendant block of \(K\). This limits the strength of any eventual certification.

### Technical evidence verified

I independently matched all three authorized V2 record-to-proof and proof-to-approval SHA-256 chains, including the approval document digests.

| Group | Pole job IDs | Receipt bindings |
|---|---|---|
| bs4 | 29677 | Match |
| bm1 | 29716 | Match |
| bl1 | 29770, 29768, 29769 | Match |

All five authorized receipts report `COMPLETED`, exit `0:0`. The stage wiring and eight inherited execution and configuration files checked against the approved source pins matched. All nine residual files remained unchanged during review.

Reviewed source SHA-256 prefixes:

- `plan.json` — `ebf4ca8b1ef0b070`
- `scalar_norm.cpp` — `9a33f4f1fdd06df3`
- `explicit_k.py` — `55ebf891ca0c929b`
- `norm_audit.py` — `a188acd2c857bcc6`
- `proof.py` — `7492c14f02e321b2`

### Verification limits

Git access was restricted, so I relied on the dispatcher's branch verification. No scientific code, compiler, tests or cluster operations were executed. Actual compiler permissions, shared-library loading, resource consumption and residual outcomes remain unverified. No physical results were accessed or disclosed.

**Disposition:** mathematical implementation passes static review. Campaign clearance and diagnostic certification remain withheld pending the verification corrections and an independent review of the revised source.
