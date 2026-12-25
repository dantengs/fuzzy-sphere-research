# Independent preflight of the extended components

**Conditional clearance to start `us1` with the latest working-tree sources.**

- Both audit and independent replay preserve high/low components and propagate weighted rounding sensitivity.
- Charge handling, contact indexing, zero-weight nodes and reflection checks are consistent.
- Production has no historical answer inputs. Group boundaries and authenticated matrix gates are consistent.
- A rank-fallback incompatibility found during review was corrected in the working tree. I rechecked the correction and confirmed all nine reviewed files remained unchanged on the final read.

**Limitations:** Independent replay reconstructs weighted quantities but relies on the matrix audit for zero-weight node validation. Git was restricted, so clearance applies to the corrected working tree, pending its inclusion in the frozen commit.

No scientific code executed, files modified, or physical outcomes accessed. Raw-outcome verification remains pending.
