# Independent review of the C++ implementation

**Blind source review — mathematically sound. Conditional clearance for validation.**

Reviewed scalar_norm.cpp against both Python implementations, the theory and residual plan.

- **Fermionic signs and normalization** — CAR ordering, repeated-site transitions, contact coefficients, determinant normalization and shifted Hamiltonian agree.
- **Angular projection** — Doublet ordering, negative-entry masks, occupation matching and beta-integral factors are consistent.
- **CG recurrence** — Highest-weight construction, normalized lowering and even-parity reflection are correct and independent of the rational projector construction.
- **Contraction and cache** — Only the right insertion is fixed. The left insertion remains complete. Full-key cache checks and immediate copying protect against collision corruption.
- **Non-cheating** — No embedded spectra, external inputs, fitted answers or outcome-dependent selection found.

**Required safeguards before certification**

1. Lines 290–308 expose unchecked output buffers. Enforce capacity of `3*width²` doubles and four `uint64_t` counters, and reject nonfinite outputs.
2. Bound peak memory externally. The cache is bounded, but determinant maps and rotation buckets are not.
3. Independently construct the complete \(Du\) Gram matrix for the small-size comparison. `explicit.py` currently returns only \(G,H\), insufficient to verify every \(K\) entry.
4. Require Hermiticity for \(B\), and PSD for \(G,K\) and the combined block only.

The second traversal reverses contact rules and sorted outer states, but does not guarantee reversal of every unordered-map accumulation.

**Scope** — Dispatcher-verified branch relied upon because Git access was restricted. Static review only. No execution, writes, physical data or outcome verification performed.

The C ABI now checks both exact capacities and finite entries. The runner sets Slurm memory limits. The independent reference constructs the complete D images before contracting. Only contact order and the outer state order are intentionally reversed.
