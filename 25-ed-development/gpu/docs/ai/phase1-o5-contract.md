# Phase 1 ordinary O(5) numerical contract

Status: frozen numerical-validation input. This is not physical acceptance.

The source contract is the ordinary six-flavour O(5) implementation at Git commit `f4f7e00955691f281a706ce8359bfc0bce75586a`. Its five vector flavours plus one singlet, filling `ne=N`, highest-weight sectors, Hamiltonian signs, `L²`, and `C₂(vector)=2` conventions are isolated from the four-flavour DQCP model.

The Hamiltonian tested by Phase 1 is

```text
H = density_terms - 0.197*gradient_terms - 0.0985*field_terms
```

because the source assembly is `density_terms - u1*gradient_terms + h1*field_terms` with `(u1,h1)=(0.197,-0.0985)`. This shared point was selected from the finite-size low-cost valley and is a calibration input, not an exact critical coupling.

## Frozen validation matrix

| Batch | Sectors | Contract |
|---|---|---|
| N=4 | `00p,00m,10p,10m,20p,20m,11m` | independent basis/H builds, dense matrix and every-column FP64 `H*x` |
| N=6 | same seven sectors | safe native CPU versus unmodified upstream CUDA; oversolve past the coarse comparison limit and retain only complete clusters |
| N=7 | `00m` only | request 128 states and validate labelled complete clusters below the 96-state comparison limit |

Coarse published counts are `48,96,48,48,48,48,24` in the sector order above. At N=4 they are recorded but clamped to `dimension-2` when an eigensolver count is needed. N=7's 128-state contract is not generalized to the other six sectors because the source project provides no such evidence.

## Required invariants

- Independently rebuilt configuration and active basis coordinates must match exactly.
- Component-term and assembled-Hamiltonian hashes must match.
- CPU and GPU eigenpairs are compared by full-diameter energy clusters and joint `L²/C₂` label blocks, using ranks, projectors, and principal angles rather than columns.
- A comparison limit that intersects a degenerate block fails closed by excluding that whole block; no partial multiplet is retained.
- CPU and GPU backend identities and cache namespaces are distinct.
- All GPU modes stay below 7.2 GiB total device use, use FP64, disable scalar indexing, and prohibit silent unified-memory or host fallback.

The complete machine-readable identity is in `phase1-o5-contract.json`.
