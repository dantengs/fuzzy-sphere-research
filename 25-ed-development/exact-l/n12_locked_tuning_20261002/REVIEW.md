# Independent review: repaired-Locked N12 coupling pilot

Review scope: the new, explicitly authorized coupling scan is separate from the fixed-g N12 KK/OPE task. This document does not authorize or perform job submission, and does not certify numerical results before their receipts exist.

## Physics contract

Use the signed finite-size root function

`F(g) = 2 (E_T(g) - E_0(g)) / (E_J(g) - E_0(g)) - 3`.

The energy scale is set by the current gap, not by the stress tensor. Rescaling stress to dimension three and then minimizing its deviation would be tautological and is forbidden. Require the current gap to be strictly positive.

Roles are the lowest-energy state of the requested C2 within each full block: vacuum `(sA,sB,L,C2)=(0,0,0,0)`, current `(0,1,1,3)`, stress `(0,0,2,0)`. These labels identify finite-size candidates; a root of this one gap relation does not prove a critical CFT, global ground state among all sectors, or conformal-primary status.

The original ordinary-Lanczos reference is Job3059 at `g0=0.9753477137817606`: `E0=15.356198897678741`, `EJ=18.416864416605975`, `ET=19.958677688921846`, hence `F(g0)=0.0075019715687703`.

The copied, unchanged `so5_g_scan.jl` has the correct Hamiltonian `Hden - g Hpair`, the three roles above, and the signed current-scaled objective. Its old classifier uses relative residuals and rank-by-C2 diagnostics; those are insufficient for acceptance of the new repaired-Locked pilot. The new controller must check all returned eigenpairs against the original unshifted A using absolute residuals, not infer acceptance from solver convergence metadata.

## Decisive numerical and identity checks

1. Every block solve must return the requested count (or the complete Hilbert space), finite energies/vectors, orthonormal vectors, absolute original-A H residuals, and C2 expectation/residual checks. The selected role must be interior to a closed target window, with an explicit terminal spectral-gap guard unless the full Hilbert space was solved.
2. Use a deterministic random full-block initial vector. A warm start consisting only of an exact-C2 vector can confine Krylov iteration to that symmetry sector and silently omit lower states of other C2. Warm-start acceleration, if used, must preserve a nonzero random full-block component and be validated independently.
3. Source and scan vector overlaps require the identical saved segment basis and composite coordinates. Rebuilding mathematically equivalent segment spaces does not itself prove coordinate identity. Prefer the original SHA-bound segment payload; record its identity with every point.
4. Initial same-g ordinary/Locked comparison must include the anchor energies and residuals. The chosen final candidate must have a fresh ordinary-Lanczos verification. Comparisons need residual-aware numerical tolerances and must not rely only on matching the scalar F value.
5. Final continuity requires each of the three anchor overlaps with the closest *distinct* evaluated g to meet the requested threshold 0.95. Same-g ordinary/Locked duplicate solves are not cross-g continuity evidence. Near same-label degeneracy, report an unresolved identity/subspace issue instead of silently choosing a different branch.
6. Checkpoint identity must bind the controller source, repaired `lockedlanczos.jl` SHA `7ce6141ce43453d25eb35f0ec287a89b7b5bb9fa46e9581cadcf2b73a8ddebad`, physical module, checkpoint/helper sources, loaded physical package, original segment basis, original source checkpoint and exact solver options/seeds. The copied physical checkpoint helper alone does not include the new controller or repaired KrylovKit source.

## Bounded search interpretation

Start from the reference coupling and right endpoint 1.05, extend right to 1.12 only if needed. If there is still no opposite-sign endpoint, report an unbracketed pilot and preserve evaluated points; do not call the smallest |F| point a verified root. Count distinct g values, not ordinary/Locked duplicate solver checks, against the 12-point cap. Preserve exact-g bits or equivalent unambiguous keys.

The initial bracket width is about 0.07465, so 10 bisection evaluations plus the two endpoints can reduce its width below 1e-4. If the right endpoint extends to 1.12, the three initial distinct points leave only nine further evaluations; a straightforward bisection then guarantees only about 2.8e-4 width. If neither the configured F criterion nor the bracket-width criterion is met at the budget limit, report `budget_limited` rather than `converged`.

## Code review and disposition

Reviewed controller `code/locked_g_scan.jl`, SHA256 `ae05d93840fb0a914da60577d1b99fa6bb4cbb57e5e402d8595924371198cef7`. Two scientific blockers were found in the first draft and fixed:

1. The smallest-|F| point was originally chosen over all evaluated couplings, which could place the chosen point outside the final narrow bracket. The loop and final selection now restrict candidates to the current bracket, so F and bracket width refer to the same neighborhood.
2. The first draft accepted the first pure target-C2 eigenstate even if a lower returned state had an unresolved C2. That could hide a lower target and misidentify the rank-one anchor. The controller now fails closed unless all states up to and including the chosen anchor have absolute C2 residual ≤1e-6 and integer Casimir assignment within 1e-5.

The current code passes static review of the signed objective, source-basis reuse, complete random initial vectors, absolute original-H residual gate ≤1e-7 over all returned vectors, orthogonality Frobenius gate ≤1e-7, requested/returned/reported-converged counts, Casimir anchor gate, terminal gap >1e-6 or full Hilbert window, and nonterminal anchor selection. It records the absolute residual arrays and exact deterministic seed, and uses no energy shift.

The loaded repair file is checked against the required SHA. Fingerprints include controller, all four physical module/helper files, full KrylovKit source tree, repair file, frozen physical package, saved segment payload, and source run payload. Source run and basis must agree on N, package, Julia version and frozen runner; N12 source g must equal the Job3059 reference. Search and solver options are code-bound and included in the identity receipt. The final choice requires both |F|≤1e-5 and bracket width≤1e-4, a fresh ordinary solve, and ≥0.95 overlap with the closest distinct evaluated coupling for every anchor. Budget/unbracketed/numerical failures preserve point checkpoints and generate explicit failure receipts.

This is a **static scientific review pass**, conditional on the actual small-N controller smoke and Job3065 repaired-solver gates. It is not an acceptance of an N12 tuned result, nor evidence of a critical CFT. Existing Job3064 and frozen outputs remain outside this review's mutation scope.

The parent subsequently completed the actual local N4 controller smoke using that exact controller SHA. Independent read-only replay of its three point receipts (initial Locked, initial ordinary, and a distinct-g Locked point) recomputed F with zero difference and checked all recorded count, original-H residual, orthogonality, Casimir, terminal-gap, and interior-anchor gates. Maximum recorded absolute H residual is `9.981264629732163e-12`, maximum anchor C2 residual `7.754634061860403e-14`, and maximum orthogonality Frobenius error `6.73180390648479e-14`. Initial ordinary/Locked anchor energy differences are at most `5.33e-15`; the smallest distinct-g overlap is `0.9999999793404618`. Thus the actual N4 controller smoke clears review. This reviewer replayed the receipts, not a separate large operator solve. Job3065 N6/N10 repaired-solver acceptance and the planned remote N6 controller gate remain release conditions.

## Co-resident operator memory review

The frozen `BuildCompOperator` constructor stores the supplied `sgop` matrix by reference; it does not copy or deepcopy the large segment matrix elements. In this controller the (0,0),L0 and L2 operators share the same pair H/C segment objects. All three CompSpace objects reference the same saved segment spaces. Only composite connectivity, recoupling data and work lists are rebuilt per angular block.

Job3059's saved `stages.tsv` gives the following process RSS observations (KiB divided by 2^20 for GiB):

| Stage | RSS GiB |
|---|---:|
| (0,0) pair H/C built | 116.7 |
| (0,1) pair H/C built, later sequential stage | 211.9 |
| final (0,1),L1 C2 assembly | 226.7 |
| full-run peak process HWM | 638.3 |

The 638.3 GiB peak occurred during segment-operator construction, not because every angular block retained a 638 GiB operator. Composite assembly in those receipts changed RSS by roughly 0.5–15 GiB per stage. A conservative planning picture adds retention of the (0,0) pair data, extra composite geometry, and solver vectors to that construction peak, rather than summing the peak three times.

The largest anchor block has dimension 55,612,834, so one Float64 vector is about 0.414 GiB. The largest ordinary active dimension in this controller is 56 at requested k24, about 23.2 GiB for that Krylov basis; returned vectors/copies add tens of GiB. Point checkpoints retain only three selected vectors, and the in-memory search stores a small number of endpoint/validation points rather than every full eigensystem.

These observations and reference-sharing semantics reveal no obvious requirement above the configured 1350 GiB RSS guard; sub-TiB use is plausible. This is **not a formal memory bound or an N12 measurement**. Construction temporaries, Julia GC and threaded scratch still require the active guard and actual process telemetry. The independent resource queue after the existing fixed-g task is therefore appropriate; the old 638.3 GiB peak must not be advertised as the new controller's measured peak.
