# Physics refactor checkpoint

Policy: large-math-project-orchestrator v2, matrix 2026-09-14.
New independent repository; branch `codex/fuzzy-sphere-physics-core`.
No parent tree, merge, source-file checkout, or runtime donor include is used.

Scientific target: two physical Hamiltonians sharing one Julia numerical core,
reusable spectra/affine terms, complex rectangular contractions, stable RBM,
and measured action/task parallelism. CPU first. Do not infer a CFT/OPE
normalization or complete multiplet merely from a small Ritz residual.

Workstreams (usage not observable; healthy and reusable):
- root: action/solver/window/cache/queue integration; science acceptance.
- dqcp_exactl: Astra medium, DQCP function migration and reusable hot action.
- o5_model: Astra high, six-flavour physics and small-size oracle.
- reduced_conformal: Astra medium, RBM/conformal/subspace algebra.
- scientific_review: fresh Astra high, independent numerical review.

Validation: small physical spectra, affine signs, sector/Casimir identities,
complex contraction and projection, independent RB holdouts, repeatable
parallel action comparisons. Old production-scale status is not inherited.

Verified checkpoint:
- Two model packages resolve the one core using local path dependencies.
- N4/N6 DQCP spectra and compact symmetry match donor; O5 H/L2/C2,
  independent native ARPACK and complex transitions agree.
- N9 full/compact=213944/14238; action donor error2.75e-15. New 4-thread
  action134ms vs donor547ms; allocations3424B vs1.02GB.
- N9 actual common-solver run completed: E0=12.482947731823312,
  55 iterations/248 matvecs, max donor energy difference6.75e-14.
- Independent reviewer reproduced and root fixed excited-seed premature
  convergence, nested affine scratch sharing, real/complex vector issues;
  >256 dimensional restarted oracles now pass. Absolute tolerance optional;
  large identity shifts should be centered. Tiny-capacity expansion fixed.
- Mixed physical task batch has repeated2.65x queue throughput evidence.
- Both-model RB holdouts pass; BLAS1 median cost estimates saved.

Final integration complete: O5 N4 physical calibrated raw Lambda/K2/projection
and finite-N singlet OPE estimator match old function oracles; unavailable
third-anchor fit remains explicitly unaccepted. Unified suite153/153 passed
in45.8s, output results/validation.log. All workers finished and reusable.
No running numerical jobs. Code, measured small outputs and design inputs
are ready for the new repository's first commit.
Explicitly outside verified scope: DQCP L>0/C2 labelling, full O5 native
recoupled exact-L, GPU/DMRG/distributed ED, production-size CFT census.
