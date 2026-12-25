# Evidence Basis and Maintainer Checkpoint

Read this reference only when maintaining this skill, resolving a conflict
between project history and current code, or deciding whether a lesson is
portable beyond its source model.

Checkpoint date: 2026-09-06 (Asia/Shanghai).

## Evidence order

Prefer, in order:

1. immutable input snapshot plus exact source/runtime/Manifest hashes;
2. payload, receipt, completion marker, full-data SHA-256 and canonical
   identity replay;
3. independent validator and its manifest;
4. effective scheduler state, `exit.meta`, phase/resource telemetry and logs;
5. current code and executable contracts/tests;
6. dated checkpoint or computation note;
7. conversation summaries and status prose.

An exit code proves process termination only. Cache integrity, point-level
numerical acceptance, cutoff stability, and physical/CFT interpretation are
separate gates.

## Source lines that must stay isolated

| Source line | Model contract | Portable lessons |
|---|---|---|
| SO(5) DQCP | four flavours, half filling `Ne=2*N_orb`, density plus Sp(2) pairing, size-dependent tuning | exact model fingerprints; subspace refinement; DQCP-specific generator and K projection; signed/complex projected OPE; finite-window atlas; provisional cross-N tracking |
| ordinary O(5) vector model | six flavours, `Ne=N_orb`, density/gradient/field Hamiltonian, independent critical-coupling problem | separate source/target/anchor cutoffs; Fitzpatrick holdouts; exact eigencache identity; shard-local writers; cache-only replay |
| FuzzifiED/Ising examples | model-dependent flavour, filling and symmetry conventions | QN -> Confs -> Basis -> Operator -> OpMat -> eigensystem workflow; low-N dense/ED smoke tests; phase and normalization tests |

Never reuse Hamiltonians, sectors, tuning, eigencaches, generator coefficients,
OPE prefactors, state identities, or finite-size rows across these model lines
merely because they share `N`, SO(5) labels, or nearby energies.

## Verified reusable invariants

- Bind every artifact to physics, sector/basis, solver, runtime/source and
  data-integrity identities. Hash the actual assembled Hamiltonian/operator,
  or make one canonical assembly path non-bypassable.
- Refine exact energy-degenerate subspaces by orthogonalization followed by
  projected commuting symmetries. Compare projectors, principal angles,
  unordered energies and subspace matrix-element norms, not solver columns.
- Keep requested, oversolved, published, source, target, anchor and analysis
  window cutoffs distinct. Closure margins and a checked publication boundary
  are separate requirements.
- Gate Hermiticity and negative `K^dagger K` eigenvalues before numerical
  symmetrization or clipping. Threshold stability requires a visible spectral
  gap and multiple thresholds/cutoffs.
- Preserve complex projection coefficients, raw-basis order, phase convention
  and hashes. Validate direct projected-vector contraction against transformed
  coefficient contraction. `abs2` weights alone cannot reconstruct OPEs.
- Separate compute, validate and atomic publish. A seed is an acceleration
  hint; a full eigencache is a complete numerical spectrum object; a local
  point gate and physical acceptance are higher evidence tiers.
- Decompose scale work by independent physical blocks and size it with block
  dimension, retained vectors, operator nonzeros, per-thread scratch and
  measured phase peaks. Raw `N` and allocated CPU count are not resource
  models.
- Treat cross-N energy ordinal as provisional until overlap/operator/subspace
  fingerprints support identity. Preserve branches and unresolved rows.

## Corrections to historical guidance

- DQCP projected OPE is no longer absent. The current projected-state route
  preserves signed/complex coefficients and has validated N=6--10 analysis
  artifacts; older code-audit prose is historical.
- The ordinary O(5) N=10 coarse eigencache now has all seven exact sectors and
  an exact-expected-seven validated merge. This still does not imply a passed
  cache-only point, fine cutoff, or `physical_accepted=true`.
- The DQCP legacy queue route that symmetrized/clipped K2 and stored only
  probability weights is classification-only evidence. Prefer the newer
  full-KK contract for reconstructible projected states.
- The six-flavour `6*N_orb <= 63` Int64 ceiling is model-scoped. Four-flavour
  DQCP N=11 is encoding-compatible but computationally infeasible in the
  present full-materialization design.
- A failed environment bootstrap is not a performance result. DQCP benchmark
  job 508 failed because Julia could not load FuzzifiED; it produced no valid
  memory or scaling conclusion.

## Known open contract gaps

- The inspected DQCP full-cache worker oversolves 96 and publishes 72 states,
  but does not explicitly prove that the 72/73 boundary avoids an exact or
  near-degenerate multiplet. Treat this gate as required work, not completed
  evidence.
- Some projected OPE tables lack an explicit `schema_version` even though the
  downstream schema policy requires one.
- Complete SO(5) representation/copy identity is not guaranteed by a finite
  Casimir lookup table alone.
- Cross-N operator/subspace fingerprints and the full fuzzy-OPE to
  mixing-bootstrap normalization/CG/phase map remain open.
- Model-specific OPE prefactors need independent multi-component CG tests.

## Monitoring correction from later tasks

When monitoring is in scope, reuse one persistent `gpt-5.6-luna` subagent at
medium reasoning. Do not create a new subagent per scheduled tick. The monitor
is read-only and reports only state deltas to the main conversation. Stop the
monitor and remove its schedule at the first terminal failure in the monitored
wave or when all computations in that wave finish. Do not keep it alive for a
hypothetical future stage.

## Primary local evidence

- `dqcp_reproduction/docs/SO5_DQCP_COMPUTATION_AND_CODE_DEVELOPMENT_NOTES_20260906.md`
- `.fitzpatrick-worktree/dqcp_reproduction/o5_run/O5_VECTOR_MODEL_COMPUTATION_NOTES.md`
- `dqcp_reproduction/dqcp_k_projection/DQCP_K_DERIVATION_AUDIT_20260902.md`
- `dqcp_reproduction/docs/clusterseu_submission_policy.md`
- `dqcp_reproduction/docs/n10_parallel_acceleration_amd256_plan_20260906.md`
- `.fitzpatrick-worktree/dqcp_reproduction/o5_run/o5_fitzpatrick_eigencache.jl`
- `dqcp_reproduction/dqcp_analysis/dqcp_full_spectrum_kk_contract_20260905_v1.jl`

Later status/monitoring sources incorporated into this checkpoint:

- `research-notes`
- `research-notes`
