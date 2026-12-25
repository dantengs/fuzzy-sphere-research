# Phase 1b `N=6/00p` BlockLanczos pilot — independent review

Review date: 2026-09-08  
Reviewed run: `results/phase1b/20260908T051930183Z`  
Review scope: the project-owned CUDA/CUSPARSE/KrylovKit BlockLanczos pilot only

## Verdict

**Conditional / fail-closed.** The aggregate pilot is correctly marked
`failed`.  The evidence supports `p=8` as the only tested candidate that passes
the direct CPU/GPU numerical gates in both initialization modes, but it does
not yet support accepting or freezing that backend.  A clean committed-HEAD
acceptance harness and three independent-process repeats per mode remain
blocking.

No result from this pilot validates another N=6 sector, N=7, N=9, N=10, an
eigencache, or a production spectrum.  The strongest justified status for the
two `p=8` rows is `computed_unvalidated`.

## Independently checked provenance and identity

- Receipt SHA-256:
  `BB2232A98512B9491C1F37FF7D23DC9462197F19434F3FC565AF00FC1C2759C8`.
- Component SHA-256:
  `8AA40E0C7716EB47BEF7A20C39FA8FFC229E8C238C001C854E617016F4EE418E`.
- The receipt-recorded stdout, stderr, and `nvidia-smi` SHA-256 values all
  equal independent hashes of the files on disk.
- All 21 receipt-level source hashes and all 8 component-level source hashes
  independently rehash without disagreement.
- The run records branch `codex/local-single-gpu-cuda-phase0`, HEAD
  `046952928f79d3a08e68fa4a1c38cd86276aebd1`, and a dirty tree.  This is
  appropriate for development evidence but not acceptance evidence.
- The backend identity is disjoint from the unmodified FuzzifiED CUDA route:
  `fuzzified-1.3.0-cuda-cusparse-krylovkit-blocklanczos-adapter-fp64-v1`.
  The implementation calls public `KrylovKit.eigsolve` with a block of device
  vectors and an iterative `CuSparseMatrixCSC * CuVector` operator.  It does
  not modify the package depot and does not call or claim to be upstream
  `GetEigensystemCuda`.
- An independent fresh-process rebuild reproduced the frozen
  `N=6/00p` dimension `4450`, matrix nonzeros `199928`, full active-coordinate
  fingerprint
  `31289097c5827014024c5044b28376cc7cd7f1f215bb5a7b7137d102b8c37865`,
  Hamiltonian-term SHA-256
  `3d65991717afb72b1f6bee623574097dd7b37dfa72b5545c67b170ebea598871`,
  and assembled-Hamiltonian SHA-256
  `e810d916bf12e11f5f08cfb7e003135389aac9320266b477a324d8ccb78a6462`.
  Independently rebuilt active coordinates and Hamiltonians compared exactly.

## Numerical result

The `p=8` candidate satisfies every direct numerical threshold exercised by
the pilot:

| Initialization | CPU returned/converged | GPU returned/converged | max GPU `info.normres` | refined GPU H residual | refined GPU Gram | relative eigenvalue error | max labelled-projector sine | boundary |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| analytic | 56/56 | 56/56 | `6.74722637004e-9` | `4.70230205891e-11` | `3.52101064575e-13` | `7.77156117238e-16` | `3.65002414999e-8` | 48 states, closed |
| default-like | 58/58 | 62/62 | `3.44767424501e-9` | `9.47958292697e-12` | `6.27106609442e-13` | `6.10622663544e-16` | `3.33200093731e-8` | 48 states, closed |

These are below the frozen direct gates: requested convergence 56, solver
tolerance `1e-8`, refined Gram `1e-10`, applied GPU residual limit `1e-8`,
relative eigenvalue error `1e-8`, and labelled-projector sine `1e-6`.

External telemetry contains 301 samples and peaks at 4254 MiB, below the
7372.8 MiB (7.2 GiB) limit.  The log contains no scalar-indexing or fallback
warning.  Because failure handling drops the component memory-preflight object,
the external telemetry is presently the durable memory evidence.

The controls correctly prevent promotion:

- `p=3` analytic passes a direct CPU/GPU comparison even though `p=3` is the
  mandatory negative control.  This unexpected pass demonstrates that two
  solvers can agree on the same incomplete repeated eigenspace.
- `p=3` default-like fails the complete labelled-projector gate at the
  repeated `E = 0.5096889404480954` block, with expected rank 3, union rank 5,
  and principal sine `0.9550004098110993`.
- `p=4` analytic passes its direct CPU/GPU comparison but fails comparison
  against `p=8` through an energy-cluster rank mismatch.
- `p=4` default-like fails at the same repeated labelled block with expected
  rank 4, union rank 5, and principal sine `0.9799387998452658`.

Thus direct CPU/GPU agreement alone is not a valid degeneracy oracle, and
`p=4` must not be accepted.  Among the tested candidates, only `p=8` remains
eligible for repeat validation.

## Independent regression

The complete test suite was rerun using Julia 1.10.12, the project-local depot,
the ASCII `R:\\.` workspace mapping, `-g0`, one Julia thread, and GPU 0.  The
first sandboxed CUDA compiler launch failed with `pipe_open: bad file
descriptor`; rerunning with permission for CUDA's compiler subprocess passed:

- Phase 0 numerical helpers: 12/12.
- Phase 1b BlockLanczos adapter guards: 14/14, including a real RTX 4070
  synthetic fourfold-degeneracy GPU solve.
- Phase 1 frozen-contract guards: 14/14.
- Phase 1 physical OpMat observable refinement: 5/5.
- Phase 1 repeated labelled-block projector tests: 4/4.

Total: **43/43 passed**.  `git diff --check` also passed.

## Blocking minimum fixes

1. **Preserve failed-run identity and sensitivity evidence.** The outer catch
   in `run_pilot` rewrites the component after the `p=4` versus `p=8`
   sensitivity exception and drops `input_identity` and `memory_preflight`.
   Catch each sensitivity comparison independently, persist a structured
   rank/projector failure for CPU and GPU, and retain all already-computed
   identity and memory fields in the final failed component.
2. **Bind the component artifact and tighten the receipt schema.** The receipt
   embeds a parsed component but does not record the component file path,
   byte count, or SHA-256.  Add those bindings and require status/exit-code,
   backend, namespace, provenance, log hashes, telemetry, memory gate, row
   structure, finite metrics, and failure consistency in the schema and
   negative tests.
3. **Enforce the raw Gram contract.** `solve_blocklanczos` records
   `raw_gram_operator_norm` but does not fail when it exceeds `1e-10`.  Apply
   the frozen raw Gram threshold before refinement and add a negative test.
4. **Resolve the candidate-list state mismatch.** `project-state.md` still
   authorizes `p=2,4,8`, while the executed development contract freezes
   `p=3,4,8`.  Record the audited reason for `p=3` as the negative control and
   make the durable project state, contract, runner, and tests agree before a
   clean run.
5. **Create a separate clean `p=8` acceptance/repeat route.** Commit the
   repaired implementation first.  Run only `p=8` in two initialization modes
   in three independent processes per mode.  Give default-like repeats three
   distinct, deterministic, recorded CUDA seeds; keeping one fixed seed in
   every process is not an initialization-sensitivity test.  Freeze and apply
   the inherited repeat gates: eigenvalue spread `<= 1e-10`, complete labelled
   projector sine `<= 1e-7`, plus the existing convergence, residual, Gram,
   boundary, identity, payload-hash, and 7.2 GiB gates.

## Next route

After the five fixes pass unit/negative tests, create a clean-HEAD `p=8`
repeat receipt for `N=6/00p`.  Only an independent pass on all six process
runs may freeze `p=8` for the next bounded step: adapter validation over all
seven N=6 sectors, still with two modes and three independent-process repeats.
Each new sector must independently establish its complete energy/L2/C2
subspaces; success at `00p` does not prove that block size 8 covers every
sector's maximum multiplicity.  Preserve the original upstream scalar-CUDA
failure evidence and leave N=7 on its already validated upstream route.

## Final assessment

The mathematical diagnosis and CUDA adapter direction are sound, and the
`p=8` `00p` numbers are strong.  Promotion is blocked by reproducibility and
evidence-binding defects, not by the observed RTX 4070 numerical accuracy or
memory capacity.
